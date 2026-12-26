//! Symbolic aggregation for the CUDA pressure solve. All indices are zero-based.
//! Transmissibilities guide pairing once. Newton iterations can then rebuild
//! each Galerkin operator by summing current coefficients through the edge map.
use std::borrow::Cow;
use std::ops::Range;

const DIRECT: usize = 64;
const MAX_LEVELS: usize = 32;

#[derive(Debug, Default)]
pub(crate) struct Level {
    pub row: Vec<i32>,
    pub col: Vec<i32>,
    /// Fine row to coarse row. Empty at the last level.
    pub parent: Vec<i32>,
    /// Fine CSR entry to coarse CSR entry, including diagonals and wells.
    pub edge: Vec<i32>,
}

impl Level {
    fn n(&self) -> usize {
        self.row.len() - 1
    }

    fn entries(&self, i: usize) -> Range<usize> {
        self.row[i] as usize..self.row[i + 1] as usize
    }

    // First protect edges that are strongest at both endpoints. Then match
    // remaining vertices using the best mutually normalized connection.
    fn pair(&self, weights: &[f64]) -> (Vec<i32>, Vec<[i32; 2]>) {
        let n = self.n();
        let strength: Vec<_> = (0..n)
            .map(|i| self.entries(i).map(|k| weights[k]).fold(0., f64::max))
            .collect();
        let mut parent = vec![-1; n];
        let mut groups = Vec::with_capacity(n.div_ceil(2));
        for mutual in [true, false] {
            for i in 0..n {
                if parent[i] != -1 || strength[i] == 0. {
                    continue;
                }
                let mut best = None;
                let mut score = 0.;
                for k in self.entries(i) {
                    let j = self.col[k] as usize;
                    if parent[j] != -1 || weights[k] == 0. {
                        continue;
                    }
                    let scale = strength[i].max(strength[j]);
                    if mutual && weights[k] < scale {
                        continue;
                    }
                    let s = weights[k] / scale;
                    if s > score {
                        best = Some(j);
                        score = s;
                    }
                }
                if let Some(j) = best {
                    parent[i] = groups.len() as i32;
                    parent[j] = parent[i];
                    groups.push([i as i32, j as i32]);
                }
            }
        }

        // Preserve singleton components when there is enough contraction.
        // On sparse or disconnected levels, pair remaining rows by index.
        // Each pass thus leaves at most ceil(2n/3) rows.
        let fallback = groups.len() < n.div_ceil(3);
        let mut pending = false;
        for (i, group) in parent.iter_mut().enumerate() {
            if *group != -1 {
                continue;
            }
            if pending {
                *group = groups.len() as i32 - 1;
                groups[*group as usize][1] = i as i32;
                pending = false;
            } else {
                *group = groups.len() as i32;
                groups.push([i as i32, -1]);
                pending = fallback;
            }
        }
        (parent, groups)
    }

    // P has one unit entry per row. Assemble the sorted pattern of P^T A P.
    // Include zero-strength well couplings in the pattern because their
    // numerical derivatives can be nonzero, even after a control change.
    fn collapse(&mut self, weights: &[f64]) -> Result<(Self, Vec<f64>), String> {
        let (parent, groups) = self.pair(weights);
        let mut slot = vec![-1; groups.len()];
        let mut row = Vec::with_capacity(groups.len() + 1);
        let mut col = Vec::with_capacity(self.col.len() / 2);
        let mut coarse = Vec::with_capacity(col.capacity());
        let mut edge = vec![0; self.col.len()];
        row.push(0);
        for (g, pair) in groups.into_iter().enumerate() {
            let start = col.len();
            let members = pair.iter().copied().filter(|&i| i >= 0);
            for i in members.clone() {
                for k in self.entries(i as usize) {
                    let j = parent[self.col[k] as usize];
                    if slot[j as usize] < start as i32 {
                        slot[j as usize] = start as i32;
                        col.push(j);
                    }
                }
            }
            col[start..].sort_unstable();
            for (offset, &j) in col[start..].iter().enumerate() {
                slot[j as usize] = (start + offset) as i32;
            }
            coarse.resize(col.len(), 0.);
            for i in members {
                for k in self.entries(i as usize) {
                    let j = parent[self.col[k] as usize] as usize;
                    edge[k] = slot[j];
                    // Internal edges map to the diagonal numerically but
                    // cannot influence the next pairing's strength.
                    if j != g {
                        coarse[edge[k] as usize] += weights[k];
                    }
                }
            }
            // Each coarse entry has at least one fine entry, so all offsets
            // fit the same checked i32 bound as the input.
            row.push(col.len() as i32);
        }
        if coarse.iter().any(|w| !w.is_finite()) {
            return Err("AMG coarse transmissibility overflow".into());
        }
        self.parent = parent;
        self.edge = edge;
        Ok((
            Self {
                row,
                col,
                ..Self::default()
            },
            coarse,
        ))
    }
}

fn validate(row: &[i32], col: &[i32], weights: &[f64]) -> Result<(), String> {
    if row.len() < 2
        || row[0] != 0
        || row[row.len() - 1] as usize != col.len()
        || row.windows(2).any(|r| r[0] >= r[1])
        || col.len() != weights.len()
    {
        return Err("invalid AMG CSR dimensions or row offsets".into());
    }
    let n = row.len() - 1;
    for (i, r) in row.windows(2).enumerate() {
        let mut previous = -1;
        let mut diagonal = false;
        for k in r[0] as usize..r[1] as usize {
            let j = col[k];
            if j <= previous || j as usize >= n {
                return Err(format!("invalid or unsorted AMG column in row {i}"));
            }
            previous = j;
            let diag = j as usize == i;
            diagonal |= diag;
            if !weights[k].is_finite() || weights[k] < 0. || (diag && weights[k] != 0.) {
                return Err(format!("invalid AMG weight at ({i}, {j})"));
            }
        }
        if !diagonal {
            return Err(format!("AMG row {i} lacks a diagonal"));
        }
    }
    Ok(())
}

/// Construct the complete pressure hierarchy, including the original CSR
/// and a final level of at most 64 rows. The input uses zero transmissibility
/// for the diagonal and any extra connections due solely to wells.
pub(crate) fn hierarchy(row: &[i32], col: &[i32], weights: &[f64]) -> Result<Vec<Level>, String> {
    validate(row, col, weights)?;
    let mut levels = vec![Level {
        row: row.to_vec(),
        col: col.to_vec(),
        ..Level::default()
    }];
    let mut w = Cow::Borrowed(weights);
    while levels.last().unwrap().n() > DIRECT {
        if levels.len() >= MAX_LEVELS {
            return Err("AMG exceeded the device level limit".into());
        }
        let fine = levels.last_mut().unwrap();
        let (mut middle, strengths) = fine.collapse(&w)?;
        if middle.n() <= DIRECT {
            levels.push(middle);
            break;
        }
        // Compose two pairings to get up to four children per aggregate
        // without uploading an intermediate level or rebuilding its edges.
        let (next, strengths) = middle.collapse(&strengths)?;
        for g in &mut fine.parent {
            *g = middle.parent[*g as usize];
        }
        for k in &mut fine.edge {
            *k = middle.edge[*k as usize];
        }
        levels.push(next);
        w = Cow::Owned(strengths);
    }
    Ok(levels)
}

#[cfg(test)]
mod tests {
    use super::*;

    // Test the symbolic maps separately from the choice of aggregates. Use
    // signed integer coefficients to check the action of P^T A P exactly,
    // including a nonzero numerical coefficient for each well-only edge.
    fn check(levels: &[Level]) {
        assert!((1..=MAX_LEVELS).contains(&levels.len()));
        for a in levels {
            validate(&a.row, &a.col, &vec![0.; a.col.len()]).unwrap();
        }
        for pair in levels.windows(2) {
            let (a, b) = (&pair[0], &pair[1]);
            assert!(a.n() > DIRECT && b.n() < a.n());
            assert_eq!(a.parent.len(), a.n());
            assert_eq!(a.edge.len(), a.col.len());
            let mut sizes = vec![0; b.n()];
            let mut count = vec![0; b.col.len()];
            let mut matrix = vec![0i64; b.col.len()];
            let mut rhs = vec![0i64; b.n()];
            let x = |i: i32| (i % 7) as i64 - 2;
            for i in 0..a.n() {
                let g = a.parent[i] as usize;
                sizes[g] += 1;
                for k in a.entries(i) {
                    let h = a.parent[a.col[k] as usize];
                    let slot = a.edge[k] as usize;
                    assert!(b.entries(g).contains(&slot));
                    assert_eq!(b.col[slot], h);
                    count[slot] += 1;
                    let value = (k % 11) as i64 - 5;
                    matrix[slot] += value;
                    rhs[g] += value * x(h);
                }
            }
            assert!(sizes.iter().all(|s| (1..=4).contains(s)));
            assert!(count.iter().all(|&c| c > 0));
            for (i, &v) in rhs.iter().enumerate() {
                assert_eq!(
                    v,
                    b.entries(i).map(|k| matrix[k] * x(b.col[k])).sum::<i64>()
                );
            }
        }
        let last = levels.last().unwrap();
        assert!(last.n() <= DIRECT && last.parent.is_empty() && last.edge.is_empty());
    }

    #[test]
    fn high_contrast_grid_and_extra_well_couplings() {
        let mut row = vec![0];
        let mut col = vec![];
        let mut w = vec![];
        // Two layers. Strong y pairs are offset by 64, and cross-layer
        // connections have zero transmissibility (added by the well).
        for i in 0..8192 {
            let mut entries = vec![(i, 0.), (i ^ 64, 1e8), (i ^ 4096, 0.)];
            if i % 64 > 0 {
                entries.push((i - 1, 1.));
            }
            if i % 64 < 63 {
                entries.push((i + 1, 1.));
            }
            entries.sort_unstable_by_key(|&(j, _)| j);
            for (j, strength) in entries {
                col.push(j);
                w.push(strength);
            }
            row.push(col.len() as i32);
        }
        let levels = hierarchy(&row, &col, &w).unwrap();
        check(&levels);
        let fine = &levels[0];
        assert_eq!(fine.row, row);
        assert_eq!(fine.col, col);
        for i in 0..fine.n() {
            assert_eq!(fine.parent[i], fine.parent[i ^ 64]);
            assert_ne!(fine.parent[i], fine.parent[i ^ 4096]);
        }
        assert_eq!(fine.parent, hierarchy(&row, &col, &w).unwrap()[0].parent);
    }

    #[test]
    fn singleton_components_and_direct_cutoff() {
        for n in [1, 64, 65, 4097] {
            let row = (0..=n).collect::<Vec<i32>>();
            let levels = hierarchy(&row, &row[..n as usize], &vec![0.; n as usize]).unwrap();
            check(&levels);
            assert_eq!(levels.len() == 1, n as usize <= DIRECT);
            assert!(levels.iter().all(|l| l.n() == l.col.len()));
        }
    }

    #[test]
    fn rejects_invalid_csr_or_strengths() {
        assert!(hierarchy(&[0], &[], &[]).is_err());
        assert!(hierarchy(&[0, -1, 2], &[0, 1], &[0., 0.]).is_err());
        assert!(hierarchy(&[0, 1], &[0], &[]).is_err());
        assert!(hierarchy(&[0, 1, 2], &[1, 0], &[1., 1.]).is_err());
        assert!(hierarchy(&[0, 2, 3], &[0, 0, 1], &[0.; 3]).is_err());
        assert!(hierarchy(&[0, 2, 3], &[1, 0, 1], &[0.; 3]).is_err());
        assert!(hierarchy(&[0, 2, 3], &[0, 2, 1], &[0.; 3]).is_err());
        assert!(hierarchy(&[0, 1], &[0], &[1.]).is_err());
        for bad in [-1., f64::INFINITY, f64::NAN] {
            assert!(hierarchy(&[0, 2, 3], &[0, 1, 1], &[0., bad, 0.]).is_err());
        }
    }
}
