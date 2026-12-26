//! Pillar interpolation, exact trilinear volumes and active-cell ordering.
use super::Input;

type Point = [f64; 3];
type Hex = [Point; 8];

#[derive(Debug, Clone)]
pub struct Cell {
    pub global: usize,
    /// Bit 0 selects the high I corner, bit 1 high J, bit 2 bottom.
    pub corners: Hex,
    pub center: Point,
    pub depth: f64,
    pub bulk: f64,
    pub pv: f64,
}

#[derive(Debug)]
pub struct Grid {
    pub dims: [usize; 3],
    pub cells: Vec<Cell>,
    /// Logical to active cell, usize::MAX for an inactive block.
    pub local: Vec<usize>,
    /// Keep the inactive geometry for evaluating pinchouts.
    pub corners: Vec<Hex>,
    pub removed: usize,
    pub removed_pv: f64,
}

fn difference(a: Point, b: Point) -> Point {
    std::array::from_fn(|j| a[j] - b[j])
}
fn det(a: Point, b: Point, c: Point) -> f64 {
    a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

// Integrate the Jacobian determinant over a unit cube. Its degree in
// each coordinate is at most two, so two Gauss points per axis suffice.
// Differences before interpolation avoid cancellation with large UTM offsets.
fn volume(p: &Hex) -> f64 {
    let gauss = [0.5 - 0.5 / 3f64.sqrt(), 0.5 + 0.5 / 3f64.sqrt()];
    let mut v = 0.;
    for x in gauss {
        for y in gauss {
            for z in gauss {
                let mut jac = [[0.; 3]; 3];
                for (axis, d) in jac.iter_mut().enumerate() {
                    let mask = 1 << axis;
                    for j in 0..8 {
                        if j & mask != 0 {
                            continue;
                        }
                        let mut weight = 1.;
                        for (k, t) in [x, y, z].iter().enumerate() {
                            if k != axis {
                                weight *= if j & (1 << k) == 0 { 1. - t } else { *t };
                            }
                        }
                        let edge = difference(p[j + mask], p[j]);
                        for i in 0..3 {
                            d[i] += edge[i] * weight;
                        }
                    }
                }
                v += det(jac[0], jac[1], jac[2]);
            }
        }
    }
    v.abs() / 8.
}

impl Grid {
    pub fn build(input: &Input) -> Result<Self, String> {
        let [nx, ny, nz] = input.dims;
        let n = nx
            .checked_mul(ny)
            .and_then(|xy| xy.checked_mul(nz))
            .filter(|n| (1..=4_000_000).contains(n))
            .ok_or("invalid corner dimensions")?;
        let field = |key: &str, count: usize| {
            let a = input.field(key)?;
            if a.len() != count {
                return Err(format!("{key} expected {count} entries"));
            }
            Ok(a)
        };
        let pillars = field("COORD", 6 * (nx + 1) * (ny + 1))?;
        let zcorn = field("ZCORN", 8 * n)?;
        let mask = field("ACTNUM", n)?;
        let poro = field("PORO", n)?;
        let ntg = field("NTG", n)?;
        let minpv = match input.keywords.get("MINPV") {
            None => 0.,
            Some(rows) if rows.len() == 1 && rows[0].len() == 1 => crate::deck::num(&rows[0][0])?,
            _ => return Err("expected a scalar MINPV".into()),
        };
        if minpv < 0. {
            return Err("negative MINPV".into());
        }
        let mut grid = Self {
            dims: input.dims,
            cells: vec![],
            local: vec![usize::MAX; n],
            corners: Vec::with_capacity(n),
            removed: 0,
            removed_pv: 0.,
        };
        for g in 0..n {
            let [i, j, k] = [g % nx, (g / nx) % ny, g / (nx * ny)];
            let mut corners = [[0.; 3]; 8];
            for (q, point) in corners.iter_mut().enumerate() {
                let [u, v, w] = [q & 1, (q >> 1) & 1, q >> 2];
                let offset = 6 * (i + u + (nx + 1) * (j + v));
                let line = &pillars[offset..offset + 6];
                let z = zcorn[2 * i + u + 2 * nx * (2 * j + v + 2 * ny * (2 * k + w))];
                let dz = line[5] - line[2];
                let t = if dz == 0. { 0. } else { (z - line[2]) / dz };
                *point = [
                    line[0] + t * (line[3] - line[0]),
                    line[1] + t * (line[4] - line[1]),
                    z,
                ];
            }
            grid.corners.push(corners);
            if mask[g] == 0. {
                continue;
            }
            if mask[g] != 1. || !(0.0..=1.).contains(&poro[g]) || !(0.0..=1.).contains(&ntg[g]) {
                return Err(format!("invalid ACTNUM, PORO or NTG at block {}", g + 1));
            }
            let bulk = volume(&corners);
            let pv = bulk * poro[g] * ntg[g];
            if !pv.is_finite() {
                return Err(format!("invalid volume at block {}", g + 1));
            }
            if pv < minpv || pv == 0. {
                grid.removed += 1;
                grid.removed_pv += pv;
                continue;
            }
            let center = std::array::from_fn(|j| corners.iter().map(|p| p[j]).sum::<f64>() / 8.);
            grid.local[g] = grid.cells.len();
            grid.cells.push(Cell {
                global: g,
                corners,
                center,
                depth: center[2],
                bulk,
                pv,
            });
        }
        if grid.cells.is_empty() {
            return Err("no active cells after MINPV".into());
        }
        Ok(grid)
    }
}
