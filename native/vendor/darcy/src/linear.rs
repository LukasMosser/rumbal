//! Three unknowns per cell. The sparsity pattern and ILU(0) update graph
//! depend on the grid and well connections only and survive Newton updates.
use crate::amg::{rows, Amg};
use std::ops::{Add, AddAssign, Mul, Sub, SubAssign};

#[derive(Clone, Copy, Default, Debug)]
#[repr(transparent)]
pub(crate) struct V(pub [f64; 3]);

impl V {
    #[inline(always)]
    fn dot(self, b: Self) -> f64 {
        self.0[0] * b.0[0] + self.0[1] * b.0[1] + self.0[2] * b.0[2]
    }

    fn cross(self, b: Self) -> Self {
        let [x, y, z] = self.0;
        let [u, v, w] = b.0;
        V([y * w - z * v, z * u - x * w, x * v - y * u])
    }

    pub fn norm(self) -> f64 {
        self.0[0].abs().max(self.0[1].abs()).max(self.0[2].abs())
    }
}

impl Add for V {
    type Output = Self;
    #[inline(always)]
    fn add(self, b: Self) -> Self {
        V(std::array::from_fn(|i| self.0[i] + b.0[i]))
    }
}

impl Sub for V {
    type Output = Self;
    #[inline(always)]
    fn sub(self, b: Self) -> Self {
        V(std::array::from_fn(|i| self.0[i] - b.0[i]))
    }
}

impl Mul<f64> for V {
    type Output = Self;
    #[inline(always)]
    fn mul(self, b: f64) -> Self {
        V(self.0.map(|x| x * b))
    }
}

#[derive(Clone, Copy, Default, Debug)]
#[repr(transparent)]
pub(crate) struct Block(pub [V; 3]);

impl Block {
    #[inline(always)]
    fn apply(self, x: V) -> V {
        V(self.0.map(|r| r.dot(x)))
    }

    fn product(self, b: Self) -> Self {
        Block(
            self.0
                .map(|V([x, y, z])| b.0[0] * x + b.0[1] * y + b.0[2] * z),
        )
    }

    fn inverse(self) -> Self {
        let [x, y, z] = self.0;
        let a = y.cross(z);
        let idet = 1.0 / x.dot(a);
        let [a, b, c] = [a * idet, z.cross(x) * idet, x.cross(y) * idet];
        Block(std::array::from_fn(|i| V([a.0[i], b.0[i], c.0[i]])))
    }
}

impl AddAssign for Block {
    #[inline(always)]
    fn add_assign(&mut self, b: Self) {
        for i in 0..3 {
            self.0[i] = self.0[i] + b.0[i];
        }
    }
}

impl SubAssign for Block {
    #[inline(always)]
    fn sub_assign(&mut self, b: Self) {
        for i in 0..3 {
            self.0[i] = self.0[i] - b.0[i];
        }
    }
}

// Constrained pressure residual (CPR). For thin grids the pressure operator
// fits in a narrow band. Factor that band once per Newton iteration, then
// correct all three components with block ILU. Use the sum of volume rows
// after subtracting dissolved gas from the gas balance.
#[derive(Default)]
struct Pressure {
    width: usize,
    threads: usize,
    amg: Option<Amg>,
    lu: Vec<f64>,
    x: Vec<f64>,
    residual: Vec<V>,
}

impl Pressure {
    fn factor(&mut self, n: usize, row: &[usize], col: &[usize], a: &[Block]) {
        self.x.resize(n, 0.);
        self.residual.resize(n, V::default());
        if self.threads > 0 {
            let coeff = |k: usize| a[k].0[0].0[0] + a[k].0[1].0[0] + a[k].0[2].0[0];
            if let Some(mg) = &mut self.amg {
                if mg.refresh(coeff).is_some() {
                    return;
                }
            }
            // The summed pressure block may cease to be elliptic. If
            // setup fails, fall back to block ILU for this linear solve.
            self.amg = Amg::new(
                row.to_vec(),
                col.iter().map(|&j| j as u32).collect(),
                (0..a.len()).map(coeff).collect(),
                self.threads,
            );
            return;
        }
        let w = self.width;
        let stride = 2 * w + 1;
        self.lu.resize(stride * n, 0.);
        self.lu.fill(0.);
        for i in 0..n {
            for k in row[i]..row[i + 1] {
                let block = a[k].0;
                self.lu[i * stride + w + col[k] - i] =
                    block[0].0[0] + block[1].0[0] + block[2].0[0];
            }
        }
        // Store L and U in place, using reciprocal diagonal entries.
        for i in 0..n {
            let d = i * stride + w;
            let inv = 1. / self.lu[d];
            self.lu[d] = inv;
            let len = w.min(n - i - 1);
            let (top, rest) = self.lu.split_at_mut(d + w + 1);
            let u = &top[d + 1..d + 1 + len];
            for j in 0..len {
                let pos = j * (stride - 1) + w - 1;
                let a = rest[pos] * inv;
                if a == 0. {
                    continue;
                }
                rest[pos] = a;
                let dest = &mut rest[pos + 1..pos + 1 + len];
                for (v, &b) in dest.iter_mut().zip(u) {
                    *v -= a * b;
                }
            }
        }
    }

    fn solve_band(&mut self, src: &[V]) {
        let w = self.width;
        let n = src.len();
        for (i, &V([o, b, g])) in src.iter().enumerate() {
            let d = i * (2 * w + 1) + w;
            let start = i.saturating_sub(w);
            let mut r = o + b + g;
            for (&l, &x) in self.lu[d - (i - start)..d].iter().zip(&self.x[start..i]) {
                r -= l * x;
            }
            self.x[i] = r;
        }
        for i in (0..n).rev() {
            let d = i * (2 * w + 1) + w;
            let len = w.min(n - i - 1);
            let mut r = self.x[i];
            for (&u, &x) in self.lu[d + 1..d + 1 + len].iter().zip(&self.x[i + 1..]) {
                r -= u * x;
            }
            self.x[i] = r * self.lu[d];
        }
    }

    fn solve(&mut self, src: &[V], row: &[usize], col: &[usize], a: &[Block]) {
        if let Some(mg) = &mut self.amg {
            self.x
                .copy_from_slice(mg.correction(|i| src[i].0.iter().sum()));
        } else {
            self.solve_band(src);
        }
        rows(&mut self.residual, self.threads, |i, out| {
            let mut r = src[i];
            for k in row[i]..row[i + 1] {
                let x = self.x[col[k]];
                for j in 0..3 {
                    r.0[j] -= a[k].0[j].0[0] * x;
                }
            }
            *out = r;
        });
    }
}

#[derive(Default)]
pub(crate) struct System {
    pub a: Vec<Block>,
    pub row: Vec<usize>,
    pub diag: Vec<usize>,
    pub(crate) col: Vec<usize>,
    lu: Vec<Block>,
    offsets: Vec<usize>,
    updates: Vec<(usize, usize)>,
    pub rhs: Vec<V>,
    pub x: Vec<V>,
    work: [Vec<V>; 6],
    pressure: Pressure,
    pub iterations: usize,
}

impl System {
    pub fn new(graph: Vec<Vec<usize>>) -> Self {
        Self::with_storage(graph, true)
    }

    /// A device solve only needs the assembled system and solution on the host.
    pub fn with_storage(mut graph: Vec<Vec<usize>>, cpu_workspace: bool) -> Self {
        let n = graph.len();
        let mut s = Self::default();
        for (i, v) in graph.iter_mut().enumerate() {
            v.push(i);
            v.sort_unstable();
            v.dedup();
            s.row.push(s.col.len());
            s.diag.push(s.col.len() + v.binary_search(&i).unwrap());
            s.col.extend(v.iter().copied());
        }
        s.row.push(s.col.len());
        s.a.resize(s.col.len(), Block::default());
        s.rhs.resize(n, V::default());
        s.x.resize(n, V::default());
        if !cpu_workspace {
            return s;
        }
        s.lu.resize(s.col.len(), Block::default());
        s.work = std::array::from_fn(|_| vec![V::default(); n]);
        for (i, neighbors) in graph.iter().enumerate() {
            for k in s.row[i]..s.row[i + 1] {
                s.offsets.push(s.updates.len());
                if k >= s.diag[i] {
                    continue;
                }
                let j = s.col[k];
                for p in s.diag[j] + 1..s.row[j + 1] {
                    if let Ok(q) = neighbors.binary_search(&s.col[p]) {
                        s.updates.push((s.row[i] + q, p));
                    }
                }
            }
        }
        s.offsets.push(s.updates.len());
        s
    }

    pub fn enable_pressure(&mut self) {
        let w = (0..self.diag.len())
            .map(|i| self.col[self.row[i + 1] - 1] - i)
            .max()
            .unwrap_or(0);
        if w <= 48 {
            self.pressure.width = w;
        } else if let Ok(value) = std::env::var("DARCY_AMG_THREADS") {
            self.pressure.threads = value.parse::<usize>().unwrap_or(0).min(64);
        }
    }

    pub fn index(&self, i: usize, j: usize) -> usize {
        let start = self.row[i];
        start + self.col[start..self.row[i + 1]].binary_search(&j).unwrap()
    }

    fn factor(&mut self) {
        let lu = &mut self.lu;
        lu.copy_from_slice(&self.a);
        for i in 0..self.diag.len() {
            for k in self.row[i]..self.diag[i] {
                let m = lu[k].product(lu[self.diag[self.col[k]]]);
                lu[k] = m;
                for &(q, p) in &self.updates[self.offsets[k]..self.offsets[k + 1]] {
                    let u = lu[p];
                    lu[q] -= m.product(u);
                }
            }
            let d = self.diag[i];
            lu[d] = lu[d].inverse();
        }
    }

    // Right preconditioned BiCGSTAB. Check the intermediate residual too,
    // avoiding the second triangular solve when the first one suffices.
    pub fn solve(&mut self, tol: f64, max_it: usize) -> Option<usize> {
        self.iterations = 0;
        self.factor();
        let n = self.rhs.len();
        let pressure = &mut self.pressure;
        let threads = pressure.threads;
        if pressure.width > 0 || threads > 0 {
            pressure.factor(n, &self.row, &self.col, &self.a);
        }
        let use_pressure = pressure.width > 0 || pressure.amg.is_some();
        let mut precondition = |src: &[V], dst: &mut [V]| {
            let src = if use_pressure {
                pressure.solve(src, &self.row, &self.col, &self.a);
                &pressure.residual
            } else {
                src
            };
            for i in 0..n {
                let mut b = src[i];
                for k in self.row[i]..self.diag[i] {
                    b = b - self.lu[k].apply(dst[self.col[k]]);
                }
                dst[i] = b;
            }
            for i in (0..n).rev() {
                let mut b = dst[i];
                for k in self.diag[i] + 1..self.row[i + 1] {
                    b = b - self.lu[k].apply(dst[self.col[k]]);
                }
                dst[i] = self.lu[self.diag[i]].apply(b);
            }
            if use_pressure {
                for (x, &p) in dst.iter_mut().zip(&pressure.x) {
                    x.0[0] += p;
                }
            }
        };
        let matvec = |src: &[V], dst: &mut [V]| {
            rows(dst, threads, |i, b| {
                let mut v = V::default();
                for k in self.row[i]..self.row[i + 1] {
                    v = v + self.a[k].apply(src[self.col[k]]);
                }
                *b = v;
            });
        };
        let b = &self.rhs;
        let x = &mut self.x;
        let [r, p, v, y, t, z] = &mut self.work;
        x.fill(V::default());
        p.copy_from_slice(b);
        r.copy_from_slice(b);
        let mut rho = dot(b, b);
        let threshold = rho * tol * tol;
        if rho == 0.0 {
            return Some(0);
        }
        for it in 1..=max_it {
            self.iterations = it;
            precondition(p, y);
            matvec(y, v);
            let alpha = rho / dot(b, v);
            let mut norm = 0.0;
            for i in 0..n {
                x[i] = x[i] + y[i] * alpha;
                r[i] = r[i] - v[i] * alpha;
                norm += r[i].dot(r[i]);
            }
            if norm <= threshold {
                return Some(it);
            }
            if !norm.is_finite() {
                return None;
            }
            precondition(r, z);
            matvec(z, t);
            let omega = dot(t, r) / dot(t, t);
            norm = 0.0;
            let mut new_rho = 0.0;
            for i in 0..n {
                x[i] = x[i] + z[i] * omega;
                r[i] = r[i] - t[i] * omega;
                norm += r[i].dot(r[i]);
                new_rho += b[i].dot(r[i]);
            }
            if norm <= threshold {
                return Some(it);
            }
            let beta = (new_rho / rho) * (alpha / omega);
            for i in 0..n {
                p[i] = r[i] + (p[i] - v[i] * omega) * beta;
            }
            rho = new_rho;
        }
        None
    }
}

fn dot(a: &[V], b: &[V]) -> f64 {
    a.iter().zip(b).map(|(&x, &y)| x.dot(y)).sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nonsymmetric_block_solve_with_and_without_pressure_correction() {
        let mut s = System::new(vec![vec![1, 2], vec![0, 3], vec![0, 3], vec![1, 2]]);
        let exact = [
            V([1., 2., 3.]),
            V([7., 3., 1.]),
            V([-3., 5., 2.]),
            V([1., -3., 0.]),
        ];
        for i in 0..4 {
            for k in s.row[i]..s.row[i + 1] {
                s.a[k] = if s.col[k] == i {
                    Block([V([5., -1., 0.]), V([1., 7., -2.]), V([0.5, 1., 4.])])
                } else {
                    Block([V([-1., 0., 0.]), V([0., -1., 0.1]), V([0., 0., -1.])])
                };
                s.rhs[i] = s.rhs[i] + s.a[k].apply(exact[s.col[k]]);
            }
        }
        for pressure in [false, true] {
            if pressure {
                s.enable_pressure();
            }
            s.solve(1e-12, 30).unwrap();
            for (&x, y) in s.x.iter().zip(exact) {
                assert!((x - y).norm() < 1e-10);
            }
        }
    }

    #[test]
    fn wide_block_system_with_amg_and_changing_coefficients() {
        let width = 64;
        let n = 4 * width;
        let graph = (0..n)
            .map(|i| {
                let mut neighbors = vec![];
                if i % width > 0 {
                    neighbors.push(i - 1);
                }
                if i % width + 1 < width {
                    neighbors.push(i + 1);
                }
                if i >= width {
                    neighbors.push(i - width);
                }
                if i + width < n {
                    neighbors.push(i + width);
                }
                neighbors
            })
            .collect();
        let mut s = System::new(graph);
        s.pressure.threads = 2;
        let exact: Vec<_> = (0..n)
            .map(|i| V([(i as f64 * 0.37).sin(), 0.2, -0.15]))
            .collect();
        for storage in [0.2, 0.1] {
            s.rhs.fill(V::default());
            for i in 0..n {
                let diag = (s.row[i + 1] - s.row[i] - 1) as f64 + storage;
                for k in s.row[i]..s.row[i + 1] {
                    s.a[k] = if i == s.col[k] {
                        Block([V([diag, 0.2, 0.3]), V([0., 1., -0.2]), V([0., -0.1, 1.1])])
                    } else {
                        Block([V([-1., 0., 0.]), V::default(), V::default()])
                    };
                    s.rhs[i] = s.rhs[i] + s.a[k].apply(exact[s.col[k]]);
                }
            }
            s.solve(1e-11, 50).unwrap();
            assert!(s.pressure.amg.is_some());
            for (&x, &expected) in s.x.iter().zip(&exact) {
                assert!((x - expected).norm() < 1e-8);
            }
        }
    }
}
