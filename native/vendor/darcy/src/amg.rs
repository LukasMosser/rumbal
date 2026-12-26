//! Piecewise constant aggregation AMG for the scalar CPR pressure correction.
//! Aggregates follow strong permeability connections. Numeric updates reuse the
//! aggregates and sparse pattern between Newton iterations.
use std::thread;

const DIRECT: usize = 64;
const GRAIN: usize = 24_000;

// Static disjoint slices keep the row operation and its summation order
// identical across thread counts. Do small grids on the calling thread.
pub(crate) fn rows<T: Send>(out: &mut [T], threads: usize, f: impl Fn(usize, &mut T) + Sync) {
    let workers = threads.min(out.len() / GRAIN);
    let run = |base: usize, slice: &mut [T]| {
        for (i, v) in slice.iter_mut().enumerate() {
            f(base + i, v)
        }
    };
    if workers <= 1 {
        run(0, out);
        return;
    }
    let size = out.len().div_ceil(workers);
    thread::scope(|s| {
        let (first, tail) = out.split_at_mut(size);
        let run = &run;
        for (k, slice) in tail.chunks_mut(size).enumerate() {
            s.spawn(move || run((k + 1) * size, slice));
        }
        run(0, first);
    });
}

struct Matrix {
    row: Vec<usize>,
    col: Vec<u32>,
    a: Vec<f64>,
    // Damped inverse diagonal.
    jacobi: Vec<f64>,
}

impl Matrix {
    fn new(row: Vec<usize>, col: Vec<u32>, a: Vec<f64>) -> Self {
        let jacobi = vec![0.; row.len() - 1];
        Self {
            row,
            col,
            a,
            jacobi,
        }
    }

    fn size(&self) -> usize {
        self.jacobi.len()
    }

    fn entries(&self, i: usize) -> std::ops::Range<usize> {
        self.row[i]..self.row[i + 1]
    }

    fn weights(&mut self, threads: usize) -> bool {
        rows(&mut self.jacobi, threads, |i, w| {
            let mut diag = 0.;
            let mut magnitude = 0.;
            for k in self.row[i]..self.row[i + 1] {
                let a = self.a[k];
                if self.col[k] as usize == i {
                    diag += a;
                }
                magnitude += a.abs();
            }
            *w = (0.75 / diag).min(1.5 / magnitude);
            if !diag.is_finite() || diag <= 0. || !magnitude.is_finite() {
                *w = 0.;
            }
        });
        self.jacobi.iter().all(|&x| x > 0. && x.is_finite())
    }

    #[inline(always)]
    fn apply(&self, i: usize, x: &[f64]) -> f64 {
        let r = self.entries(i);
        self.col[r.clone()]
            .iter()
            .zip(&self.a[r])
            .map(|(&j, &a)| x[j as usize] * a)
            .sum()
    }

    fn residual(&self, threads: usize, b: &[f64], x: &[f64], out: &mut [f64]) {
        rows(out, threads, |i, v| *v = b[i] - self.apply(i, x));
    }

    fn smooth(&self, threads: usize, b: &[f64], x: &[f64], out: &mut [f64]) {
        rows(out, threads, |i, v| {
            *v = x[i] + self.jacobi[i] * (b[i] - self.apply(i, x))
        });
    }

    // P contains one unit entry per fine row. Group cells by strongest
    // negative coupling, leaving an isolated cell as its own aggregate.
    fn aggregate(&self) -> Option<(Vec<usize>, usize)> {
        let n = self.size();
        let mut group = vec![usize::MAX; n];
        let mut count = 0;
        for i in 0..n {
            if group[i] != usize::MAX {
                continue;
            }
            let mut members = [i; 4];
            group[i] = count;
            for size in 1..members.len() {
                let mut best = (0., usize::MAX);
                for &u in &members[..size] {
                    for k in self.entries(u) {
                        let j = self.col[k] as usize;
                        if group[j] == usize::MAX && self.a[k] < 0. {
                            let s = self.a[k] * self.a[k] * self.jacobi[u] * self.jacobi[j];
                            if s > best.0 {
                                best = (s, j);
                            }
                        }
                    }
                }
                if best.1 == usize::MAX {
                    break;
                }
                members[size] = best.1;
                group[best.1] = count;
            }
            count += 1;
        }
        // A diagonal or very sparse matrix needs smoothing only. Avoid a
        // hierarchy that barely shrinks on disconnected cells.
        (count * 5 < n * 4).then_some((group, count))
    }

    // Assemble P^T A P row-wise. Each fine coefficient contributes to just
    // one coarse coefficient. Save those offsets for later numeric updates.
    fn galerkin(&self, group: &[usize], count: usize) -> (Self, Vec<u32>) {
        let mut first = vec![usize::MAX; count];
        let mut next = vec![usize::MAX; self.size()];
        for (i, &g) in group.iter().enumerate().rev() {
            next[i] = first[g];
            first[g] = i;
        }
        let mut map = vec![0u32; self.a.len()];
        let mut slots = vec![usize::MAX; count];
        let mut row = Vec::with_capacity(count + 1);
        let mut col = Vec::with_capacity(self.col.len() / 2);
        let mut a = Vec::with_capacity(self.a.len() / 2);
        for mut i in first {
            let start = col.len();
            row.push(start);
            while i != usize::MAX {
                for k in self.entries(i) {
                    let j = group[self.col[k] as usize];
                    if slots[j] == usize::MAX || slots[j] < start {
                        slots[j] = col.len();
                        col.push(j as u32);
                        a.push(0.);
                    }
                    map[k] = slots[j] as u32;
                    a[slots[j]] += self.a[k];
                }
                i = next[i];
            }
        }
        row.push(col.len());
        (Self::new(row, col, a), map)
    }
}

struct Transfer {
    group: Vec<usize>,
    map: Vec<u32>,
    coarse: Box<Amg>,
}

pub(crate) struct Amg {
    threads: usize,
    a: Matrix,
    transfer: Option<Transfer>,
    lu: Vec<f64>,
    rhs: Vec<f64>,
    x: Vec<f64>,
    tmp: Vec<f64>,
}

impl Amg {
    pub(crate) fn new(row: Vec<usize>, col: Vec<u32>, a: Vec<f64>, threads: usize) -> Option<Self> {
        if a.len() > u32::MAX as usize {
            return None;
        }
        Self::build(Matrix::new(row, col, a), threads.clamp(1, 64))
    }

    fn build(mut a: Matrix, threads: usize) -> Option<Self> {
        if !a.weights(threads) {
            return None;
        }
        let n = a.size();
        let mut level = Self {
            threads,
            a,
            transfer: None,
            lu: vec![],
            rhs: vec![0.; n],
            x: vec![0.; n],
            tmp: vec![0.; n],
        };
        if n <= DIRECT {
            level.factor_dense()?;
        } else if let Some((group, count)) = level.a.aggregate() {
            let (a, map) = level.a.galerkin(&group, count);
            let coarse = Box::new(Self::build(a, threads)?);
            level.transfer = Some(Transfer { group, map, coarse });
        }
        Some(level)
    }

    pub(crate) fn refresh(&mut self, coefficient: impl Fn(usize) -> f64 + Sync) -> Option<()> {
        rows(&mut self.a.a, self.threads, |k, x| *x = coefficient(k));
        self.update()
    }

    fn update(&mut self) -> Option<()> {
        if !self.a.weights(self.threads) {
            return None;
        }
        if let Some(t) = &mut self.transfer {
            let a = &mut t.coarse.a.a;
            a.fill(0.);
            for (&k, &v) in t.map.iter().zip(&self.a.a) {
                a[k as usize] += v;
            }
            t.coarse.update()?;
        } else if !self.lu.is_empty() {
            self.factor_dense()?;
        }
        Some(())
    }

    fn factor_dense(&mut self) -> Option<()> {
        let n = self.a.size();
        self.lu.resize(n * n, 0.);
        let lu = &mut self.lu;
        lu.fill(0.);
        for i in 0..n {
            for k in self.a.entries(i) {
                lu[i * n + self.a.col[k] as usize] += self.a.a[k];
            }
        }
        for i in 0..n {
            let inv = 1. / lu[i * n + i];
            if !(inv > 0. && inv.is_finite()) {
                return None;
            }
            lu[i * n + i] = inv;
            for j in i + 1..n {
                let m = lu[j * n + i] * inv;
                lu[j * n + i] = m;
                for k in i + 1..n {
                    lu[j * n + k] -= m * lu[i * n + k];
                }
            }
        }
        Some(())
    }

    fn solve_dense(&mut self) {
        let n = self.a.size();
        for i in 0..n {
            let mut b = self.rhs[i];
            for j in 0..i {
                b -= self.lu[i * n + j] * self.x[j];
            }
            self.x[i] = b;
        }
        for i in (0..n).rev() {
            let mut b = self.x[i];
            for j in i + 1..n {
                b -= self.lu[i * n + j] * self.x[j];
            }
            self.x[i] = b * self.lu[i * n + i];
        }
    }

    // One fixed linear V-cycle with a weighted Jacobi sweep on each side.
    fn cycle(&mut self) {
        if !self.lu.is_empty() {
            self.solve_dense();
            return;
        }
        let nt = self.threads;
        rows(&mut self.x, nt, |i, x| *x = self.a.jacobi[i] * self.rhs[i]);
        if let Some(t) = &mut self.transfer {
            self.a.residual(nt, &self.rhs, &self.x, &mut self.tmp);
            t.coarse.rhs.fill(0.);
            for (&g, &r) in t.group.iter().zip(&self.tmp) {
                t.coarse.rhs[g] += r;
            }
            t.coarse.cycle();
            // Over-relax the correction to compensate for the high energy
            // of piecewise constant interpolation at aggregate interfaces.
            rows(&mut self.x, nt, |i, x| *x += 1.5 * t.coarse.x[t.group[i]]);
        }
        self.a.smooth(nt, &self.rhs, &self.x, &mut self.tmp);
        std::mem::swap(&mut self.tmp, &mut self.x);
    }

    pub(crate) fn correction(&mut self, rhs: impl Fn(usize) -> f64 + Sync) -> &[f64] {
        rows(&mut self.rhs, self.threads, |i, b| *b = rhs(i));
        self.cycle();
        &self.x
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dot(x: &[f64], y: &[f64]) -> f64 {
        x.iter().zip(y).map(|(a, b)| a * b).sum()
    }

    // The manufactured pressure equation is SPD, so use conjugate gradients
    // here. The fully coupled, nonsymmetric Jacobian still uses BiCGSTAB.
    fn check_solve(mg: &mut Amg, exact: &[f64], tol: f64) -> (usize, f64, f64) {
        let n = mg.a.size();
        let nt = mg.threads;
        let mut b = vec![0.; n];
        rows(&mut b, nt, |i, v| *v = mg.a.apply(i, exact));
        let b2 = dot(&b, &b);
        let mut x = vec![0.; n];
        let mut r = b.clone();
        let mut p = vec![0.; n];
        let mut ap = vec![0.; n];
        let mut prev = 1.;
        for iteration in 1..=500 {
            mg.rhs.copy_from_slice(&r);
            mg.cycle();
            let rz = dot(&r, &mg.x);
            assert!(rz > 0. && rz.is_finite());
            let beta = rz / prev;
            for (v, z) in p.iter_mut().zip(&mg.x) {
                *v = *z + beta * *v;
            }
            rows(&mut ap, nt, |i, v| *v = mg.a.apply(i, &p));
            let alpha = rz / dot(&p, &ap);
            for i in 0..n {
                x[i] += alpha * p[i];
                r[i] -= alpha * ap[i];
            }
            if dot(&r, &r) <= tol * tol * b2 {
                // Reevaluate the residual with the original operator. The
                // recursive Krylov estimate is insufficient for this check.
                mg.a.residual(nt, &b, &x, &mut r);
                let rel = (dot(&r, &r) / b2).sqrt();
                for (v, target) in x.iter_mut().zip(exact) {
                    *v -= target;
                }
                let error = (dot(&x, &x) / dot(exact, exact)).sqrt();
                assert!(rel <= 1.02 * tol, "relative residual {rel}");
                return (iteration, rel, error);
            }
            prev = rz;
        }
        panic!(
            "CG iteration limit, relative residual {}",
            (dot(&r, &r) / b2).sqrt()
        );
    }

    #[test]
    fn heterogeneous_pressure_and_numeric_refresh() {
        let width = 64;
        let n = width * width;
        let mut row = vec![0];
        let mut col = vec![];
        let mut a = vec![];
        let k = |i: usize| {
            if (i / width / 8 + i % width / 8) & 1 == 0 {
                1.
            } else {
                1e-6
            }
        };
        for i in 0..n {
            let mut diag = 1e-5;
            let mut connect = |j: usize| {
                let t = 2. / (1. / k(i) + 1. / k(j));
                col.push(j as u32);
                a.push(-t);
                diag += t;
            };
            if i % width > 0 {
                connect(i - 1);
            }
            if i % width + 1 < width {
                connect(i + 1);
            }
            if i >= width {
                connect(i - width);
            }
            if i + width < n {
                connect(i + width);
            }
            col.push(i as u32);
            a.push(diag);
            row.push(a.len());
        }
        let exact: Vec<_> = (0..n).map(|i| 1. + (0.3 * i as f64).sin()).collect();
        let mut mg = Amg::new(row, col, a.clone(), 1).unwrap();
        assert!(mg.transfer.is_some());
        for scale in [1., 2.] {
            mg.refresh(|i| scale * a[i]).unwrap();
            let (_, _, error) = check_solve(&mut mg, &exact, 1e-11);
            assert!(error < 1e-6, "relative error {error}");
        }
        assert!(mg.refresh(|_| f64::NAN).is_none());
    }

    #[test]
    fn threaded_sweep_reproduces_serial_result() {
        let n = 2 * GRAIN + 1;
        let mut data = vec![0; n];
        rows(&mut data, 2, |i, v| *v = i + 1);
        assert!(data.iter().copied().eq(1..=n));
    }

    #[cfg(feature = "amg-bench")]
    fn spe10_operator() -> (Matrix, Vec<f64>) {
        use crate::{
            deck::read_deck,
            fluid::{Fluid, DARCY, FT3_PER_BBL},
        };
        let d = read_deck(".data/spe10/SPE10-MOD02-01.DATA").unwrap();
        assert_eq!((d.nx, d.ny, d.nz), (60, 220, 85));
        assert_eq!(d.tstep.len(), 33);
        assert_eq!(
            d.wells.iter().map(|w| w.cells.len()).collect::<Vec<_>>(),
            [82, 83, 84, 81, 84]
        );
        assert_eq!(d.wells[4].rate, 5000.);
        assert_eq!(d.wells[4].phase, "WATER");
        assert!(d.wells[4].resv);
        let (nx, ny, nz) = (d.nx, d.ny, d.nz);
        let plane = nx * ny;
        let mut local = vec![usize::MAX; plane * nz];
        let mut n = 0;
        for (cell, &active) in local.iter_mut().zip(&d.actnum) {
            if active == 1. {
                *cell = n;
                n += 1;
            }
        }
        assert_eq!(n, 1_094_421);
        let fluid = Fluid::new(&d);
        let dt = d.tuning.unwrap().max_dt;
        let mut mobility = Vec::with_capacity(nz);
        let mut storage = Vec::with_capacity(nz);
        for k in 0..nz {
            let i = k * plane;
            let s = fluid.initial(&d, i, d.tops[i] + d.dz[i] * 0.5);
            let v = fluid.eval(s, f64::INFINITY);
            let lambda = (0..3).map(|j| v.mob[j].0 / v.b[j].0).sum::<f64>();
            let c = (0..3).map(|j| v.mass[j].1 .0[0] / v.b[j].0).sum::<f64>();
            mobility.push(lambda);
            storage.push(c * d.dx[i] * d.dy[i] * d.dz[i] / (FT3_PER_BBL * dt));
        }
        // Symmetric frozen-mobility pressure operator. Eliminate the
        // injector pressure at fixed reservoir rate with a rank-one update.
        let mut well = vec![0.; n];
        let mut inj = Vec::new();
        for w in &d.wells {
            assert_eq!(w.mult, if w.injector { 1. } else { 0.25 });
            for &i in &w.cells {
                let wi = crate::well::connection_index(&d, w, i);
                let conductance = wi * mobility[i / plane];
                if w.injector {
                    inj.push((local[i], conductance));
                } else {
                    well[local[i]] = conductance;
                }
            }
        }
        let total = inj.iter().map(|p| p.1).sum::<f64>();
        let mut row = Vec::with_capacity(n + 1);
        let mut col = Vec::with_capacity(n * 7);
        let mut a = Vec::with_capacity(n * 7);
        let mut exact = Vec::with_capacity(n);
        let mut next_inj = 0;
        row.push(0);
        for (i, &u) in local.iter().enumerate() {
            if u == usize::MAX {
                continue;
            }
            let (x, y, z) = (i % nx, i / nx % ny, i / plane);
            let pi = std::f64::consts::PI;
            exact.push(
                (pi * (x as f64 + 0.5) / nx as f64).cos()
                    + 0.5 * (2. * pi * (y as f64 + 0.5) / ny as f64).cos()
                    + 0.25 * (pi * (z as f64 + 0.5) / nz as f64).cos(),
            );
            let mut diag = storage[z] * d.poro[i] + well[u];
            let mut connect = |j: usize, perm: &[f64], dimension: f64| {
                if local[j] == usize::MAX {
                    return;
                }
                let area = d.dx[i] * d.dy[i] * d.dz[i] / dimension;
                let t = DARCY * area / dimension * (mobility[z] + mobility[j / plane])
                    / (1. / perm[i] + 1. / perm[j]);
                diag += t;
                a.push(-t);
                col.push(local[j] as u32);
            };
            if x > 0 {
                connect(i - 1, &d.permx, d.dx[i]);
            }
            if x + 1 < nx {
                connect(i + 1, &d.permx, d.dx[i]);
            }
            if y > 0 {
                connect(i - nx, &d.permy, d.dy[i]);
            }
            if y + 1 < ny {
                connect(i + nx, &d.permy, d.dy[i]);
            }
            if z > 0 {
                connect(i - plane, &d.permz, d.dz[i]);
            }
            if z + 1 < nz {
                connect(i + plane, &d.permz, d.dz[i]);
            }
            if next_inj < inj.len() && inj[next_inj].0 == u {
                for &(j, c) in &inj {
                    if j == u {
                        continue;
                    }
                    let t = inj[next_inj].1 * c / total;
                    diag += t;
                    a.push(-t);
                    col.push(j as u32);
                }
                next_inj += 1;
            }
            a.push(diag);
            col.push(u as u32);
            row.push(a.len());
        }
        assert_eq!(next_inj, inj.len());
        (Matrix::new(row, col, a), exact)
    }

    #[cfg(feature = "amg-bench")]
    #[test]
    #[ignore = "fetch model 2 with python3 bench/spe10/fetch.py"]
    fn spe10_pressure() {
        use std::time::Instant;
        let (a, exact) = spe10_operator();
        let repeats = std::env::var("DARCY_AMG_REPEATS")
            .unwrap_or("3".into())
            .parse::<usize>()
            .unwrap();
        let mut csv = String::from("trial,threads,active_cells,entries,levels,setup_s,solve_s,iterations,relative_residual,relative_error\n");
        for trial in 1..=repeats {
            let order = if trial % 2 == 1 { [1, 4] } else { [4, 1] };
            for nt in order {
                let (row, col, values) = (a.row.clone(), a.col.clone(), a.a.clone());
                let start = Instant::now();
                let mut mg = Amg::new(row, col, values, nt).unwrap();
                let setup = start.elapsed().as_secs_f64();
                let mut levels = 1;
                let mut l = &mg;
                while let Some(t) = &l.transfer {
                    levels += 1;
                    l = &t.coarse;
                }
                let start = Instant::now();
                let (iterations, r, e) = check_solve(&mut mg, &exact, 1e-8);
                let secs = start.elapsed().as_secs_f64();
                let line = format!(
                    "{trial},{nt},{},{},{levels},{setup:.6},{secs:.6},{iterations},{r:.9e},{e:.9e}",
                    a.size(),
                    a.a.len()
                );
                eprintln!("{line}");
                csv.push_str(&line);
                csv.push('\n');
                assert!(e < 1e-3, "relative error {e}");
            }
        }
        if let Ok(path) = std::env::var("DARCY_AMG_CSV") {
            std::fs::write(path, csv).unwrap();
        }
    }
}
