#[path = "coupling.rs"]
pub mod coupling;

use crate::deck::Deck;
use crate::fluid::{c, Fluid, Hydrocarbon, Props, State, DARCY, FT3_PER_BBL};
use crate::linear::{Block, System, V};
use crate::well::Well;

#[derive(Clone, Debug)]
pub struct Options {
    pub max_dt: f64,
    pub cnv: f64,
    pub balance: f64,
    pub linear_tolerance: f64,
    pub verbose: bool,
    pub blocks: Vec<usize>,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            max_dt: f64::INFINITY,
            cnv: 1e-4,
            balance: 1e-7,
            linear_tolerance: 0.01,
            verbose: false,
            blocks: vec![],
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Stats {
    pub active: usize,
    pub accepted: usize,
    pub rejected: usize,
    pub newton: usize,
    pub linear: usize,
    pub max_cnv: f64,
    pub max_balance: f64,
    pub inventory_error: [f64; 3],
    #[cfg(feature = "cuda")]
    pub gpu_cpr: Option<crate::blackoil::CprStats>,
}

pub type BlockSample = (usize, f64, f64, f64, f64, f64);

#[derive(Clone, Debug)]
pub struct Report {
    pub day: f64,
    pub pressure: f64,
    /// Component order is oil, water, gas.
    pub production: [f64; 3],
    pub injection: [f64; 3],
    pub produced: [f64; 3],
    pub injected: [f64; 3],
    pub bhp: Vec<(String, f64)>,
    /// One-based block number, pressure, water and gas saturation, Rs, Rv.
    pub blocks: Vec<BlockSample>,
}

pub(crate) struct Face {
    pub i: usize,
    pub j: usize,
    pub ij: usize,
    pub ji: usize,
    pub trans: f64,
    pub gravity: f64,
    pub threshold: f64,
}

/// Conservative two-point flux and both sides of its block Jacobian.
pub(crate) fn fluxes<const METRIC: bool>(
    faces: &[Face],
    props: &[Props],
    sys: &mut System,
    wet: bool,
) {
    for f in faces {
        let (i, j) = (f.i, f.j);
        let (a, b) = (&props[i], &props[j]);
        let mut q = V::default();
        let mut left = Block::default();
        let mut right = Block::default();
        for k in 0..3 {
            let u = a.pressure[k] - a.rho[k] * f.gravity;
            let v = b.pressure[k] + b.rho[k] * f.gravity;
            let mut dp = u.0 - v.0;
            // THPRES is a dead band on each phase potential. In the
            // blocked region its derivative vanishes as well as its flux.
            if f.threshold > 0. {
                if dp.abs() <= f.threshold {
                    continue;
                }
                dp -= f.threshold.copysign(dp);
            }
            // Hydrostatic cells can differ by a few ulps across CPU and
            // CUDA. Choose the same upwind derivative on both sides of a
            // metric face in this case. Do not change the potential itself.
            let from_i = if METRIC && dp.abs() <= 1e-10 {
                i < j
            } else {
                dp >= 0.
            };
            let up = if from_i { a } else { b };
            let m = up.mob[k] * f.trans;
            let flux = m * dp;
            let mut dl = u.1 * m.0;
            let mut dr = v.1 * (-m.0);
            if from_i {
                dl = dl + flux.1;
            } else {
                dr = dr + flux.1;
            }
            q.0[k] += flux.0;
            left.0[k] = left.0[k] + dl;
            right.0[k] = right.0[k] + dr;
            if k == 0 {
                let rs = up.rs;
                q.0[2] = flux.0 * rs.0;
                left.0[2] = dl * rs.0;
                right.0[2] = dr * rs.0;
                if from_i {
                    left.0[2] = left.0[2] + rs.1 * flux.0;
                } else {
                    right.0[2] = right.0[2] + rs.1 * flux.0;
                }
            } else if k == 2 && wet {
                let rv = up.rv;
                q.0[0] += flux.0 * rv.0;
                left.0[0] = left.0[0] + dl * rv.0;
                right.0[0] = right.0[0] + dr * rv.0;
                if from_i {
                    left.0[0] = left.0[0] + rv.1 * flux.0;
                } else {
                    right.0[0] = right.0[0] + rv.1 * flux.0;
                }
            }
        }
        sys.rhs[i] = sys.rhs[i] + q;
        sys.rhs[j] = sys.rhs[j] - q;
        sys.a[sys.diag[i]] += left;
        sys.a[f.ij] += right;
        sys.a[f.ji] -= left;
        sys.a[sys.diag[j]] -= right;
    }
}

pub(crate) fn normalize(
    sys: &mut System,
    props: &[Props],
    pv: &[f64],
    volume: f64,
    dt: f64,
    wet: bool,
) -> (f64, f64) {
    // Convert residuals to reservoir volumes. Keep an independent global
    // balance on untransformed component residuals to catch cancellation.
    let mut sum = V::default();
    let mut scale = V::default();
    let mut cnv: f64 = 0.;
    for (i, v) in props.iter().enumerate() {
        let mut inv = v.b.map(|b| 1. / b.0);
        let r = &mut sys.rhs[i];
        if !r.0.iter().all(|x| x.is_finite()) || inv.iter().any(|&x| x <= 0. || !x.is_finite()) {
            return (f64::INFINITY, f64::INFINITY);
        }
        sum = sum + *r;
        scale = scale + V(inv) * pv[i];
        let gas = r.0[2];
        r.0[2] -= r.0[0] * v.rs.0;
        if wet {
            let det = 1. - v.rs.0 * v.rv.0;
            if det <= 0. {
                return (f64::INFINITY, f64::INFINITY);
            }
            inv[0] /= det;
            inv[2] /= det;
            r.0[0] -= gas * v.rv.0;
        }
        for (a, &b) in r.0.iter_mut().zip(&inv) {
            *a *= b;
        }
        cnv = cnv.max(r.norm() * dt / pv[i]);
        for b in &mut sys.a[sys.row[i]..sys.row[i + 1]] {
            let gas = b.0[2];
            b.0[2] = gas - b.0[0] * v.rs.0;
            if wet {
                b.0[0] = b.0[0] - gas * v.rv.0;
            }
            for (row, &f) in b.0.iter_mut().zip(&inv) {
                *row = *row * f;
            }
        }
    }
    let mb = V(std::array::from_fn(|k| sum.0[k] * scale.0[k])).norm() * dt / (volume * volume);
    (cnv, mb)
}

pub(crate) fn update_cell(
    s: &mut State,
    x: V,
    damping: f64,
    live: bool,
    wet: bool,
    saturation_limits: impl FnOnce(State) -> (f64, f64),
) {
    let [dp, dw, dx] = x.0;
    let size = dw.abs().max(if s.phase == Hydrocarbon::Both {
        dx.abs().max((dw + dx).abs())
    } else {
        0.
    });
    let factor = damping
        .min(0.2 / size)
        .min(if dp > 0. { 0.5 * s.p / dp } else { 1. });
    s.p -= factor * dp;
    s.sw = (s.sw - factor * dw).clamp(0., 1.);
    s.x -= factor * dx;
    let (max_rs, max_rv) = saturation_limits(*s);
    match s.phase {
        Hydrocarbon::Both if s.x < 0. && live => {
            s.phase = Hydrocarbon::Oil;
            s.x = max_rs;
        }
        Hydrocarbon::Both if wet && s.x > 1. - s.sw => {
            s.phase = Hydrocarbon::Gas;
            s.x = max_rv;
        }
        Hydrocarbon::Both => s.x = s.x.clamp(0., 1. - s.sw),
        Hydrocarbon::Oil if s.x > max_rs + 1e-10 => {
            s.phase = Hydrocarbon::Both;
            s.x = 0.;
        }
        Hydrocarbon::Oil => s.x = s.x.clamp(0., max_rs),
        Hydrocarbon::Gas if s.x > max_rv + 1e-10 => {
            s.phase = Hydrocarbon::Both;
            s.x = 1. - s.sw;
        }
        Hydrocarbon::Gas => s.x = s.x.clamp(0., max_rv),
    }
}

struct Model<'a> {
    d: &'a Deck,
    fluid: Fluid,
    local: Vec<usize>,
    pv: Vec<f64>,
    volume: f64,
    faces: Vec<Face>,
    wells: Vec<Well>,
    state: Vec<State>,
    props: Vec<Props>,
    initial: Vec<V>,
    limit: Vec<f64>,
    sys: System,
    stats: Stats,
    injected: V,
    produced: V,
}

// The CPU and CUDA paths must use identical active-cell maps, layer overlaps,
// gravity signs and extra edges needed to eliminate well pressures.
pub(crate) struct Grid {
    pub local: Vec<usize>,
    pub pv: Vec<f64>,
    pub state: Vec<State>,
    pub faces: Vec<Face>,
    pub graph: Vec<Vec<usize>>,
}
impl Grid {
    pub fn new(d: &Deck, fluid: &Fluid) -> Result<Self, String> {
        let plane = d.nx * d.ny;
        let mut local = vec![usize::MAX; plane * d.nz];
        let mut pv = vec![];
        let mut state = vec![];
        // Shortest directions first keeps strong vertical neighbors adjacent.
        let mut dims = [(d.nx, 1), (d.ny, d.nx), (d.nz, plane)];
        dims.sort_by_key(|&(n, _)| n);

        let depth = |i: usize| d.tops[i] + 0.5 * d.dz[i];
        for k in 0..dims[2].0 {
            for j in 0..dims[1].0 {
                for i in 0..dims[0].0 {
                    let g = i * dims[0].1 + j * dims[1].1 + k * dims[2].1;
                    if d.actnum[g] == 0. {
                        continue;
                    }
                    local[g] = pv.len();

                    pv.push(d.poro[g] * d.dx[g] * d.dy[g] * d.dz[g] / FT3_PER_BBL);
                    state.push(fluid.initial(d, g, depth(g)));
                }
            }
        }
        let n = pv.len();
        if n == 0 {
            return Err("empty active grid".into());
        }
        let mut faces = Vec::with_capacity(3 * n);
        let mut graph = vec![vec![]; n];
        // Flat TOPS faces form stair steps. Adjacent columns may contact
        // different layers. Sweep each pair of columns once, also consuming
        // the intervals of inactive cells so no spurious bridges are made.
        let mut connect = |g: usize, h: usize, trans: f64| {
            let (i, j) = (local[g], local[h]);
            if i == usize::MAX || j == usize::MAX {
                return;
            }
            graph[i].push(j);
            graph[j].push(i);
            faces.push(Face {
                i,
                j,
                ij: 0,
                ji: 0,
                trans,
                threshold: 0.,
                gravity: (depth(g) - depth(h)) / 288.,
            });
        };
        for g in 0..plane {
            for k in 1..d.nz {
                let a = g + (k - 1) * plane;
                let b = a + plane;
                let bottom = d.tops[a] + d.dz[a];
                if (d.tops[b] - bottom).abs() > 1e-5 {
                    return Err(format!("non-contiguous grid column at cell {}", b + 1));
                }
                let half = |i: usize| d.dz[i] / (d.permz[i] * d.dx[i] * d.dy[i]);
                connect(a, b, 2. * DARCY / (half(a) + half(b)));
            }
            for (last, step, delta, width, perm) in [
                (g % d.nx == d.nx - 1, 1, &d.dx, &d.dy, &d.permx),
                (g / d.nx == d.ny - 1, d.nx, &d.dy, &d.dx, &d.permy),
            ] {
                if last {
                    continue;
                }
                let (mut a, mut b) = (g, g + step);
                while a < local.len() && b < local.len() {
                    let (za, zb) = (d.tops[a] + d.dz[a], d.tops[b] + d.dz[b]);
                    let overlap = za.min(zb) - d.tops[a].max(d.tops[b]);
                    if overlap > 1e-8 {
                        let area = width[a].min(width[b]) * overlap;
                        let trans = 2. * DARCY * area / (delta[a] / perm[a] + delta[b] / perm[b]);
                        connect(a, b, trans);
                    }
                    if za <= zb {
                        a += plane;
                    }
                    if zb <= za {
                        b += plane;
                    }
                }
            }
        }
        faces.sort_unstable_by_key(|f| f.i);
        for set in std::iter::once(&d.wells).chain(d.controls.values()) {
            for w in set {
                for &g in &w.cells {
                    if local[g] == usize::MAX {
                        return Err(format!("inactive cell in {}", w.name));
                    }
                    graph[local[g]].extend(w.cells.iter().map(|&h| local[h]));
                }
            }
        }

        Ok(Self {
            local,
            pv,
            state,
            faces,
            graph,
        })
    }
}

impl<'a> Model<'a> {
    fn new(d: &'a Deck) -> Result<Self, String> {
        let fluid = Fluid::new(d);
        let Grid {
            local,
            pv,
            state,
            mut faces,
            graph,
        } = Grid::new(d, &fluid)?;
        let n = pv.len();
        let mut sys = System::new(graph);
        sys.enable_pressure();
        for f in &mut faces {
            f.ij = sys.index(f.i, f.j);
            f.ji = sys.index(f.j, f.i);
        }
        let props: Vec<_> = state
            .iter()
            .map(|&s| fluid.eval(s, f64::INFINITY))
            .collect();
        Ok(Self {
            d,
            fluid,
            local,
            pv,
            volume: 0.,
            faces,
            wells: vec![],
            state,
            props,
            initial: vec![V::default(); n],
            limit: vec![0.; n],
            sys,
            stats: Stats {
                active: n,
                ..Stats::default()
            },
            injected: V::default(),
            produced: V::default(),
        })
    }

    fn begin_step(&mut self) -> Result<(), String> {
        for ((m, limit), v) in self
            .initial
            .iter_mut()
            .zip(&mut self.limit)
            .zip(&self.props)
        {
            *m = V(v.mass.map(|a| a.0));
            *limit = v.rs.0;
        }
        // Single PVT region. Like the field voidage control, freeze the
        // conversion at the previous accepted hydrocarbon-weighted pressure.
        if self.wells.iter().any(|w| w.resv.is_some()) {
            let inv_bw = self.fluid.water_pvt(c(self.field_pressure()))[0].0;
            for w in &mut self.wells {
                w.set_voidage(inv_bw);
            }
        }
        for w in &mut self.wells {
            w.head(&self.props, &self.fluid)
                .ok_or_else(|| format!("invalid startup column for {}", w.name))?;
        }
        Ok(())
    }

    fn assemble(&mut self, dt: f64) -> (f64, f64) {
        let sys = &mut self.sys;
        sys.a.fill(Block::default());
        for (i, v) in self.props.iter_mut().enumerate() {
            *v = self
                .fluid
                .eval(self.state[i], self.limit[i] + dt * self.d.drsdt);
            let a = self.pv[i] / dt;
            sys.rhs[i] = (V(v.mass.map(|m| m.0)) - self.initial[i]) * a;
            sys.a[sys.diag[i]] = Block(v.mass.map(|m| m.1 * a));
        }
        fluxes::<false>(&self.faces, &self.props, sys, self.fluid.wet());
        for w in &mut self.wells {
            if w.assemble(&self.props, sys).is_none() {
                return (f64::INFINITY, f64::INFINITY);
            }
        }
        normalize(
            sys,
            &self.props,
            &self.pv,
            self.volume,
            dt,
            self.fluid.wet(),
        )
    }

    fn update(&mut self, damping: f64, dt: f64) {
        for ((s, x), &limit) in self.state.iter_mut().zip(&self.sys.x).zip(&self.limit) {
            update_cell(s, *x, damping, self.fluid.live(), self.fluid.wet(), |s| {
                (
                    self.fluid.sat_rs(c(s.p)).0.min(limit + dt * self.d.drsdt),
                    self.fluid.sat_rv(c(s.p)).0,
                )
            });
        }
    }

    fn step(&mut self, dt: f64, opt: &Options) -> Option<usize> {
        let t = self.d.tuning.unwrap_or_default();
        let mut last = f64::INFINITY;
        let mut damping: f64 = 1.;
        for it in 0..=t.max_newton {
            let (cnv, mb) = self.assemble(dt);
            if opt.verbose {
                eprintln!(" dt {dt:.6} Newton {it} cnv {cnv:.3e} mb {mb:.3e}");
            }
            if it >= t.min_newton && cnv <= opt.cnv && mb <= opt.balance {
                self.stats.max_cnv = self.stats.max_cnv.max(cnv);
                self.stats.max_balance = self.stats.max_balance.max(mb);
                self.stats.accepted += 1;
                for w in &self.wells {
                    if w.injector {
                        self.injected = self.injected + w.q * dt;
                    } else {
                        self.produced = self.produced + w.q * dt;
                    }
                }
                return Some(it);
            }
            if !cnv.is_finite() || it == t.max_newton {
                break;
            }
            if it > 2 && cnv > last * 1.1 {
                damping = (damping * 0.75).max(0.4);
            } else if cnv < last * 0.35 {
                damping = 1.;
            }
            last = cnv;
            self.stats.newton += 1;
            let result = self.sys.solve(opt.linear_tolerance, t.max_linear);
            self.stats.linear += self.sys.iterations;
            let n = result?;

            if opt.verbose {
                eprintln!("  BiCGSTAB {n}");
            }
            self.update(damping, dt);
        }
        None
    }

    fn inventory(&self) -> V {
        self.props
            .iter()
            .zip(&self.pv)
            .fold(V::default(), |v, (p, &pv)| v + V(p.mass.map(|m| m.0)) * pv)
    }

    fn field_pressure(&self) -> f64 {
        let mut p = 0.;
        let mut weight = 0.;
        for (s, &pv) in self.state.iter().zip(&self.pv) {
            p += s.p * pv * (1. - s.sw);
            weight += pv * (1. - s.sw);
        }
        if weight == 0. {
            weight = self.volume;
            p = self
                .state
                .iter()
                .zip(&self.pv)
                .map(|(s, pv)| s.p * pv)
                .sum();
        }
        p / weight
    }

    fn report(&self, day: f64, opt: &Options) -> Report {
        let mut prod = V::default();
        let mut inj = V::default();
        let mut bhp = vec![];
        for w in &self.wells {
            bhp.push((w.name.clone(), w.bhp));
            if w.injector {
                inj = inj + w.q;
            } else {
                prod = prod + w.q;
            }
        }
        let blocks = opt
            .blocks
            .iter()
            .map(|&g| {
                let i = self.local[g - 1];
                let s = self.state[i];
                (g, s.p, s.sw, s.sg(), self.props[i].rs.0, self.props[i].rv.0)
            })
            .collect();
        Report {
            day,
            pressure: self.field_pressure(),
            production: prod.0,
            injection: inj.0,
            produced: self.produced.0,
            injected: self.injected.0,
            bhp,
            blocks,
        }
    }
}

/// Advance every report step. Failed nonlinear trials are discarded before
/// decreasing the time step. The callback runs only at requested report times.
pub fn simulate(d: &Deck, opt: &Options, mut emit: impl FnMut(Report)) -> Result<Stats, String> {
    let mut m = Model::new(d)?;
    for &g in &opt.blocks {
        if g == 0 || g > m.local.len() || m.local[g - 1] == usize::MAX {
            return Err(format!("invalid or inactive output block {g}"));
        }
    }
    if !(opt.max_dt >= 1e-9
        && opt.cnv > 0.
        && opt.cnv.is_finite()
        && opt.balance > 0.
        && opt.balance.is_finite()
        && opt.linear_tolerance > 0.
        && opt.linear_tolerance < 1.)
    {
        return Err("invalid tolerance or step size".into());
    }
    m.volume = m.pv.iter().sum();
    let first = m.inventory();
    let mut day = 0.;
    let tuning = d.tuning.unwrap_or_default();
    let max_dt = opt.max_dt.min(tuning.max_dt);
    let mut dt = tuning.initial_dt.min(max_dt);
    let mut old = m.state.clone();
    for (step, &length) in d.tstep.iter().enumerate() {
        if let Some(ws) = d
            .controls
            .get(&step)
            .or_else(|| (step == 0).then_some(&d.wells))
        {
            let previous = std::mem::take(&mut m.wells);
            m.wells = ws
                .iter()
                .map(|w| Well::new(d, w, &m.local))
                .collect::<Result<_, _>>()?;
            for (w, old) in m.wells.iter_mut().zip(&previous) {
                w.inherit_column(old);
            }
        }
        let target = day + length;
        let mut retry = false;
        while target - day > 1e-9 {
            let remaining = target - day;
            let trial = if dt + 1e-9 < remaining && dt * 1.25 > remaining {
                remaining * 0.5
            } else {
                dt.min(remaining)
            };
            if day + trial <= day {
                return Err("time step too small to advance".into());
            }
            // Cache all quantities from the accepted state once. A rejected
            // trial may have switched gas phases or changed well flow rates.
            if !retry {
                old.copy_from_slice(&m.state);
                m.begin_step()?;
            }
            if let Some(n) = m.step(trial, opt) {
                retry = false;
                day += trial;
                let grow = match n {
                    0..=4 => 3.,
                    5..=7 => 2.,
                    8..=9 => 1.3,
                    10 => 1.,
                    _ => 0.6,
                };
                dt = (trial * grow).max(tuning.min_dt).min(max_dt);
                if opt.verbose {
                    eprintln!("accepted day {day:.6}");
                }
            } else {
                m.stats.rejected += 1;
                m.state.copy_from_slice(&old);
                retry = true;
                dt = trial * 0.35;
                if dt < tuning.min_dt.min(max_dt) {
                    return Err(format!(
                        "failed to converge at day {day:.8} (report {})",
                        step + 1
                    ));
                }
            }
        }
        day = target;
        emit(m.report(day, opt));
    }
    let delta = m.inventory() - first + m.produced - m.injected;
    m.stats.inventory_error = std::array::from_fn(|i| {
        delta.0[i] / (first.0[i] + m.injected.0[i]).max(m.produced.0[i]).max(1.)
    });
    Ok(m.stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stepped_columns_connect_overlapping_layers_only() {
        let mut d = crate::deck::read_deck("tests/small.DATA").unwrap();
        d.wells.clear();
        d.controls.clear();
        d.nx = 2;
        d.nz = 2;
        d.tops = vec![5000., 5040., 5040., 5080.];
        for array in [
            &mut d.dx,
            &mut d.dy,
            &mut d.dz,
            &mut d.poro,
            &mut d.permx,
            &mut d.permy,
            &mut d.permz,
            &mut d.actnum,
            &mut d.pressure,
            &mut d.swat,
            &mut d.sgas,
            &mut d.rs,
        ] {
            array.push(array[0]);
        }
        let m = Model::new(&d).unwrap();
        assert_eq!(m.faces.len(), 3);
        let horizontal = m
            .faces
            .iter()
            .find(|f| f.i == m.local[2] && f.j == m.local[1])
            .unwrap();
        assert_eq!(horizontal.gravity, 0.);
        assert!((horizontal.trans - DARCY * 40. * 150.).abs() < 1e-10);
        d.actnum[2] = 0.;
        let m = Model::new(&d).unwrap();
        assert_eq!(m.faces.len(), 1);
    }
}
