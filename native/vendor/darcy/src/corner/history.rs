//! History controls on a METRIC, live-oil/wet-gas grid. The Jacobian
//! graph includes the union of scheduled well connections. A trial
//! substep cannot change accepted mass, hysteresis history or well heads.
use super::{
    properties::{primary, Properties},
    wells, Input, Reservoir,
};
use crate::{
    deck::num,
    fluid::{Hydrocarbon, Props, State},
    linear::{Block, System, V},
    model::{fluxes, normalize, update_cell, Face},
    Options, Stats,
};
use std::{
    collections::HashMap,
    path::Path,
    time::{Duration, Instant},
};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Backend {
    #[default]
    Cpu,
    /// Only the coupled linear solve runs on the GPU.
    GpuLinear,
    /// Assemble and solve the reservoir equations on the GPU.
    Gpu,
    /// Also check every GPU residual and matrix block against Rust.
    GpuVerify,
}

#[derive(Clone, Debug)]
pub struct HistoryOptions {
    /// Stop at this one-based DATES entry. Do not parse later controls.
    pub intervals: usize,
    pub backend: Backend,
    /// Retain cell samples at each schedule date for accuracy studies.
    pub snapshots: bool,
    /// Optional ordered substep end times, including every schedule date.
    pub endpoints: Vec<f64>,
}

impl Default for HistoryOptions {
    fn default() -> Self {
        Self {
            intervals: 1,
            backend: Backend::Cpu,
            snapshots: false,
            endpoints: vec![],
        }
    }
}

/// All phase vectors use oil, water, gas order in standard m³ or m³/day.
pub struct Step {
    pub day: f64,
    pub report: bool,
    pub pressure: f64,
    pub rates: [f64; 3],
    pub produced: [f64; 3],
    pub injection: [f64; 3],
    pub injected: [f64; 3],
    pub inventory: [f64; 3],
    pub wells: Vec<WellReport>,
}
pub struct WellReport {
    pub name: String,
    pub bhp: f64,
    pub injector: bool,
    pub rates: [f64; 3],
}
pub struct Sample {
    pub global: usize,
    pub pressure: f64,
    pub sw: f64,
    pub sg: f64,
    pub rs: f64,
    pub rv: f64,
}
/// One-based logical completion coordinates, absolute flowing pressure
/// in bar, and signed surface rates ordered oil, water and gas.
pub struct Completion {
    pub well: String,
    pub ijk: [usize; 3],
    pub pressure: f64,
    pub rates: [f64; 3],
}

pub struct Solution {
    pub completions: Vec<Completion>,
    pub snapshots: Vec<(f64, Vec<Sample>)>,
    pub assembly: Duration,
    pub assemblies: usize,
    pub gpu_assemblies: usize,
    pub max_matrix_difference: f64,
    pub max_residual_difference: f64,
    pub stats: Stats,
    pub steps: Vec<Step>,
    pub cells: Vec<Sample>,
    pub initial: [f64; 3],
    pub setup: Duration,
    pub simulation: Duration,
    pub linear: Duration,
    pub threshold_faces: usize,
}

fn thresholds(input: &Input) -> Result<HashMap<(usize, usize), f64>, String> {
    let mut map = HashMap::new();
    if let Some(rows) = input.keywords.get("THPRES") {
        for row in rows.iter().filter(|r| !r.is_empty()) {
            let [a, b, value] = row.as_slice() else {
                return Err("expected THPRES region pair and explicit pressure".into());
            };
            let region = |s: &str| {
                s.parse::<usize>()
                    .ok()
                    .filter(|&i| i > 0)
                    .ok_or("invalid THPRES region")
            };
            let (a, b) = (region(a)?, region(b)?);
            let p = num(value)?;
            if a == b || p < 0. || !p.is_finite() {
                return Err("invalid THPRES barrier".into());
            }
            if map
                .insert((a.min(b), a.max(b)), p)
                .is_some_and(|prev| prev != p)
            {
                return Err("conflicting THPRES entries for a region pair".into());
            }
        }
    }
    Ok(map)
}

fn system(
    r: &Reservoir,
    schedule: &[wells::Interval],
    gpu: bool,
) -> Result<(System, Vec<Face>), String> {
    let mut graph = vec![vec![]; r.grid.cells.len()];
    let mut faces = Vec::with_capacity(r.connections.len());
    let region = r.input.field("EQLNUM")?;
    let barriers = thresholds(&r.input)?;
    for e in &r.connections {
        let (i, j) = (r.grid.local[e.a], r.grid.local[e.b]);
        let (a, b) = (region[e.a] as usize, region[e.b] as usize);
        let dz = r.grid.cells[i].depth - r.grid.cells[j].depth;
        let threshold = barriers.get(&(a.min(b), a.max(b))).copied().unwrap_or(0.);
        graph[i].push(j);
        graph[j].push(i);
        faces.push(Face {
            i,
            j,
            ij: 0,
            ji: 0,
            trans: e.trans,
            gravity: dz * 0.5 * 9.80665e-5,
            threshold,
        });
    }
    // Eliminating a common well pressure couples every open completion.
    for w in schedule.iter().flat_map(|s| &s.wells) {
        for i in w.cells() {
            graph[i].extend(w.cells());
        }
    }
    let mut sys = System::with_storage(graph, !gpu);
    if !gpu {
        sys.enable_pressure();
    }
    for f in &mut faces {
        f.ij = sys.index(f.i, f.j);
        f.ji = sys.index(f.j, f.i);
    }
    Ok((sys, faces))
}

struct Model {
    sys: System,
    faces: Vec<Face>,
    laws: Properties,
    pv: Vec<f64>,
    volume: f64,
    state: Vec<State>,
    props: Vec<Props>,
    wells: Vec<wells::Well>,
    stats: Stats,
    linear: Duration,
    assembly: Duration,
    assemblies: usize,
    #[cfg(feature = "cuda")]
    device: Option<crate::blackoil::linear::Solver>,
}

impl Model {
    fn average(&self) -> [f64; 3] {
        let mut sum = V::default();
        let mut weight = 0.;
        for (i, s) in self.state.iter().enumerate() {
            let w = self.pv[i] * (1. - s.sw) * self.laws.pv_mult(i, s.p);
            sum = sum + V([s.p, self.props[i].rs.0, self.props[i].rv.0]) * w;
            weight += w;
        }
        (sum * (1. / weight)).0
    }
    fn inventory(&self) -> V {
        self.props
            .iter()
            .zip(&self.pv)
            .fold(V::default(), |acc, (v, &pv)| {
                acc + V(v.mass.map(|m| m.0)) * pv
            })
    }

    #[cfg(feature = "cuda")]
    fn completion_props(&mut self) {
        for i in self.wells.iter().flat_map(|w| w.cells()) {
            self.props[i] = self.laws.eval(i, self.state[i]);
        }
    }

    fn assemble(&mut self, dt: f64, old: &[V]) -> Result<(f64, f64), String> {
        #[cfg(feature = "cuda")]
        if let Some(metric) = self.device.as_ref().and_then(|d| d.metric.as_ref()) {
            metric.clear(&mut self.sys);
            let reference = metric.verifying().then(|| self.wells.clone());
            self.completion_props();
            self.add_wells()?;
            let norms =
                self.device
                    .as_mut()
                    .unwrap()
                    .assemble(&self.sys, &self.state, dt, self.volume)?;
            if let Some(mut wells) = reference {
                // Audit at identical primary variables, including an independent
                // well solve from the same pre-iteration heads and controls.
                std::mem::swap(&mut self.wells, &mut wells);
                self.host_system(dt, old)?;
                self.wells = wells;
                self.device
                    .as_mut()
                    .unwrap()
                    .verify(&self.sys, dt, &self.pv)?;
            }
            return Ok(norms);
        }
        self.host_system(dt, old)
    }

    fn add_wells(&mut self) -> Result<(), String> {
        for w in &mut self.wells {
            let first = w.cells().next().ok_or("well has no active connections")?;
            w.assemble(&self.props, self.laws.pvt(first), &mut self.sys)?;
        }
        Ok(())
    }

    fn host_system(&mut self, dt: f64, old: &[V]) -> Result<(f64, f64), String> {
        let sys = &mut self.sys;
        sys.a.fill(Block::default());
        for (i, v) in self.props.iter_mut().enumerate() {
            *v = self.laws.eval(i, self.state[i]);
            let scale = self.pv[i] / dt;
            sys.rhs[i] = (V(v.mass.map(|m| m.0)) - old[i]) * scale;
            sys.a[sys.diag[i]] = Block(v.mass.map(|m| m.1 * scale));
        }
        fluxes::<true>(&self.faces, &self.props, sys, true);
        self.add_wells()?;
        Ok(normalize(
            &mut self.sys,
            &self.props,
            &self.pv,
            self.volume,
            dt,
            true,
        ))
    }
    fn solve(&mut self, tol: f64) -> Result<bool, String> {
        const LIMIT: usize = 100;
        #[cfg(feature = "cuda")]
        if let Some(device) = &mut self.device {
            let ok = device.solve(&mut self.sys, tol, LIMIT)?;
            self.stats.gpu_cpr = Some(device.stats);
            return Ok(ok);
        }
        Ok(self.sys.solve(tol, LIMIT).is_some())
    }
    fn step(&mut self, dt: f64, old: &[V], opt: &Options) -> Result<bool, String> {
        let mut last = f64::INFINITY;
        let mut previous = f64::INFINITY;
        let mut damping: f64 = 1.;
        const MAX_NEWTON: usize = 18;
        for it in 0..=MAX_NEWTON {
            let start = Instant::now();
            let (cnv, mb) = self.assemble(dt, old)?;
            self.assembly += start.elapsed();
            self.assemblies += 1;
            if opt.verbose {
                eprintln!("dt {dt:.6} Newton {it} cnv {cnv:.3e} mb {mb:.3e}");
            }
            if cnv <= opt.cnv && mb <= opt.balance {
                #[cfg(feature = "cuda")]
                if let Some(device) = &mut self.device {
                    device.accepted(&mut self.props)?;
                }
                self.stats.max_cnv = self.stats.max_cnv.max(cnv);
                self.stats.max_balance = self.stats.max_balance.max(mb);
                self.stats.accepted += 1;
                return Ok(true);
            }
            if !cnv.is_finite() || it == MAX_NEWTON {
                break;
            }
            if it > 2 && cnv > last * 1.1 {
                damping = (damping * 0.75).max(0.4);
            } else if cnv < last * 0.35 && cnv < previous * 0.35 {
                damping = 1.;
            }
            previous = last;
            last = cnv;
            self.stats.newton += 1;
            let start = Instant::now();
            let ok = self.solve(opt.linear_tolerance)?;
            self.linear += start.elapsed();
            self.stats.linear += self.sys.iterations;
            if opt.verbose {
                eprintln!("  BiCGSTAB {} success {ok}", self.sys.iterations);
            }
            if !ok {
                return Ok(false);
            }
            for (i, (s, &x)) in self.state.iter_mut().zip(&self.sys.x).enumerate() {
                let was = s.phase;
                update_cell(s, x, damping, true, true, |s| {
                    let so = (1. - s.sw - s.sg()).max(0.);
                    (self.laws.rs_sat(i, s.p, so), self.laws.rv_sat(i, s.p, so))
                });
                // Seed Rs from the last accepted component ratio when gas
                // disappears. Near the water front, repeatedly resetting to
                // saturated Rs can cause a two-cycle across the phase boundary.
                if was == Hydrocarbon::Both && s.phase == Hydrocarbon::Oil && old[i].0[0] > 0. {
                    s.x = s.x.min(old[i].0[2] / old[i].0[0]);
                }
                // With no hydrocarbon, neither solution ratio can serve as
                // an independent variable. Keep the gas saturation column.
                if s.sw >= 1. {
                    s.phase = Hydrocarbon::Both;
                    s.x = 0.;
                }
            }
        }
        Ok(false)
    }
    fn samples(&self, r: &Reservoir) -> Vec<Sample> {
        self.state
            .iter()
            .enumerate()
            .map(|(i, s)| Sample {
                global: r.grid.cells[i].global,
                pressure: s.p,
                sw: s.sw,
                sg: s.sg(),
                rs: self.props[i].rs.0,
                rv: self.props[i].rv.0,
            })
            .collect()
    }

    fn advance(
        &mut self,
        schedule: Vec<wells::Interval>,
        opt: &Options,
        run: &HistoryOptions,
        mut emit: impl FnMut(&Self, f64),
    ) -> Result<Vec<Step>, String> {
        let mut day = 0.;
        let mut reports = Vec::new();
        let mut produced = V::default();
        let mut injected = V::default();
        let initial = self.inventory();
        let mut ends = run.endpoints.iter().copied().peekable();
        for mut interval in schedule {
            // Transfer only accepted completion state. Use the freshly parsed
            // control and target even if a well keeps the same name.
            for w in &mut interval.wells {
                if let Some(old) = self.wells.iter().find(|prev| prev.name == w.name) {
                    w.inherit(old);
                }
            }
            self.wells = interval.wells;
            let mut dt = interval.initial_dt;
            let max_dt = opt.max_dt.min(interval.max_dt);
            while day < interval.days {
                let stop = ends.peek().copied().unwrap_or(interval.days);
                dt = if run.endpoints.is_empty() {
                    dt.min(max_dt).min(stop - day)
                } else {
                    (stop - day).min(opt.max_dt)
                };
                if !(dt.is_finite() && day + dt > day) {
                    return Err("invalid timestep".into());
                }
                let old: Vec<_> = self.props.iter().map(|v| V(v.mass.map(|m| m.0))).collect();
                #[cfg(feature = "cuda")]
                if let Some(device) = &mut self.device {
                    device.begin(&self.laws, &old)?;
                    if device.metric.is_some() {
                        self.completion_props();
                    }
                }
                let [pressure, rs, rv] = self.average();
                if !pressure.is_finite() {
                    return Err("empty hydrocarbon volume".into());
                }
                for w in &mut self.wells {
                    let first = w.cells().next().ok_or("well has no active connections")?;
                    w.prepare(&self.props, self.laws.pvt(first), pressure, rs, rv);
                }
                let previous = self.state.clone();
                let wells = self.wells.clone();
                while !self.step(dt, &old, opt)? {
                    self.stats.rejected += 1;
                    dt *= 0.5;
                    if dt < 1e-4 || day + dt <= day {
                        return Err(format!("failed to converge at day {day}"));
                    }
                    self.state.copy_from_slice(&previous);
                    self.wells.clone_from(&wells);
                }
                day += dt;
                if (day - stop).abs() <= 1e-10 {
                    day = stop;
                    ends.next();
                }
                for (i, &s) in self.state.iter().enumerate() {
                    self.laws.accept(i, s);
                }
                let mut rates = V::default();
                let mut injection = V::default();
                for w in &self.wells {
                    if w.injector() {
                        injection = injection - V(w.q);
                    } else {
                        rates = rates + V(w.q);
                    }
                }
                produced = produced + rates * dt;
                injected = injected + injection * dt;
                let inventory = self.inventory();
                let error = inventory + produced - injected - initial;
                for k in 0..3 {
                    self.stats.inventory_error[k] =
                        self.stats.inventory_error[k].max(error.0[k].abs() / initial.0[k].max(1.));
                }
                let report = day == interval.days;
                if opt.verbose {
                    eprintln!("accepted day {day:.8} dt {dt:.8} report {report}");
                }
                if report {
                    emit(self, day);
                }
                reports.push(Step {
                    day,
                    report,
                    pressure: self.average()[0],
                    rates: rates.0,
                    produced: produced.0,
                    injection: injection.0,
                    injected: injected.0,
                    inventory: inventory.0,
                    wells: self
                        .wells
                        .iter()
                        .map(|w| WellReport {
                            name: w.name.clone(),
                            bhp: w.bhp,
                            injector: w.injector(),
                            rates: w.q,
                        })
                        .collect(),
                });
                dt *= interval.growth;
            }
        }
        Ok(reports)
    }
}

pub fn first_interval(
    path: impl AsRef<Path>,
    opt: &Options,
    gpu: bool,
) -> Result<Solution, String> {
    simulate(
        path,
        opt,
        &HistoryOptions {
            backend: if gpu { Backend::Gpu } else { Backend::Cpu },
            ..Default::default()
        },
    )
}

/// Run a prefix of the schedule, retaining the full reservoir and well
/// state at report boundaries. Times and volumes are cumulative from START.
pub fn simulate(
    path: impl AsRef<Path>,
    opt: &Options,
    run: &HistoryOptions,
) -> Result<Solution, String> {
    let gpu = run.backend != Backend::Cpu;
    let start = Instant::now();
    #[cfg(not(feature = "cuda"))]
    if gpu {
        return Err("GPU history requires --features cuda".into());
    }
    if !(opt.max_dt > 0.
        && opt.cnv.is_finite()
        && opt.cnv > 0.
        && opt.balance.is_finite()
        && opt.balance > 0.
        && (0.0..1.).contains(&opt.linear_tolerance)
        && opt.linear_tolerance > 0.)
    {
        return Err("invalid timestep or tolerance".into());
    }
    let path = path.as_ref();
    let r = Reservoir::read(path)?;
    let init = r.initialize()?;
    let schedule = wells::read_schedule(path, &r, run.intervals)?;
    let first = schedule.first().ok_or("no dates requested")?;
    if schedule.iter().any(|entry| entry.vappars != first.vappars) {
        return Err("changing VAPPARS between intervals is unsupported".into());
    }
    if !run.endpoints.is_empty()
        && (run.endpoints.iter().any(|d| !d.is_finite() || *d <= 0.)
            || run.endpoints.windows(2).any(|p| p[0] >= p[1])
            || schedule
                .iter()
                .any(|entry| !run.endpoints.contains(&entry.days))
            || run.endpoints.last() != schedule.last().map(|entry| &entry.days))
    {
        return Err(
            "step endpoints must increase and include all requested DATES through the last date"
                .into(),
        );
    }
    let laws = Properties::new(&r.input, &r.grid, &init, first.vappars)?;
    let state: Vec<_> = init.iter().map(primary).collect();
    let props = state
        .iter()
        .enumerate()
        .map(|(i, &s)| laws.eval(i, s))
        .collect();
    let (sys, faces) = system(&r, &schedule, gpu)?;
    let threshold_faces = faces.iter().filter(|f| f.threshold > 0.).count();
    let pv: Vec<_> = r.grid.cells.iter().map(|c| c.pv).collect();
    #[cfg(feature = "cuda")]
    let device = if gpu {
        let mut d = crate::blackoil::linear::Solver::new(&sys, &faces)?;
        if run.backend != Backend::GpuLinear {
            let mut slots = vec![];
            for w in schedule.iter().flat_map(|interval| &interval.wells) {
                for i in w.cells() {
                    slots.extend(w.cells().map(|j| (i, j)));
                }
            }
            slots.sort_unstable();
            slots.dedup();
            d.init_metric(
                &sys,
                &faces,
                &laws,
                &pv,
                &slots,
                run.backend == Backend::GpuVerify,
            )?;
        }
        Some(d)
    } else {
        None
    };
    let mut model = Model {
        sys,
        faces,
        laws,
        volume: pv.iter().sum(),
        pv,
        state,
        props,
        wells: vec![],
        stats: Stats {
            active: init.len(),
            ..Stats::default()
        },
        linear: Duration::ZERO,
        assembly: Duration::ZERO,
        assemblies: 0,
        #[cfg(feature = "cuda")]
        device,
    };
    let initial = model.inventory().0;
    let setup = start.elapsed();
    let start = Instant::now();
    let mut snapshots = vec![];
    let steps = model.advance(schedule, opt, run, |m, day| {
        if run.snapshots {
            snapshots.push((day, m.samples(&r)))
        }
    })?;
    let simulation = start.elapsed();
    let cells = model.samples(&r);
    let [nx, ny, _] = r.grid.dims;
    let mut completions = Vec::new();
    for w in &model.wells {
        for (i, pressure, rates) in w.perforations() {
            let g = r.grid.cells[i].global;
            completions.push(Completion {
                well: w.name.clone(),
                ijk: [g % nx + 1, g / nx % ny + 1, g / (nx * ny) + 1],
                pressure,
                rates,
            });
        }
    }
    #[cfg(feature = "cuda")]
    let (gpu_assemblies, max_matrix_difference, max_residual_difference) = model
        .device
        .as_ref()
        .and_then(|d| d.metric.as_ref())
        .map_or((0, 0., 0.), |m| (m.calls, m.max_matrix, m.max_residual));
    #[cfg(not(feature = "cuda"))]
    let (gpu_assemblies, max_matrix_difference, max_residual_difference) = (0, 0., 0.);
    Ok(Solution {
        snapshots,
        assembly: model.assembly,
        assemblies: model.assemblies,
        gpu_assemblies,
        max_matrix_difference,
        max_residual_difference,
        completions,
        stats: model.stats,
        steps,
        cells,
        initial,
        setup,
        simulation,
        linear: model.linear,
        threshold_faces,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fluid::{c, D};

    #[test]
    fn threshold_is_symmetric_and_explicit() {
        let mut input = Input::default();
        let record = |r: &str| r.split_whitespace().map(String::from).collect();
        input.keywords.insert(
            "THPRES".into(),
            vec![record("1 3 0.5"), record("3 1 0.5"), vec![]],
        );
        assert_eq!(thresholds(&input).unwrap(), HashMap::from([((1, 3), 0.5)]));
        let rows = input.keywords.get_mut("THPRES").unwrap();
        rows[1] = record("3 1 0.2");
        assert!(thresholds(&input).is_err());
        input.keywords.get_mut("THPRES").unwrap()[1] = record("1 2 *");
        assert!(thresholds(&input).is_err());
    }

    #[test]
    fn threshold_cuts_phase_potential_and_jacobian() {
        let mut sys = System::new(vec![vec![1], vec![0]]);
        let face = Face {
            i: 0,
            j: 1,
            ij: 1,
            ji: 2,
            gravity: 0.001,
            trans: 2.,
            threshold: 1.,
        };
        let prop = |p, m| {
            let mut v = Props::default();
            v.pressure[0] = D(p, V([1., 0., 0.]));
            v.rho[0] = c(500.);
            v.mob[0] = c(m);
            v.rs = c(3.);
            v
        };
        // Gravity consumes 1 bar. The next bar is the inter-region barrier.
        for (p, q, dq) in [
            (10., 0., 0.),
            (11., 0., 0.),
            (12., 0., 0.),
            (13., 4., 4.),
            (9., -6., 6.),
        ] {
            sys.rhs.fill(V::default());
            sys.a.fill(Block::default());
            fluxes::<true>(
                std::slice::from_ref(&face),
                &[prop(p, 2.), prop(10., 3.)],
                &mut sys,
                true,
            );
            assert_eq!(sys.rhs[0].0, [q, 0., 3. * q]);
            assert_eq!(sys.rhs[1].0, [-q, 0., -3. * q]);
            for (a, sign) in sys.a.iter().zip([1., -1., -1., 1.]) {
                assert_eq!(a.0[0].0[0], sign * dq);
                assert_eq!(a.0[2].0[0], sign * dq * 3.);
            }
        }
    }
}
