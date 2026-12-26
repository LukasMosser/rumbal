//! Transactional FIELD black-oil steps. A session owns one solver workspace.
//! Each trial starts at the last accepted state, including the well columns.
//! Dropping the trial rejects it. Only accepting a trial advances the clock.
//!
//! ```
//! use darcy::{coupling::{Session, Control}, deck::read_deck, Options};
//! let d = read_deck("tests/small.DATA")?;
//! let mut reservoir = Session::new(&d, &Options::default())?;
//! let trial = reservoir.evaluate(0.5, &[
//!     ("P1", Control::Bhp(2450.)),
//!     ("I1", Control::Rate { rate: 800., bhp_limit: 4000. }),
//! ])?;
//! assert_eq!(reservoir.current().report.day, 0.);
//! assert_eq!(reservoir.accept(trial)?.report.day, 0.5);
//! # Ok::<(), String>(())
//! ```
use super::{Model, State, Well, V};
use crate::{
    deck::{Deck, DeckWell},
    Options, Report, Stats,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

#[cfg(feature = "cuda")]
use crate::blackoil::{coupled as gpu, Preconditioner};

/// Pressure in psia. Rates are positive STB/day for oil or water and Mscf/day
/// for gas. The deck defines the target phase and production/injection direction.
#[derive(Clone, Copy, Debug)]
pub enum Control {
    Bhp(f64),
    /// Minimum BHP for producers, maximum for injectors. Surface rates only.
    Rate {
        rate: f64,
        bhp_limit: f64,
    },
    Shut,
}

#[derive(Debug, Clone)]
pub struct CompletionFlow {
    /// One-based global grid block.
    pub block: usize,
    /// Lagged hydrostatic pressure correction relative to the BHP datum, psi.
    pub head: f64,
    pub wi: f64,
    /// Oil, water and gas in the well's direction. With producer crossflow
    /// enabled a receiving connection has signed negative rates and volumes.
    pub rate: [f64; 3],
    /// Integrated amounts over this interval only.
    pub volume: [f64; 3],
}

#[derive(Debug, Clone)]
pub struct WellFlow {
    pub name: String,
    pub phase: String,
    pub injector: bool,
    pub bhp: f64,
    pub rate: [f64; 3],
    pub volume: [f64; 3],
    pub completions: Vec<CompletionFlow>,
}

/// One exact interval. Quantities are FIELD and component order is oil, water, gas.
#[derive(Debug, Clone)]
pub struct Step {
    pub dt: f64,
    pub report: Report,
    pub wells: Vec<WellFlow>,
    pub inventory: [f64; 3],
    /// Final minus previous inventory plus production minus injection.
    pub step_error: [f64; 3],
    /// Cumulative dimensional discrepancy since the start of this session.
    pub balance_error: [f64; 3],
    /// Interval iterations and convergence. inventory_error is cumulative, normalized.
    pub stats: Stats,
}

enum Snapshot {
    Cpu {
        cells: Vec<State>,
        rs: Vec<f64>,
        wells: Vec<Well>,
    },
    #[cfg(feature = "cuda")]
    Cuda(gpu::Checkpoint),
}

enum Engine<'a> {
    Cpu(Box<Model<'a>>),
    #[cfg(feature = "cuda")]
    Cuda(gpu::Engine),
}

/// This opaque token is valid only for the session and accepted state that
/// created it. Later evaluations never overwrite this trial's reservoir state.
#[must_use = "dropping a trial discards it"]
pub struct Trial {
    origin: Arc<()>,
    state: Snapshot,
    step: Step,
}

impl Trial {
    pub fn step(&self) -> &Step {
        &self.step
    }
}

pub struct Session<'a> {
    deck: &'a Deck,
    options: Options,
    engine: Engine<'a>,
    initial: [f64; 3],
    accepted: Trial,
    producer_crossflow: bool,
}

fn validate(d: &Deck, opt: &Options) -> Result<(), String> {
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
    for &g in &opt.blocks {
        if g == 0 || g > d.actnum.len() || d.actnum[g - 1] == 0. {
            return Err(format!("invalid or inactive output block {g}"));
        }
    }
    let mut names = BTreeSet::new();
    for w in &d.wells {
        if !names.insert(&w.name)
            || w.name.is_empty()
            || w.cells.is_empty()
            || !w.depth.is_finite()
            || w.cells
                .iter()
                .any(|&g| g >= d.actnum.len() || d.actnum[g] == 0.)
            || w.cells.windows(2).any(|p| p[0] >= p[1])
            || !(if w.injector {
                matches!(w.phase.as_str(), "WATER" | "GAS")
            } else {
                matches!(w.phase.as_str(), "OIL" | "GAS")
            })
        {
            return Err(format!("invalid or duplicate coupling well {}", w.name));
        }
    }
    Ok(())
}

fn settings(d: &Deck, controls: &[(&str, Control)]) -> Result<Vec<DeckWell>, String> {
    let by_name: BTreeMap<_, _> = controls.iter().copied().collect();
    if by_name.len() != d.wells.len() || controls.len() != d.wells.len() {
        return Err("provide exactly one control for each well".into());
    }
    let mut wells = d.wells.clone();
    for w in &mut wells {
        w.resv = false;
        let ctrl = by_name
            .get(w.name.as_str())
            .ok_or_else(|| format!("missing control for {}", w.name))?;
        match *ctrl {
            Control::Bhp(p) if p > 0. && p.is_finite() => {
                w.bhp = p;
                w.rate = f64::INFINITY;
            }
            Control::Rate { rate, bhp_limit }
                if rate > 0. && rate.is_finite() && bhp_limit > 0. && bhp_limit.is_finite() =>
            {
                w.bhp = bhp_limit;
                w.rate = rate;
            }
            Control::Shut => w.rate = 0.,
            _ => return Err(format!("invalid control for {}", w.name)),
        }
    }
    Ok(wells)
}

impl WellFlow {
    pub(crate) fn new(
        w: &DeckWell,
        bhp: f64,
        rate: [f64; 3],
        dt: f64,
        perf: impl Iterator<Item = (f64, f64, [f64; 3])>,
    ) -> Self {
        Self {
            name: w.name.clone(),
            phase: w.phase.clone(),
            injector: w.injector,
            bhp,
            rate,
            volume: rate.map(|q| q * dt),
            completions: w
                .cells
                .iter()
                .zip(perf)
                .map(|(&g, (head, wi, q))| CompletionFlow {
                    block: g + 1,
                    head,
                    wi,
                    rate: q,
                    volume: q.map(|v| v * dt),
                })
                .collect(),
        }
    }
}

impl Step {
    pub(crate) fn start(report: Report, inventory: [f64; 3], stats: Stats) -> Self {
        Self {
            dt: 0.,
            report,
            wells: vec![],
            inventory,
            step_error: [0.; 3],
            balance_error: [0.; 3],
            stats,
        }
    }

    fn finish(
        &mut self,
        prev: &Self,
        initial: [f64; 3],
        producer_crossflow: bool,
    ) -> Result<(), String> {
        let mut rates = [[0.; 3]; 2];
        for w in &self.wells {
            let mut sum = [0.; 3];
            for perf in &w.completions {
                if !(perf.head.is_finite()
                    && perf.wi.is_finite()
                    && perf.wi > 0.
                    && perf.rate.iter().all(|&q| {
                        q.is_finite() && (q >= 0. || (producer_crossflow && !w.injector))
                    }))
                {
                    return Err(format!("invalid perforation in {}", w.name));
                }
                for (s, q) in sum.iter_mut().zip(perf.rate) {
                    *s += q;
                }
            }
            if !w.bhp.is_finite()
                || w.rate.iter().zip(sum).any(|(&q, s)| {
                    !q.is_finite() || q < 0. || (q - s).abs() > 1e-11 * q.abs().max(1.)
                })
            {
                return Err(format!("invalid well balance in {}", w.name));
            }
            for (r, q) in rates[w.injector as usize].iter_mut().zip(w.rate) {
                *r += q;
            }
        }
        let r = &mut self.report;
        r.production = rates[0];
        r.injection = rates[1];
        r.bhp = self.wells.iter().map(|w| (w.name.clone(), w.bhp)).collect();
        for (i, first) in initial.into_iter().enumerate() {
            let prod = r.production[i] * self.dt;
            let inj = r.injection[i] * self.dt;
            r.produced[i] = prev.report.produced[i] + prod;
            r.injected[i] = prev.report.injected[i] + inj;
            self.step_error[i] = self.inventory[i] - prev.inventory[i] + prod - inj;
            self.balance_error[i] = self.inventory[i] - first + r.produced[i] - r.injected[i];
            self.stats.inventory_error[i] =
                self.balance_error[i] / (first + r.injected[i]).max(r.produced[i]).max(1.);
            if !self.step_error[i].is_finite() || !self.balance_error[i].is_finite() {
                return Err("nonfinite component ledger".into());
            }
        }
        Ok(())
    }
}

fn cpu_snapshot(m: &mut Model<'_>) -> Snapshot {
    Snapshot::Cpu {
        cells: m.state.clone(),
        rs: m.props.iter().map(|p| p.rs.0).collect(),
        wells: std::mem::take(&mut m.wells),
    }
}

impl<'a> Session<'a> {
    /// Build the Cartesian CPU solver from a validated deck. The caller owns
    /// the clock and all controls. Only the initial deck well layout is used.
    pub fn new(deck: &'a Deck, options: &Options) -> Result<Self, String> {
        validate(deck, options)?;
        let mut m = Model::new(deck)?;
        m.volume = m.pv.iter().sum();
        let first = Step::start(m.report(0., options), m.inventory().0, m.stats.clone());
        let state = cpu_snapshot(&mut m);
        Ok(Self::start(
            deck,
            options,
            Engine::Cpu(Box::new(m)),
            state,
            first,
        ))
    }

    /// Use the three-phase CUDA solver, including assembly, well elimination,
    /// nonlinear updates and linear solves. No fallback to CPU.
    #[cfg(feature = "cuda")]
    pub fn new_cuda(deck: &'a Deck, options: &Options, pc: Preconditioner) -> Result<Self, String> {
        validate(deck, options)?;
        let (engine, state, first) = gpu::Engine::new(deck, options, pc)?;
        Ok(Self::start(
            deck,
            options,
            Engine::Cuda(engine),
            Snapshot::Cuda(state),
            first,
        ))
    }

    fn start(
        deck: &'a Deck,
        opt: &Options,
        engine: Engine<'a>,
        state: Snapshot,
        step: Step,
    ) -> Self {
        Self {
            deck,
            options: opt.clone(),
            engine,
            initial: step.inventory,
            producer_crossflow: false,
            accepted: Trial {
                origin: Arc::new(()),
                state,
                step,
            },
        }
    }

    /// Enable a mixed, signed producer column before the first accepted step.
    /// Returning perforations use the combined producing stream at local
    /// reservoir conditions. Surface production is net of those returns.
    /// A producer unable to sustain net outflow at its pressure floor closes.
    /// Injectors and explicitly shut wells never crossflow. Also primes the
    /// first producer column by solving for its mixture at the initial state.
    /// This invalidates any outstanding trials with the previous policy.
    pub fn with_producer_crossflow(mut self) -> Result<Self, String> {
        if self.current().report.day != 0. {
            return Err("set producer crossflow before starting the session".into());
        }
        self.producer_crossflow = true;
        self.accepted.origin = Arc::new(());
        #[cfg(feature = "cuda")]
        if let Engine::Cuda(gpu) = &self.engine {
            gpu.enable_producer_crossflow();
        }
        Ok(self)
    }

    pub fn current(&self) -> &Step {
        self.accepted.step()
    }

    /// One backward Euler interval in days. No hidden subdivision. A failed
    /// solve leaves the previous accepted state and all other trials valid.
    pub fn evaluate(&mut self, dt: f64, controls: &[(&str, Control)]) -> Result<Trial, String> {
        let day = self.current().report.day;
        if !(dt > 0.
            && (day + dt).is_finite()
            && day + dt > day
            && dt
                <= self
                    .options
                    .max_dt
                    .min(self.deck.tuning.unwrap_or_default().max_dt))
        {
            return Err("invalid coupling interval or timestep exceeds maximum".into());
        }
        let settings = settings(self.deck, controls)?;
        let opt = &self.options;
        let (state, mut step) = match (&mut self.engine, &self.accepted.state) {
            (Engine::Cpu(m), Snapshot::Cpu { cells, rs, wells }) => {
                m.state.copy_from_slice(cells);
                // Preserve the accepted dissolved-gas cap, including DRSDT.
                for ((p, &s), &limit) in m.props.iter_mut().zip(cells).zip(rs) {
                    *p = m.fluid.eval(s, limit);
                }
                m.stats = Stats {
                    active: cells.len(),
                    ..Stats::default()
                };
                m.injected = V::default();
                m.produced = V::default();
                m.wells = settings
                    .iter()
                    .map(|w| Well::new(self.deck, w, &m.local))
                    .collect::<Result<_, _>>()?;
                for (i, new) in m.wells.iter_mut().enumerate() {
                    new.crossflow = self.producer_crossflow && !new.injector;
                    if let Some(old) = wells.get(i) {
                        new.inherit_column(old);
                    }
                }
                m.begin_step()?;
                m.step(dt, opt).ok_or_else(|| {
                    format!("CPU coupling step did not converge at day {day} for dt {dt}")
                })?;
                let flows = settings
                    .iter()
                    .zip(&m.wells)
                    .map(|(d, w)| WellFlow::new(d, w.bhp, w.q.0, dt, w.completions()))
                    .collect();
                let mut out =
                    Step::start(m.report(day + dt, opt), m.inventory().0, m.stats.clone());
                out.wells = flows;
                (cpu_snapshot(m), out)
            }
            #[cfg(feature = "cuda")]
            (Engine::Cuda(engine), Snapshot::Cuda(state)) => {
                let (next, out) = engine.evaluate(self.deck, opt, state, &settings, day, dt)?;
                (Snapshot::Cuda(next), out)
            }
            #[cfg(feature = "cuda")]
            _ => unreachable!("session owns a single backend"),
        };
        step.dt = dt;
        step.finish(self.current(), self.initial, self.producer_crossflow)?;
        Ok(Trial {
            origin: self.accepted.origin.clone(),
            state,
            step,
        })
    }

    /// Commit exactly one candidate from the current time level.
    pub fn accept(&mut self, mut trial: Trial) -> Result<&Step, String> {
        if !Arc::ptr_eq(&self.accepted.origin, &trial.origin) {
            return Err("stale trial or trial belongs to another session".into());
        }
        trial.origin = Arc::new(());
        self.accepted = trial;
        Ok(self.current())
    }
}
