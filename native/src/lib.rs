//! In-process coupling. Darcy owns the reservoir, completions and injectors.
//! Rumbal owns the steady producer gathering system and separator.
mod units;
use darcy::{
    coupling::{Control, Session, Trial},
    deck::Deck,
    Options,
};
use rumbal::{
    gathering::{GatheringReport, Network},
    multiphase::Fluid,
    production::{match_pressures, Mode},
    tank::Components,
    SCHEMA_VERSION,
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use units::{amount, rate, DAY, FT, MSCF, PSI, STB};
pub use units::{Block, Completion, Reservoir, Well};

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Backend {
    Cpu,
    Cuda,
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Case {
    pub schema_version: u32,
    pub kind: String,
    pub fluid: Fluid,
    pub network: Network,
    #[serde(default)]
    pub separator_depth_m: f64,
    pub wells: Vec<Producer>,
    #[serde(default)]
    pub blocks: Vec<usize>,
    pub schedule: Vec<Period>,
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Producer {
    pub id: String,
    pub initial_bhp_pa: f64,
    pub min_bhp_pa: Option<f64>,
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Period {
    pub duration_s: f64,
    pub steps: u32,
    pub separator_pressure_pa: f64,
    #[serde(default)]
    pub shut_wells: Vec<String>,
    #[serde(default)]
    pub injectors: Vec<Injector>,
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(tag = "control", rename_all = "snake_case", deny_unknown_fields)]
pub enum Injector {
    Rate {
        id: String,
        rate_sm3_s: f64,
        max_bhp_pa: f64,
    },
    Bhp {
        id: String,
        pressure_pa: f64,
    },
    Shut {
        id: String,
    },
}

fn positive(p: f64) -> bool {
    p.is_finite() && p > 0.
}

impl Injector {
    fn setting(&self, deck: &Deck) -> Result<(&str, Control), String> {
        let id = match self {
            Self::Bhp { id, .. } | Self::Rate { id, .. } | Self::Shut { id } => id.as_str(),
        };
        let well = deck
            .wells
            .iter()
            .find(|w| w.name == id && w.injector)
            .ok_or_else(|| format!("unknown injector '{id}'"))?;
        let control = match *self {
            Self::Rate {
                rate_sm3_s,
                max_bhp_pa,
                ..
            } if positive(rate_sm3_s) && positive(max_bhp_pa) => {
                let unit = if well.phase == "GAS" { MSCF } else { STB };
                Control::Rate {
                    rate: rate_sm3_s * DAY / unit,
                    bhp_limit: max_bhp_pa / PSI,
                }
            }
            Self::Bhp { pressure_pa, .. } if positive(pressure_pa) => {
                Control::Bhp(pressure_pa / PSI)
            }
            Self::Shut { .. } => Control::Shut,
            _ => return Err(format!("invalid control for injector '{id}'")),
        };
        Ok((id, control))
    }
}

#[derive(Debug, Serialize)]
pub struct Forecast {
    pub schema_version: u32,
    pub engine_version: &'static str,
    pub kind: &'static str,
    pub backend: Backend,
    pub initial: Reservoir,
    pub states: Vec<Step>,
}

#[derive(Debug, Serialize)]
pub struct Step {
    pub time_s: f64,
    pub dt_s: f64,
    #[serde(flatten)]
    pub reservoir: Reservoir,
    pub production_sm3_s: Components,
    pub injection_sm3_s: Components,
    pub produced_sm3: Components,
    pub injected_sm3: Components,
    pub exported_sm3: Components,
    pub balance_error_sm3: Components,
    pub step_error_sm3: Components,
    pub transfer_error_sm3: Components,
    pub wells: BTreeMap<String, Well>,
    pub rates_sm3_s: BTreeMap<String, Components>,
    pub bhp_pa: BTreeMap<String, f64>,
    pub restriction_pa: BTreeMap<String, f64>,
    pub pressure_residual_pa: BTreeMap<String, f64>,
    pub modes: BTreeMap<String, Mode>,
    pub gathering: GatheringReport,
    pub trials: usize,
    pub newton_iterations: usize,
    pub linear_iterations: usize,
    pub cnv: f64,
    pub material_balance: f64,
}

pub struct Simulator<'a> {
    model: &'a Case,
    deck: &'a Deck,
    session: Session<'a>,
    guesses: Vec<f64>,
    initial: Reservoir,
    exported: Components,
}

impl Case {
    fn within(&self, p: f64) -> bool {
        (self.fluid.min_pressure_pa..=self.fluid.max_pressure_pa).contains(&p)
    }

    fn check_period(&self, d: &Deck, p: &Period) -> Result<(), String> {
        if p.steps == 0
            || !positive(p.duration_s / f64::from(p.steps))
            || p.duration_s / f64::from(p.steps) > d.tuning.unwrap_or_default().max_dt * DAY
            || !self.within(p.separator_pressure_pa)
        {
            return Err("invalid interval, TUNING timestep limit or separator pressure".into());
        }
        let mut ids = BTreeSet::new();
        for id in &p.shut_wells {
            if !self.network.wells.contains(id) || !ids.insert(id.as_str()) {
                return Err(format!("unknown or duplicate shut producer '{id}'"));
            }
        }
        ids.clear();
        for inj in &p.injectors {
            let (id, _) = inj.setting(d)?;
            if !ids.insert(id) {
                return Err(format!("duplicate injector '{id}'"));
            }
        }
        if ids.len() != d.wells.iter().filter(|w| w.injector).count() {
            return Err("specify every injector each period, including shut injectors".into());
        }
        Ok(())
    }

    pub fn validate(&self, d: &Deck) -> Result<(), String> {
        if self.schema_version != SCHEMA_VERSION || self.kind != "native_production" {
            return Err("expected native_production schema_version 1".into());
        }
        if !d.controls.is_empty() {
            return Err(
                "use fixed deck geometry and supply all control changes in the JSON schedule"
                    .into(),
            );
        }
        self.fluid.validate()?;
        // Protect the component mass convention across the FIELD/SI boundary.
        for (rho, &lb_ft3) in self.fluid.density_kg_m3.values().iter().zip(&d.density) {
            if (rho - lb_ft3 * 0.45359237 / FT.powi(3)).abs() > 1e-6 * rho {
                return Err("standard densities differ between deck and surface".into());
            }
        }
        let rises = self.network.rises_m()?;
        let mut ids = BTreeSet::new();
        for w in &self.wells {
            let deck_well = d
                .wells
                .iter()
                .find(|v| v.name == w.id && !v.injector)
                .ok_or_else(|| format!("missing Darcy producer '{}'", w.id))?;
            if !ids.insert(&w.id)
                || !self.network.wells.contains(&w.id)
                || !self.within(w.initial_bhp_pa)
                || w.min_bhp_pa.is_some_and(|b| !self.within(b))
            {
                return Err(format!("invalid or duplicate producer '{}'", w.id));
            }
            if !self.separator_depth_m.is_finite()
                || (deck_well.depth * FT - self.separator_depth_m - rises[&w.id]).abs() > 1e-6
            {
                return Err(format!(
                    "tubing inlet must coincide with the Darcy BHP datum for '{}'",
                    w.id
                ));
            }
        }
        if ids.is_empty()
            || ids.len() != self.network.wells.len()
            || ids.len() != d.wells.iter().filter(|w| !w.injector).count()
        {
            return Err("supply every Darcy producer exactly once".into());
        }
        let mut blocks = BTreeSet::new();
        for &g in &self.blocks {
            if !blocks.insert(g) || g == 0 || g > d.actnum.len() || d.actnum[g - 1] == 0. {
                return Err(format!("invalid, inactive or duplicate block {g}"));
            }
        }
        let mut steps = 0_u64;
        for (i, p) in self.schedule.iter().enumerate() {
            self.check_period(d, p)
                .map_err(|e| format!("period {}: {e}", i + 1))?;
            steps += u64::from(p.steps);
            if steps > 1_000_000 {
                return Err("schedule exceeds one million steps".into());
            }
        }
        Ok(())
    }

    pub fn start<'a>(&'a self, deck: &'a Deck, backend: Backend) -> Result<Simulator<'a>, String> {
        self.validate(deck)?;
        let options = Options {
            blocks: self.blocks.clone(),
            cnv: 1e-11,
            balance: 1e-11,
            linear_tolerance: 1e-10,
            ..Options::default()
        };
        let session =
            match backend {
                Backend::Cpu => Session::new(deck, &options)?,
                #[cfg(feature = "cuda")]
                Backend::Cuda => {
                    Session::new_cuda(deck, &options, darcy::blackoil::Preconditioner::Auto)?
                }
                #[cfg(not(feature = "cuda"))]
                Backend::Cuda => return Err(
                    "CUDA requested but unavailable in this build. Rebuild with --features cuda"
                        .into(),
                ),
            };
        let initial = Reservoir::read(session.current())?;
        let guesses = self.wells.iter().map(|w| w.initial_bhp_pa).collect();
        Ok(Simulator {
            model: self,
            deck,
            session,
            initial,
            guesses,
            exported: Components::default(),
        })
    }

    pub fn run(&self, d: &Deck, backend: Backend) -> Result<Forecast, String> {
        let mut sim = self.start(d, backend)?;
        let mut states = vec![];
        for (i, p) in self.schedule.iter().enumerate() {
            for n in 1..=p.steps {
                states.push(
                    sim.advance(p)
                        .map_err(|e| format!("period {}, step {n}: {e}", i + 1))?,
                );
            }
        }
        Ok(Forecast {
            kind: "native_production",
            schema_version: SCHEMA_VERSION,
            engine_version: env!("CARGO_PKG_VERSION"),
            backend,
            initial: sim.initial,
            states,
        })
    }
}

impl Simulator<'_> {
    pub fn current(&self) -> &darcy::coupling::Step {
        self.session.current()
    }
    pub fn exported_sm3(&self) -> Components {
        self.exported
    }

    /// Evaluate a single interval. Failed surface solves and rejected Newton
    /// candidates never advance Darcy or the export and injection ledgers.
    pub fn advance(&mut self, p: &Period) -> Result<Step, String> {
        let case = self.model;
        case.check_period(self.deck, p)?;
        let dt_s = p.duration_s / f64::from(p.steps);
        let injections = p
            .injectors
            .iter()
            .map(|i| i.setting(self.deck))
            .collect::<Result<Vec<_>, _>>()?;
        let shut = |id: &String| p.shut_wells.contains(id);
        let bounds = case
            .wells
            .iter()
            .map(|w| {
                (
                    w.id.as_str(),
                    if shut(&w.id) {
                        0.
                    } else {
                        w.min_bhp_pa.unwrap_or(0.)
                    },
                )
            })
            .collect::<Vec<_>>();
        let (matched, bhp, trials) = match_pressures(
            &case.fluid,
            &case.network,
            p.separator_pressure_pa,
            &bounds,
            &self.guesses,
            |b| {
                let mut controls = injections.clone();
                for (w, &pressure) in case.wells.iter().zip(b) {
                    controls.push((
                        w.id.as_str(),
                        if shut(&w.id) {
                            Control::Shut
                        } else {
                            Control::Bhp(pressure / PSI)
                        },
                    ));
                }
                let trial: Trial = self.session.evaluate(dt_s / DAY, &controls)?;
                let rates = trial
                    .step()
                    .wells
                    .iter()
                    .filter(|w| !w.injector)
                    .map(|w| (w.name.clone(), rate(w.rate)))
                    .collect();
                Ok((trial, rates))
            },
        )?;
        let native = matched.reservoir.step();
        let reservoir = Reservoir::read(native)?;
        let r = &native.report;
        let ports = &matched.gathering.separator;
        let dv = (ports.oil_sm3_s + ports.water_sm3_s + ports.gas_sm3_s) * dt_s;
        let exported = self.exported + dv;
        let produced = amount(r.produced);
        let injected = amount(r.injected);
        let transfer = exported - produced;
        let balance = reservoir.inventory_sm3 - self.initial.inventory_sm3 + exported - injected;
        let delta = reservoir.inventory_sm3 - amount(self.current().inventory) + dv
            - rate(r.injection) * dt_s;
        for (i, u) in [STB, STB, MSCF].into_iter().enumerate() {
            let scale = u.max((self.initial.inventory_sm3 + injected).values()[i]);
            let out = u.max(produced.values()[i]);
            if [balance, delta]
                .iter()
                .any(|v| !v.values()[i].is_finite() || v.values()[i].abs() > 1e-8 * scale)
                || transfer.values()[i].abs() > 1e-10 * out
                || (dv - rate(r.production) * dt_s).values()[i].abs()
                    > 1e-10 * u.max(dv.values()[i])
            {
                return Err(format!("reservoir to separator imbalance in component {i}"));
            }
        }
        if matched.gathering.max_abs_pressure_error_pa > 1e-3 {
            return Err("pipe momentum balance exceeded 0.001 Pa".into());
        }
        let map = |v: &[f64]| {
            bounds
                .iter()
                .zip(v)
                .map(|(&(id, _), &x)| (id.to_owned(), x))
                .collect()
        };
        let modes = case
            .wells
            .iter()
            .enumerate()
            .map(|(i, w)| {
                let mode = if shut(&w.id) {
                    Mode::Shut
                } else if matched.rates[&w.id] == Components::default() {
                    Mode::Closed
                } else if matched.restriction[i] > 0. {
                    Mode::BhpLimit
                } else {
                    Mode::Flowing
                };
                (w.id.clone(), mode)
            })
            .collect();
        let wells = native
            .wells
            .iter()
            .map(|w| (w.name.clone(), Well::from(w)))
            .collect();
        let output = Step {
            time_s: r.day * DAY,
            dt_s,
            reservoir,
            production_sm3_s: rate(r.production),
            injection_sm3_s: rate(r.injection),
            produced_sm3: produced,
            injected_sm3: injected,
            exported_sm3: exported,
            transfer_error_sm3: transfer,
            balance_error_sm3: balance,
            step_error_sm3: delta,
            wells,
            bhp_pa: map(&bhp),
            restriction_pa: map(&matched.restriction),
            pressure_residual_pa: map(&matched.residual),
            rates_sm3_s: matched.rates,
            modes,
            gathering: matched.gathering,
            trials,
            newton_iterations: native.stats.newton,
            linear_iterations: native.stats.linear,
            cnv: native.stats.max_cnv,
            material_balance: native.stats.max_balance,
        };
        self.session.accept(matched.reservoir)?;
        self.exported = exported;
        self.guesses = bhp;
        for (i, w) in case.wells.iter().enumerate() {
            if shut(&w.id) {
                self.guesses[i] = w.initial_bhp_pa;
            }
        }
        Ok(output)
    }
}
