//! Partitioned implicit coupling. Each reservoir evaluation starts from the
//! same accepted state. Only the final pressure-matched step may be committed.
use crate::{
    check_version,
    gathering::{GatheringReport, Network},
    multiphase::Fluid,
    positive,
    tank::{
        connected::{self, ConnectedBlackOil, TankControl},
        Components, Control, Producer,
    },
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub const PRESSURE_TOLERANCE_PA: f64 = 1e-4;

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Production {
    pub schema_version: u32,
    pub reservoir: ConnectedBlackOil,
    pub network: Network,
    #[serde(default)]
    pub separator_depth_m: f64,
    pub wells: Vec<Well>,
    pub schedule: Vec<Period>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Well {
    pub id: String,
    pub tank: String,
    pub connection_m3: f64,
    /// First pressure guess, also used on reopening a shut well.
    pub initial_bhp_pa: f64,
    /// An optional adjustable restriction maintains this producing BHP floor.
    pub min_bhp_pa: Option<f64>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Period {
    pub duration_s: f64,
    pub steps: u32,
    pub separator_pressure_pa: f64,
    #[serde(default)]
    pub shut_wells: Vec<String>,
    /// Optional prescribed component injections, one record per tank.
    #[serde(default)]
    pub controls: Vec<TankControl>,
}

#[derive(Debug, Clone, Copy, Serialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Mode {
    Flowing,
    BhpLimit,
    Closed,
    Shut,
}

#[derive(Debug, Clone, Serialize)]
pub struct Step {
    pub time_s: f64,
    pub dt_s: f64,
    pub reservoir: connected::State,
    pub bhp_pa: BTreeMap<String, f64>,
    pub rates_sm3_s: BTreeMap<String, Components>,
    pub modes: BTreeMap<String, Mode>,
    pub restriction_pa: BTreeMap<String, f64>,
    pub pressure_residual_pa: BTreeMap<String, f64>,
    pub gathering: GatheringReport,
    /// Time integral of the three separator outlets, on a component basis.
    pub exported_sm3: Components,
    /// Separator exports minus the integrated completion withdrawals.
    pub transfer_error_sm3: Components,
    pub step_error_sm3: Components,
    pub balance_error_sm3: Components,
    pub trials: usize,
}

#[derive(Debug, Serialize)]
pub struct ProductionReport {
    pub initial: connected::State,
    pub states: Vec<Step>,
}

#[derive(Clone)]
pub struct Simulator<'a> {
    model: &'a Production,
    fluid: Fluid,
    cells: Vec<usize>,
    reservoir: connected::Simulator<'a>,
    initial: Components,
    exported: Components,
    guesses: Vec<f64>,
}

impl Production {
    pub fn validate(&self) -> Result<(), String> {
        self.start().map(drop)
    }

    pub fn start(&self) -> Result<Simulator<'_>, String> {
        check_version(self.schema_version)?;
        let r = &self.reservoir;
        if !r.schedule.is_empty() {
            return Err("use the production schedule and leave reservoir.schedule empty".into());
        }
        let reservoir = r.start()?;
        let fluid = Fluid {
            pvt: r.pvt.clone(),
            density_kg_m3: r.density_kg_m3,
            min_pressure_pa: r.min_pressure_pa,
            max_pressure_pa: r.max_pressure_pa,
        };
        let rises = self.network.rises_m()?;
        if !self.separator_depth_m.is_finite() {
            return Err("invalid separator depth".into());
        }
        let mut cells = vec![];
        let mut ids = BTreeSet::new();
        let mut guesses = vec![];
        for w in &self.wells {
            if !ids.insert(&w.id) || !self.network.wells.contains(&w.id) {
                return Err(format!("duplicate or unknown well '{}'", w.id));
            }
            let i =
                r.tanks.iter().position(|t| t.id == w.tank).ok_or_else(|| {
                    format!("well '{}' references unknown tank '{}'", w.id, w.tank)
                })?;
            if r.tanks[i].aquifer || cells.contains(&i) {
                return Err(format!("well '{}' requires its own reservoir tank", w.id));
            }
            if (r.tanks[i].depth_m - self.separator_depth_m - rises[&w.id]).abs() > 1e-6 {
                return Err(format!(
                    "well '{}' path rise does not match completion and separator depths",
                    w.id
                ));
            }
            positive("connection_m3", w.connection_m3)?;
            let range = r.min_pressure_pa..=r.max_pressure_pa;
            if !range.contains(&w.initial_bhp_pa)
                || w.min_bhp_pa.is_some_and(|v| !range.contains(&v))
            {
                return Err(format!("well '{}' BHP outside PVT interval", w.id));
            }
            guesses.push(w.initial_bhp_pa);
            cells.push(i);
        }
        if ids.len() != self.network.wells.len() || ids.is_empty() {
            return Err("provide one completion per gathering well".into());
        }
        let sim = Simulator {
            model: self,
            fluid,
            cells,
            initial: reservoir.state().inventory_sm3,
            reservoir,
            exported: Components::default(),
            guesses,
        };
        let mut n = 0u64;
        for (k, p) in self.schedule.iter().enumerate() {
            sim.period(p)
                .map_err(|e| format!("period {}: {e}", k + 1))?;
            n += u64::from(p.steps);
            if n > 1_000_000 {
                return Err("schedule exceeds 1,000,000 steps".into());
            }
        }
        Ok(sim)
    }

    pub fn run(&self) -> Result<ProductionReport, String> {
        let mut sim = self.start()?;
        let initial = sim.state().clone();
        let mut states = vec![];
        for (i, p) in self.schedule.iter().enumerate() {
            for k in 1..=p.steps {
                states.push(
                    sim.advance(p)
                        .map_err(|e| format!("period {}, step {k}: {e}", i + 1))?,
                );
            }
        }
        Ok(ProductionReport { initial, states })
    }
}

struct Interval {
    dt: f64,
    controls: Vec<TankControl>,
    shut: Vec<bool>,
    outlet: f64,
}

impl<'a> Simulator<'a> {
    pub fn state(&self) -> &connected::State {
        self.reservoir.state()
    }

    pub fn exported_sm3(&self) -> Components {
        self.exported
    }

    fn period(&self, p: &Period) -> Result<Interval, String> {
        if p.steps == 0 {
            return Err("steps must be positive".into());
        }
        let dt = p.duration_s / f64::from(p.steps);
        positive("timestep", dt)?;
        if !(self.fluid.min_pressure_pa..=self.fluid.max_pressure_pa)
            .contains(&p.separator_pressure_pa)
        {
            return Err("separator pressure outside PVT interval".into());
        }
        let mut shut = vec![false; self.cells.len()];
        for id in &p.shut_wells {
            let i = self
                .model
                .wells
                .iter()
                .position(|w| &w.id == id)
                .ok_or_else(|| format!("unknown shut well '{id}'"))?;
            if shut[i] {
                return Err(format!("duplicate shut well '{id}'"));
            }
            shut[i] = true;
        }
        let mut controls: Vec<_> = self
            .model
            .reservoir
            .tanks
            .iter()
            .map(|t| TankControl {
                tank: t.id.clone(),
                producer: None,
                injection_sm3_s: Components::default(),
                withdrawal_sm3_s: Components::default(),
            })
            .collect();
        let mut assigned = BTreeSet::new();
        for c in &p.controls {
            let i = controls
                .iter()
                .position(|v| v.tank == c.tank)
                .ok_or_else(|| format!("unknown injection tank '{}'", c.tank))?;
            c.injection_sm3_s.check("injection_sm3_s")?;
            if !assigned.insert(i)
                || c.producer.is_some()
                || c.withdrawal_sm3_s != Components::default()
            {
                return Err("provide only one injection record per tank, production belongs to the coupled wells".into());
            }
            let q = c.injection_sm3_s;
            if self.model.reservoir.tanks[i].aquifer && (q.oil != 0.0 || q.gas != 0.0) {
                return Err("only water may be injected into an aquifer".into());
            }
            controls[i].injection_sm3_s = q;
        }
        Ok(Interval {
            dt,
            controls,
            shut,
            outlet: p.separator_pressure_pa,
        })
    }

    fn trial(
        &self,
        interval: &Interval,
        bhp: &[f64],
    ) -> Result<(connected::Simulator<'a>, BTreeMap<String, Components>), String> {
        let mut controls = interval.controls.clone();
        for (i, w) in self.model.wells.iter().enumerate() {
            if !interval.shut[i] {
                controls[self.cells[i]].producer = Some(Producer {
                    connection_m3: w.connection_m3,
                    control: Control::Bhp {
                        pressure_pa: bhp[i],
                    },
                });
            }
        }
        let mut reservoir = self.reservoir.clone();
        let end = reservoir.advance(&connected::Period {
            duration_s: interval.dt,
            steps: 1,
            controls,
        })?;
        let rates = self
            .model
            .wells
            .iter()
            .enumerate()
            .map(|(i, w)| {
                (
                    w.id.clone(),
                    end.tanks[self.cells[i]].state.production_sm3_s,
                )
            })
            .collect();
        Ok((reservoir, rates))
    }

    /// Take one interval. All guesses, aquifer memory, and exports are committed
    /// together only after the network and independent component checks pass.
    pub fn advance(&mut self, p: &Period) -> Result<Step, String> {
        let interval = self.period(p)?;
        let bounds: Vec<_> = self
            .model
            .wells
            .iter()
            .enumerate()
            .map(|(i, w)| {
                (
                    w.id.as_str(),
                    if interval.shut[i] {
                        0.0
                    } else {
                        w.min_bhp_pa.unwrap_or(0.0)
                    },
                )
            })
            .collect();
        let (trial, pressure, trials) = super::match_pressures(
            &self.fluid,
            &self.model.network,
            interval.outlet,
            &bounds,
            &self.guesses,
            |b| self.trial(&interval, b),
        )?;
        let old = self.reservoir.state();
        let end = trial.reservoir.state();
        let s = &trial.gathering.separator;
        let product = (s.oil_sm3_s + s.water_sm3_s + s.gas_sm3_s) * interval.dt;
        let exported = self.exported + product;
        exported.check("cumulative separator exports")?;
        let transfer = exported - end.produced_sm3;
        let step =
            end.inventory_sm3 - old.inventory_sm3 + product - (end.injected_sm3 - old.injected_sm3);
        let balance = end.inventory_sm3 - self.initial + exported - end.injected_sm3;
        let available = self.initial + end.injected_sm3;
        for k in 0..3 {
            let scale = available.values()[k].max(1.0);
            let mismatch = (product - (end.produced_sm3 - old.produced_sm3)).values()[k];
            if [
                mismatch,
                transfer.values()[k],
                step.values()[k],
                balance.values()[k],
            ]
            .iter()
            .any(|v| !v.is_finite() || v.abs() > 1e-10 * scale)
            {
                return Err(format!(
                    "integrated {} balance failed",
                    ["oil", "water", "gas"][k]
                ));
            }
        }
        let map = |values: &[f64]| {
            self.model
                .wells
                .iter()
                .zip(values)
                .map(|(w, &p)| (w.id.clone(), p))
                .collect()
        };
        let modes = self
            .model
            .wells
            .iter()
            .enumerate()
            .map(|(i, w)| {
                let mode = if interval.shut[i] {
                    Mode::Shut
                } else if trial.rates[&w.id] == Components::default() {
                    Mode::Closed
                } else if trial.restriction[i] > 0.0 {
                    Mode::BhpLimit
                } else {
                    Mode::Flowing
                };
                (w.id.clone(), mode)
            })
            .collect();
        let row = Step {
            time_s: end.time_s,
            dt_s: interval.dt,
            reservoir: end.clone(),
            bhp_pa: map(&pressure),
            rates_sm3_s: trial.rates,
            modes,
            restriction_pa: map(&trial.restriction),
            pressure_residual_pa: map(&trial.residual),
            gathering: trial.gathering,
            exported_sm3: exported,
            transfer_error_sm3: transfer,
            step_error_sm3: step,
            balance_error_sm3: balance,
            trials,
        };
        self.guesses = pressure;
        for (i, w) in self.model.wells.iter().enumerate() {
            if interval.shut[i] {
                self.guesses[i] = w.initial_bhp_pa;
            }
        }
        self.reservoir = trial.reservoir;
        self.exported = exported;
        Ok(row)
    }
}
