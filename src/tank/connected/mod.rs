//! Fully implicit graph of communicating black-oil tanks, numerical water
//! cells and finite aquifers. All pressures are absolute and units are SI.
mod aquifer;
mod flow;
mod newton;
pub(crate) use newton::direction;

use super::{Components, Initial, Producer, Pvt, RelPerm, Rock, State as LocalState};
use crate::{check_version, positive};
pub use aquifer::{Aquifer, AquiferState, Integration};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ConnectedBlackOil {
    pub schema_version: u32,
    pub min_pressure_pa: f64,
    pub max_pressure_pa: f64,
    pub pvt: Pvt,
    pub relperm: RelPerm,
    pub density_kg_m3: Components,
    pub tanks: Vec<Tank>,
    pub connections: Vec<Connection>,
    #[serde(default)]
    pub aquifers: Vec<Aquifer>,
    pub schedule: Vec<Period>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Tank {
    pub id: String,
    pub depth_m: f64,
    pub rock: Rock,
    pub initial: Initial,
    /// A water cell has finite pore volume and communicates only through water.
    #[serde(default)]
    pub aquifer: bool,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Connection {
    pub from: String,
    pub to: String,
    pub transmissibility_m3: f64,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Period {
    pub duration_s: f64,
    pub steps: u32,
    #[serde(default)]
    pub controls: Vec<TankControl>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct TankControl {
    pub tank: String,
    pub producer: Option<Producer>,
    #[serde(default)]
    pub injection_sm3_s: Components,
    #[serde(default)]
    pub withdrawal_sm3_s: Components,
}

#[derive(Clone, Debug, Serialize)]
pub struct TankState {
    pub id: String,
    pub aquifer: bool,
    /// Signed cumulative inflow from neighbors and finite aquifers, excluding wells.
    pub net_inflow_sm3: Components,
    #[serde(flatten)]
    pub state: LocalState,
}

#[derive(Clone, Debug, Serialize)]
pub struct ConnectionState {
    pub from: String,
    pub to: String,
    pub rate_sm3_s: Components,
    pub transfer_sm3: Components,
}

#[derive(Clone, Debug, Default, Serialize)]
pub struct State {
    pub time_s: f64,
    pub newton_iterations: u32,
    pub tanks: Vec<TankState>,
    pub connections: Vec<ConnectionState>,
    pub aquifers: Vec<AquiferState>,
    /// Includes all numerical cells and analytical aquifer water.
    pub inventory_sm3: Components,
    pub injected_sm3: Components,
    pub produced_sm3: Components,
    pub step_error_sm3: Components,
    pub balance_error_sm3: Components,
}

#[derive(Debug, Serialize)]
pub struct ConnectedReport {
    pub states: Vec<State>,
}

/// Branch by cloning. Failed solves leave the accepted state untouched.
#[derive(Clone)]
pub struct Simulator<'a> {
    model: &'a ConnectedBlackOil,
    ids: BTreeMap<&'a str, usize>,
    edges: Vec<(usize, usize)>,
    boundaries: Vec<usize>,
    initial: Vec<Components>,
    first_total: Components,
    state: State,
}

#[derive(Default, Clone, Copy)]
struct Setting {
    injection: Components,
    withdrawal: Components,
    well: Option<Producer>,
}

impl ConnectedBlackOil {
    pub fn validate(&self) -> Result<(), String> {
        self.start().map(drop)
    }

    pub fn start(&self) -> Result<Simulator<'_>, String> {
        check_version(self.schema_version)?;
        let (min, max) = (self.min_pressure_pa, self.max_pressure_pa);
        self.pvt.validate(min, max)?;
        self.relperm.validate()?;
        for density in self.density_kg_m3.values() {
            positive("standard density_kg_m3", density)?;
        }
        if self.tanks.is_empty() || self.tanks.len() > 128 {
            return Err("the dense connected solver accepts 1 to 128 tanks".into());
        }
        let mut ids = BTreeMap::new();
        let mut state = State::default();
        let mut initial = vec![];
        for (i, t) in self.tanks.iter().enumerate() {
            if t.id.trim().is_empty() || ids.insert(t.id.as_str(), i).is_some() {
                return Err(format!("empty or duplicate tank id '{}'", t.id));
            }
            if !t.depth_m.is_finite() {
                return Err(format!("invalid depth at '{}'", t.id));
            }
            if t.aquifer && (t.initial.sw != 1.0 || t.initial.sg != 0.0) {
                return Err(format!("aquifer cell '{}' must contain only water", t.id));
            }
            t.rock.validate(min, max)?;
            let local = t
                .initial
                .state(&self.pvt, &t.rock, min, max)
                .map_err(|e| format!("tank '{}': {e}", t.id))?;
            state.inventory_sm3 = state.inventory_sm3 + local.inventory_sm3;
            initial.push(local.inventory_sm3);
            state.tanks.push(TankState {
                id: t.id.clone(),
                aquifer: t.aquifer,
                net_inflow_sm3: Components::default(),
                state: local,
            });
        }
        let index = |id: &str| {
            ids.get(id)
                .copied()
                .ok_or_else(|| format!("unknown tank '{id}'"))
        };
        let mut edges = vec![];
        let mut pairs = BTreeSet::new();
        for e in &self.connections {
            let (i, j) = (index(&e.from)?, index(&e.to)?);
            if i == j || !pairs.insert((i.min(j), i.max(j))) {
                return Err(format!(
                    "self or duplicate connection {} to {}",
                    e.from, e.to
                ));
            }
            if !e.transmissibility_m3.is_finite() || e.transmissibility_m3 < 0.0 {
                return Err("transmissibility_m3 must be finite and nonnegative".into());
            }
            edges.push((i, j));
            state.connections.push(ConnectionState {
                from: e.from.clone(),
                to: e.to.clone(),
                rate_sm3_s: Components::default(),
                transfer_sm3: Components::default(),
            });
        }
        let mut boundaries = vec![];
        let mut names = BTreeSet::new();
        for a in &self.aquifers {
            if a.id.trim().is_empty() || ids.contains_key(a.id.as_str()) || !names.insert(&a.id) {
                return Err(format!("empty or duplicate aquifer id '{}'", a.id));
            }
            boundaries.push(index(&a.tank)?);
            state.aquifers.push(a.initial()?);
            state.inventory_sm3.water += a.initial_water_sm3;
        }
        state.inventory_sm3.check("total initial inventory")?;
        let sim = Simulator {
            model: self,
            ids,
            edges,
            boundaries,
            initial,
            first_total: state.inventory_sm3,
            state,
        };
        let mut count = 0u64;
        for (i, period) in self.schedule.iter().enumerate() {
            sim.settings(period)
                .map_err(|e| format!("period {}: {e}", i + 1))?;
            count += u64::from(period.steps);
            if count > 1_000_000 {
                return Err("schedule exceeds 1,000,000 steps".into());
            }
        }
        Ok(sim)
    }

    pub fn run(&self) -> Result<ConnectedReport, String> {
        let mut sim = self.start()?;
        let mut states = vec![sim.state.clone()];
        for (i, period) in self.schedule.iter().enumerate() {
            for step in 1..=period.steps {
                let state = sim
                    .advance(period)
                    .map_err(|e| format!("period {}, step {step}: {e}", i + 1))?;
                states.push(state.clone());
            }
        }
        Ok(ConnectedReport { states })
    }
}

impl Simulator<'_> {
    pub fn state(&self) -> &State {
        &self.state
    }

    fn settings(&self, period: &Period) -> Result<(f64, Vec<Setting>), String> {
        if period.steps == 0 {
            return Err("steps must be positive".into());
        }
        let dt = period.duration_s / f64::from(period.steps);
        positive("timestep", dt)?;
        let mut settings = vec![Setting::default(); self.ids.len()];
        let mut supplied = BTreeSet::new();
        for c in &period.controls {
            let &i = self
                .ids
                .get(c.tank.as_str())
                .ok_or_else(|| format!("unknown tank '{}'", c.tank))?;
            if !supplied.insert(i) {
                return Err(format!("duplicate control for '{}'", c.tank));
            }
            c.injection_sm3_s.check("injection_sm3_s")?;
            c.withdrawal_sm3_s.check("withdrawal_sm3_s")?;
            if let Some(well) = c.producer {
                well.validate()?;
                if c.withdrawal_sm3_s != Components::default() {
                    return Err("use either a producer or prescribed withdrawals".into());
                }
            }
            if self.model.tanks[i].aquifer
                && (c.producer.is_some()
                    || [c.injection_sm3_s, c.withdrawal_sm3_s]
                        .iter()
                        .any(|q| q.oil != 0.0 || q.gas != 0.0))
            {
                return Err("aquifer cell controls require prescribed water only".into());
            }
            settings[i] = Setting {
                injection: c.injection_sm3_s,
                withdrawal: c.withdrawal_sm3_s,
                well: c.producer,
            };
        }
        Ok((dt, settings))
    }

    /// Advance one interval of duration period.duration_s / period.steps.
    pub fn advance(&mut self, period: &Period) -> Result<&State, String> {
        let (dt, settings) = self.settings(period)?;
        let time = self.state.time_s + dt;
        if !time.is_finite() || time <= self.state.time_s {
            return Err("cannot advance time".into());
        }
        let (trial, iterations) = self.solve(dt, &settings)?;
        self.state = self.accept(trial, iterations, &settings, dt, time)?;
        Ok(&self.state)
    }
}
