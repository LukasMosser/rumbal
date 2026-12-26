//! Single isothermal black-oil tank, with equilibrium dissolution and vaporization.
//! Standard component volumes are conserved. See docs/tank.md for the reduction
//! of the fully implicit well and tank equations to a pressure root.
pub mod connected;
pub mod pvt;
mod solve;
pub use solve::Partition;
mod well;

use crate::{check_version, positive};
use pvt::{Pvt, Rock};
use serde::{Deserialize, Serialize};
use std::ops::{Add, Mul, Sub};
pub use well::{ActiveControl, Control, Producer, RelPerm, RelPermPoint};

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct BlackOil {
    pub schema_version: u32,
    pub min_pressure_pa: f64,
    pub max_pressure_pa: f64,
    pub rock: Rock,
    pub pvt: Pvt,
    pub initial: Initial,
    pub relperm: Option<RelPerm>,
    pub schedule: Vec<Period>,
}

#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Initial {
    pub pressure_pa: f64,
    pub sw: f64,
    pub sg: f64,
    pub rs: f64,
    pub rv: f64,
}

/// Oil, water and total gas, each expressed on its own standard volume basis.
#[derive(Debug, Default, Clone, Copy, PartialEq, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Components {
    pub oil: f64,
    pub water: f64,
    pub gas: f64,
}

impl Components {
    pub fn values(self) -> [f64; 3] {
        [self.oil, self.water, self.gas]
    }

    // Convert the principal components carried by each phase to total components.
    pub(crate) fn totals([oil, water, gas]: [f64; 3], rs: f64, rv: f64) -> Self {
        Self {
            oil: oil + rv * gas,
            water,
            gas: gas + rs * oil,
        }
    }

    pub(crate) fn check(self, name: &str) -> Result<(), String> {
        for (c, x) in NAMES.iter().zip(self.values()) {
            if !x.is_finite() || x < 0.0 {
                return Err(format!("{name}: {c} must be finite and nonnegative"));
            }
        }
        Ok(())
    }
}

impl Add for Components {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self {
            oil: self.oil + rhs.oil,
            water: self.water + rhs.water,
            gas: self.gas + rhs.gas,
        }
    }
}
impl Sub for Components {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self {
            oil: self.oil - rhs.oil,
            water: self.water - rhs.water,
            gas: self.gas - rhs.gas,
        }
    }
}
impl Mul<f64> for Components {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        Self {
            oil: self.oil * rhs,
            water: self.water * rhs,
            gas: self.gas * rhs,
        }
    }
}

const NAMES: [&str; 3] = ["oil", "water", "gas"];

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Period {
    pub duration_s: f64,
    pub steps: u32,
    #[serde(default)]
    pub injection_sm3_s: Components,
    /// Prescribed withdrawals are an alternative to an implicit producer.
    #[serde(default)]
    pub withdrawal_sm3_s: Components,
    pub producer: Option<Producer>,
}

impl Period {
    fn timestep(&self, case: &BlackOil) -> Result<f64, String> {
        if self.steps == 0 {
            return Err("steps must be positive".into());
        }
        let dt = self.duration_s / f64::from(self.steps);
        positive("timestep", dt)?;
        self.injection_sm3_s.check("injection_sm3_s")?;
        self.withdrawal_sm3_s.check("withdrawal_sm3_s")?;
        if let Some(well) = &self.producer {
            if self.withdrawal_sm3_s != Components::default() {
                return Err("use either a producer or prescribed withdrawals".into());
            }
            if case.relperm.is_none() {
                return Err("producer requires relperm".into());
            }
            well.validate()?;
        }
        Ok(dt)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Phase {
    Water,
    Oil,
    Gas,
    Both,
}

impl Phase {
    pub(crate) fn from_presence(oil: bool, gas: bool) -> Self {
        match (oil, gas) {
            (false, false) => Self::Water,
            (true, false) => Self::Oil,
            (false, true) => Self::Gas,
            (true, true) => Self::Both,
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct State {
    pub time_s: f64,
    pub pressure_pa: f64,
    pub pore_volume_m3: f64,
    pub so: f64,
    pub sw: f64,
    pub sg: f64,
    pub rs: f64,
    pub rv: f64,
    pub phase: Phase,
    pub inventory_sm3: Components,
    pub production_sm3_s: Components,
    pub injection_sm3_s: Components,
    pub produced_sm3: Components,
    pub injected_sm3: Components,
    pub step_error_sm3: Components,
    pub balance_error_sm3: Components,
    pub bhp_pa: Option<f64>,
    pub active_control: ActiveControl,
    pub volume_residual_m3: f64,
    pub pressure_iterations: u32,
}

#[derive(Debug, Serialize)]
pub struct TankReport {
    pub states: Vec<State>,
}

impl Initial {
    fn state(self, pvt: &Pvt, rock: &Rock, min: f64, max: f64) -> Result<State, String> {
        let Initial {
            pressure_pa: p,
            sw,
            sg,
            mut rs,
            rv,
        } = self;
        if !(min..=max).contains(&p) {
            return Err("initial pressure outside the solve interval".into());
        }
        if !(0.0..=1.0).contains(&sw) || !(0.0..=1.0).contains(&sg) || sw + sg > 1.0 {
            return Err("initial sw and sg must be nonnegative and sum to at most one".into());
        }
        let so = 1.0 - (sw + sg);
        let phase = Phase::from_presence(so > 0.0, sg > 0.0);
        let (rs_sat, rv_sat) = pvt.saturated(p);
        let close = |a: f64, b: f64| (a - b).abs() <= pvt::RATIO_TOL * b.abs();
        if matches!(phase, Phase::Gas) && rs == 0.0 {
            rs = rs_sat;
        }
        if (sg > 0.0 && !close(rs, rs_sat))
            || (phase == Phase::Both && !close(rv, rv_sat))
            || (sg == 0.0 && rv != 0.0)
            || (phase == Phase::Water && rs != 0.0)
        {
            return Err("initial rs and rv are inconsistent with the phases present".into());
        }
        let props = pvt.properties(p, rs, rv)?;
        let pv = rock.volume(p);
        let inventory = inventory([so, sw, sg], pv, props.inv_b, rs, rv);
        inventory.check("initial inventory")?;
        Ok(State {
            time_s: 0.0,
            pressure_pa: p,
            pore_volume_m3: pv,
            so,
            sw,
            sg,
            rs,
            rv,
            phase,
            inventory_sm3: inventory,
            production_sm3_s: Components::default(),
            injection_sm3_s: Components::default(),
            produced_sm3: Components::default(),
            injected_sm3: Components::default(),
            step_error_sm3: Components::default(),
            balance_error_sm3: Components::default(),
            bhp_pa: None,
            active_control: ActiveControl::Initial,
            volume_residual_m3: 0.0,
            pressure_iterations: 0,
        })
    }
}

impl BlackOil {
    pub fn validate(&self) -> Result<(), String> {
        self.start().map(drop)
    }

    /// Start a reusable, transactional simulation. The schedule can also be empty
    /// when a caller intends to supply its own steps.
    pub fn start(&self) -> Result<Simulator<'_>, String> {
        check_version(self.schema_version)?;
        self.rock
            .validate(self.min_pressure_pa, self.max_pressure_pa)?;
        self.pvt
            .validate(self.min_pressure_pa, self.max_pressure_pa)?;
        if let Some(kr) = &self.relperm {
            kr.validate()?;
        }
        let state = self.initial.state(
            &self.pvt,
            &self.rock,
            self.min_pressure_pa,
            self.max_pressure_pa,
        )?;
        let mut count = 0u64;
        for (k, period) in self.schedule.iter().enumerate() {
            period
                .timestep(self)
                .map_err(|e| format!("period {}: {e}", k + 1))?;
            count += u64::from(period.steps);
            if count > 1_000_000 {
                return Err("schedule exceeds 1,000,000 steps".into());
            }
        }
        Ok(Simulator {
            case: self,
            initial: state.inventory_sm3,
            state,
        })
    }

    pub fn run(&self) -> Result<TankReport, String> {
        let mut sim = self.start()?;
        let mut states = vec![sim.state.clone()];
        for (k, period) in self.schedule.iter().enumerate() {
            for step in 1..=period.steps {
                let next = sim
                    .advance(period)
                    .map_err(|e| format!("period {}, step {step}: {e}", k + 1))?;
                states.push(next.clone());
            }
        }
        Ok(TankReport { states })
    }
}

fn inventory(s: [f64; 3], pv: f64, inv_b: [f64; 3], rs: f64, rv: f64) -> Components {
    Components::totals(std::array::from_fn(|i| pv * s[i] * inv_b[i]), rs, rv)
}

/// Only accepted steps change the state. Clone to explore competing controls.
#[derive(Clone)]
pub struct Simulator<'a> {
    case: &'a BlackOil,
    initial: Components,
    state: State,
}

impl Simulator<'_> {
    pub fn state(&self) -> &State {
        &self.state
    }

    /// Advance one step of duration period.duration_s / period.steps.
    pub fn advance(&mut self, period: &Period) -> Result<&State, String> {
        let dt = period.timestep(self.case)?;
        let old = &self.state;
        let time_s = old.time_s + dt;
        if !time_s.is_finite() || time_s <= old.time_s {
            return Err("cannot advance time".into());
        }
        let injection = period.injection_sm3_s * dt;
        let injected = old.injected_sm3 + injection;
        injected.check("cumulative injection")?;
        // Use the accepted transfer ledger. Never recycle a nonlinear solve error
        // into the next step's material balance.
        let available = self.initial + injected - old.produced_sm3 - period.withdrawal_sm3_s * dt;
        available.check("remaining inventory before well production")?;
        let solution = self.case.solve(available, period, dt, old.pressure_pa)?;
        let production = solution.rate * dt;
        let produced = old.produced_sm3 + production;
        produced.check("cumulative production")?;
        let end = inventory(
            solution.s,
            solution.pv,
            solution.inv_b,
            solution.rs,
            solution.rv,
        );
        end.check("reconstructed inventory")?;
        let step_error = end - old.inventory_sm3 + production - injection;
        let balance_error = end - self.initial + produced - injected;
        let scale = (self.initial + injected).values();
        for (i, c) in NAMES.iter().enumerate() {
            let e = balance_error.values()[i]
                .abs()
                .max(step_error.values()[i].abs());
            if !e.is_finite() || e > 1e-10 * scale[i].max(1.0) {
                return Err(format!("{c} component closure failed ({e} standard m3)"));
            }
        }
        let [so, sw, sg] = solution.s;
        self.state = State {
            time_s,
            pressure_pa: solution.p,
            pore_volume_m3: solution.pv,
            so,
            sw,
            sg,
            rs: solution.rs,
            rv: solution.rv,
            phase: solution.phase,
            inventory_sm3: end,
            production_sm3_s: solution.rate,
            injection_sm3_s: period.injection_sm3_s,
            produced_sm3: produced,
            injected_sm3: injected,
            step_error_sm3: step_error,
            balance_error_sm3: balance_error,
            bhp_pa: solution.bhp,
            active_control: solution.control,
            volume_residual_m3: solution.residual,
            pressure_iterations: solution.iterations,
        };
        Ok(&self.state)
    }
}
