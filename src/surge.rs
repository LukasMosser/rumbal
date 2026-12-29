//! Linear elastic pressure waves with a Darcy friction source.
//! Fixed supply pressure, initially steady horizontal line, imposed outlet velocity.
use crate::positive;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Surge {
    pub length_m: f64,
    pub diameter_m: f64,
    pub density_kg_m3: f64,
    /// Effective acoustic speed including wall compliance.
    pub wave_speed_m_s: f64,
    pub supply_pa: f64,
    pub initial_speed_m_s: f64,
    pub darcy_factor: f64,
    /// Linear velocity ramp to zero. Zero gives an instantaneous stop.
    pub closure_s: f64,
    pub cells: usize,
}

#[derive(Clone, Debug)]
pub struct WaveState {
    pub time_s: f64,
    pub pressure_pa: Vec<f64>,
    pub velocity_m_s: Vec<f64>,
}

impl Surge {
    pub fn one_way_s(&self) -> f64 {
        self.length_m / self.wave_speed_m_s
    }
    pub fn rapid_rise_pa(&self) -> f64 {
        self.density_kg_m3 * self.wave_speed_m_s * self.initial_speed_m_s
    }
    pub fn dt_s(&self) -> f64 {
        self.one_way_s() / self.cells as f64
    }

    /// Observe the pre-event state, then each Courant-one step.
    /// The outlet ramp is evaluated at the end of each interval.
    pub fn run(&self, steps: usize, mut observe: impl FnMut(&WaveState)) -> Result<(), String> {
        for (name, x) in [
            ("length", self.length_m),
            ("bore", self.diameter_m),
            ("density", self.density_kg_m3),
            ("acoustic speed", self.wave_speed_m_s),
            ("supply pressure", self.supply_pa),
            ("initial speed", self.initial_speed_m_s),
        ] {
            positive(name, x)?;
        }
        let n = self.cells;
        if !(2..=16384).contains(&n)
            || steps == 0
            || !self.closure_s.is_finite()
            || self.closure_s < 0.
            || !self.darcy_factor.is_finite()
            || self.darcy_factor < 0.
            || self.initial_speed_m_s >= 0.1 * self.wave_speed_m_s
        {
            return Err("invalid discretization, friction, closure or high Mach number".into());
        }
        let u = self.initial_speed_m_s;
        let z = self.density_kg_m3 * self.wave_speed_m_s;
        let loss = self.dt_s() * self.darcy_factor / (2. * self.diameter_m);
        positive("step", self.dt_s())?;
        positive("impedance", z)?;
        let mut state = WaveState {
            time_s: 0.,
            pressure_pa: (0..=n)
                .map(|i| self.supply_pa - i as f64 * z * loss * u * u)
                .collect(),
            velocity_m_s: vec![u; n + 1],
        };
        positive("initial valve pressure", state.pressure_pa[n])?;
        let mut next = state.clone();
        observe(&state);
        for k in 1..=steps {
            next.time_s = k as f64 * self.dt_s();
            // Riemann invariants along dx/dt = ±a with a signed friction impulse.
            let characteristic = |i: usize, sign: f64| {
                let v = state.velocity_m_s[i];
                state.pressure_pa[i] + sign * z * v * (1. - loss * v.abs())
            };
            next.pressure_pa[0] = self.supply_pa;
            next.velocity_m_s[0] = (self.supply_pa - characteristic(1, -1.)) / z;
            for j in 1..n {
                let f = characteristic(j - 1, 1.);
                let b = characteristic(j + 1, -1.);
                next.pressure_pa[j] = (f + b) * 0.5;
                next.velocity_m_s[j] = (f - b) / (2. * z);
            }
            let ramp = if self.closure_s == 0. {
                0.
            } else {
                (1. - next.time_s / self.closure_s).max(0.)
            };
            next.velocity_m_s[n] = u * ramp;
            next.pressure_pa[n] = characteristic(n - 1, 1.) - z * next.velocity_m_s[n];
            if next.pressure_pa.iter().any(|p| !p.is_finite() || *p <= 0.) {
                return Err(format!("nonpositive or invalid absolute pressure at step {k}, column separation is outside this model"));
            }
            if next.velocity_m_s.iter().any(|v| {
                !v.is_finite() || v.abs() * loss >= 1. || v.abs() >= 0.1 * self.wave_speed_m_s
            }) {
                return Err("friction step too large or high Mach number".into());
            }
            std::mem::swap(&mut state, &mut next);
            observe(&state);
        }
        Ok(())
    }
}
