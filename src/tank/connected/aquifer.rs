//! Finite well-mixed water storage at the receiving tank's pressure datum.
use crate::positive;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Default, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Integration {
    #[default]
    BackwardEuler,
    /// Exact for a boundary held at the trial end pressure throughout the step.
    Exponential,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Aquifer {
    pub id: String,
    pub tank: String,
    pub initial_pressure_pa: f64,
    pub initial_water_sm3: f64,
    pub storage_sm3_pa: f64,
    pub productivity_sm3_s_pa: f64,
    #[serde(default)]
    pub allow_backflow: bool,
    #[serde(default)]
    pub integration: Integration,
}

#[derive(Clone, Debug, Serialize)]
pub struct AquiferState {
    pub id: String,
    pub tank: String,
    pub pressure_pa: f64,
    pub water_sm3: f64,
    /// Positive into the receiving tank.
    pub step_influx_sm3: f64,
    pub influx_sm3: f64,
    pub step_error_sm3: f64,
    pub balance_error_sm3: f64,
}

impl Aquifer {
    pub(super) fn initial(&self) -> Result<AquiferState, String> {
        positive("aquifer initial_pressure_pa", self.initial_pressure_pa)?;
        positive("aquifer initial_water_sm3", self.initial_water_sm3)?;
        positive("aquifer storage_sm3_pa", self.storage_sm3_pa)?;
        if !self.productivity_sm3_s_pa.is_finite() || self.productivity_sm3_s_pa < 0.0 {
            return Err("aquifer productivity must be finite and nonnegative".into());
        }
        Ok(AquiferState {
            id: self.id.clone(),
            tank: self.tank.clone(),
            pressure_pa: self.initial_pressure_pa,
            water_sm3: self.initial_water_sm3,
            step_influx_sm3: 0.0,
            influx_sm3: 0.0,
            step_error_sm3: 0.0,
            balance_error_sm3: 0.0,
        })
    }

    pub(super) fn transfer(&self, old: &AquiferState, boundary: f64, dt: f64) -> f64 {
        let dp = old.pressure_pa - boundary;
        if !self.allow_backflow && dp <= 0.0 {
            return 0.0;
        }
        let x = dt * self.productivity_sm3_s_pa / self.storage_sm3_pa;
        let factor = match self.integration {
            Integration::BackwardEuler if x > 1.0 => 1.0 / (1.0 + x.recip()),
            Integration::BackwardEuler => x / (1.0 + x),
            Integration::Exponential => -(-x).exp_m1(),
        };
        (self.storage_sm3_pa * factor) * dp
    }

    pub(super) fn finish(&self, old: &AquiferState, step: f64) -> Result<AquiferState, String> {
        let influx = old.influx_sm3 + step;
        let p = self.initial_pressure_pa - influx / self.storage_sm3_pa;
        positive("aquifer pressure", p)?;
        let water = self.initial_water_sm3 + self.storage_sm3_pa * (p - self.initial_pressure_pa);
        positive("remaining aquifer water", water)?;
        let err = water - self.initial_water_sm3 + influx;
        let step_error = water - old.water_sm3 + step;
        let scale = self.initial_water_sm3.max(water).max(1.0);
        if !err.is_finite()
            || !step_error.is_finite()
            || err.abs().max(step_error.abs()) > 1e-10 * scale
        {
            return Err(format!("aquifer '{}' storage balance failed", self.id));
        }
        Ok(AquiferState {
            pressure_pa: p,
            water_sm3: water,
            step_influx_sm3: step,
            influx_sm3: influx,
            step_error_sm3: step_error,
            balance_error_sm3: err,
            ..old.clone()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constant_boundary_has_two_distinct_time_integrals() {
        let mut a = Aquifer {
            id: "A".into(),
            tank: "T".into(),
            initial_pressure_pa: 21e6,
            initial_water_sm3: 10000.0,
            storage_sm3_pa: 1e-3,
            productivity_sm3_s_pa: 1e-8,
            allow_backflow: false,
            integration: Integration::BackwardEuler,
        };
        let start = a.initial().unwrap();
        assert_eq!(a.transfer(&start, 20e6, 1e5), 500.0);
        assert_eq!(a.transfer(&start, 22e6, 1e5), 0.0);
        let exact = -1000.0 * (-1f64).exp_m1();
        let mut previous = None;
        for n in [32, 64, 128] {
            let mut state = start.clone();
            for _ in 0..n {
                let dw = a.transfer(&state, 20e6, 1e5 / f64::from(n));
                state = a.finish(&state, dw).unwrap();
            }
            let error = exact - state.influx_sm3;
            if let Some(coarse) = previous {
                assert!((1.95..2.05).contains(&(coarse / error)));
            }
            previous = Some(error);
        }
        a.integration = Integration::Exponential;
        a.allow_backflow = true;
        assert!((a.transfer(&start, 22e6, 1e5) + exact).abs() < 1e-12);
        assert!((a.transfer(&start, 20e6, 1e-12) - 1e-14).abs() < 1e-28);
    }
}
