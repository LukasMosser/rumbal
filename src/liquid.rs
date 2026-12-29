//! Constant-density Newtonian liquid. See docs/liquid.md for the constitutive laws.
mod pump;
use crate::{check_version, positive};
pub use pump::{PumpDuty, WaterPump};
use serde::{Deserialize, Serialize};
use std::f64::consts::{LN_10, PI};

pub const GRAVITY: f64 = 9.80665;

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Liquid {
    pub density_kg_m3: f64,
    pub viscosity_pa_s: f64,
}

impl Liquid {
    pub fn validate(self) -> Result<(), String> {
        positive("density_kg_m3", self.density_kg_m3)?;
        positive("viscosity_pa_s", self.viscosity_pa_s)
    }

    pub(crate) fn head(self, rise_m: f64) -> f64 {
        self.density_kg_m3 * GRAVITY * rise_m
    }
}

/// Geometry between two stations. Rise is positive when the outlet is higher.
#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Pipe {
    pub length_m: f64,
    pub diameter_m: f64,
    pub roughness_m: f64,
    pub rise_m: f64,
}

impl Pipe {
    pub fn validate(self) -> Result<(), String> {
        positive("length_m", self.length_m)?;
        positive("diameter_m", self.diameter_m)?;
        if !self.rise_m.is_finite() || self.rise_m.abs() > self.length_m {
            return Err("absolute rise_m must not exceed length_m".into());
        }
        if !(0.0..=0.05).contains(&(self.roughness_m / self.diameter_m)) {
            return Err("roughness_m / diameter_m must be in [0, 0.05]".into());
        }
        Ok(())
    }

    pub(crate) fn resistance(self, fluid: Liquid) -> Result<Resistance, String> {
        self.validate()?;
        fluid.validate()?;
        let d = self.diameter_m;
        let area = PI * d * d / 4.0;
        let r = Resistance {
            laminar: 128.0 * fluid.viscosity_pa_s * self.length_m / (PI * d.powi(4)),
            reynolds: fluid.density_kg_m3 * d / (area * fluid.viscosity_pa_s),
            dynamic: 0.5 * fluid.density_kg_m3 * self.length_m / (d * area * area),
            relative: self.roughness_m / d,
        };
        positive("laminar resistance", r.laminar)?;
        positive("Reynolds scale", r.reynolds)?;
        positive("dynamic pressure scale", r.dynamic)?;
        Ok(r)
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Resistance {
    laminar: f64,
    reynolds: f64,
    dynamic: f64,
    relative: f64,
}

/// Pressure drop and exact local derivative on a fixed branch.
#[derive(Debug)]
struct Loss {
    pa: f64,
    slope: f64,
}

impl Resistance {
    // Colebrook in y = 1/sqrt(f_D). k is the derivative of the log term.
    fn turbulent(self, re: f64, rate: f64) -> Result<Loss, String> {
        let a = self.relative / 3.7;
        let b = 2.51 / re;
        let mut y = 6.0;
        for _ in 0..24 {
            let arg = a + b * y;
            let k = (2.0 / LN_10) * b / arg;
            let residual = y + 2.0 * arg.log10();
            if residual.abs() <= 1e-13 {
                let pa = self.dynamic * (rate / y).powi(2);
                return Ok(Loss {
                    pa,
                    slope: 2.0 * pa / (rate * (1.0 + k)),
                });
            }
            y -= residual / (1.0 + k);
        }
        Err(format!("Colebrook iteration failed at Re = {re}"))
    }

    fn loss(self, rate: f64) -> Result<Loss, String> {
        let q = rate.abs();
        let re = self.reynolds * q;
        let lam = Loss {
            pa: self.laminar * q,
            slope: self.laminar,
        };
        let mut loss = if re <= 2000.0 {
            lam
        } else {
            let turb = self.turbulent(re, q)?;
            if re >= 4000.0 {
                turb
            } else {
                // C1 interpolation of pressure loss, including the blend derivative.
                let t = (re - 2000.0) / 2000.0;
                let w = t * t * (3.0 - 2.0 * t);
                let dw = 6.0 * t * (1.0 - t) * self.reynolds / 2000.0;
                Loss {
                    pa: lam.pa + w * (turb.pa - lam.pa),
                    slope: lam.slope + w * (turb.slope - lam.slope) + dw * (turb.pa - lam.pa),
                }
            }
        };
        positive("loss derivative", loss.slope)?;
        if !loss.pa.is_finite() || !re.is_finite() {
            return Err("pipe loss outside floating-point range".into());
        }
        loss.pa = loss.pa.copysign(rate);
        Ok(loss)
    }

    /// Invert friction plus an optional linear drawdown in series.
    /// Returns signed q and dq/d(delta potential). Laminar flow bounds the rate.
    pub(crate) fn flow(self, delta_pa: f64, linear: f64) -> Result<(f64, f64), String> {
        let target = delta_pa.abs();
        let mut low = 0.0;
        let mut high = target / (self.laminar + linear);
        let mut q = high;
        for _ in 0..100 {
            let loss = self.loss(q)?;
            let error = loss.pa + linear * q - target;
            let slope = linear + loss.slope;
            if error.abs() <= 2e-14 * target.max(1.0) {
                positive("flow derivative", 1.0 / slope)?;
                return Ok((q.copysign(delta_pa), 1.0 / slope));
            }
            if error > 0.0 {
                high = q;
            } else {
                low = q;
            }
            let trial = q - error / slope;
            q = if low < trial && trial < high {
                trial
            } else {
                low + (high - low) / 2.0
            };
        }
        Err(format!("pipe flow inversion failed at {delta_pa} Pa"))
    }
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Lift {
    pub schema_version: u32,
    pub liquid: Liquid,
    pub pipe: Pipe,
    pub outlet_pressure_pa: f64,
    pub rate_m3_s: f64,
}

#[derive(Debug, Serialize)]
pub struct LiftReport {
    pub inlet_pressure_pa: f64,
    pub static_head_pa: f64,
    pub friction_pa: f64,
    pub reynolds: f64,
    pub darcy_friction_factor: Option<f64>,
    pub slope_pa_s_m3: f64,
}

impl Lift {
    pub fn validate(&self) -> Result<(), String> {
        check_version(self.schema_version)?;
        positive("outlet_pressure_pa", self.outlet_pressure_pa)?;
        if !self.rate_m3_s.is_finite() {
            return Err("rate_m3_s must be finite".into());
        }
        self.pipe.resistance(self.liquid)?;
        Ok(())
    }

    pub fn run(&self) -> Result<LiftReport, String> {
        self.validate()?;
        let pipe = self.pipe.resistance(self.liquid)?;
        let q = self.rate_m3_s;
        let loss = pipe.loss(q)?;
        let static_head_pa = self.liquid.head(self.pipe.rise_m);
        let inlet_pressure_pa = self.outlet_pressure_pa + static_head_pa + loss.pa;
        positive("calculated inlet_pressure_pa", inlet_pressure_pa)?;
        let darcy_friction_factor = if q == 0.0 {
            None
        } else {
            let f = loss.pa.abs() / (pipe.dynamic * q * q);
            positive("friction factor", f)?;
            Some(f)
        };
        Ok(LiftReport {
            inlet_pressure_pa,
            static_head_pa,
            friction_pa: loss.pa,
            reynolds: pipe.reynolds * q.abs(),
            darcy_friction_factor,
            slope_pa_s_m3: loss.slope,
        })
    }
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Well {
    pub schema_version: u32,
    pub liquid: Liquid,
    pub pipe: Pipe,
    pub reservoir_pressure_pa: f64,
    pub outlet_pressure_pa: f64,
    pub productivity_m3_s_pa: f64,
}

#[derive(Debug, Serialize)]
pub struct WellReport {
    pub flowing: bool,
    pub rate_m3_s: f64,
    /// Pressure on the reservoir side of the non-return valve.
    pub bottomhole_pressure_pa: f64,
    pub required_lift_pressure_pa: f64,
    pub drawdown_pa: f64,
}

impl Well {
    pub fn validate(&self) -> Result<(), String> {
        check_version(self.schema_version)?;
        positive("reservoir_pressure_pa", self.reservoir_pressure_pa)?;
        positive("outlet_pressure_pa", self.outlet_pressure_pa)?;
        positive("productivity_m3_s_pa", self.productivity_m3_s_pa)?;
        self.pipe.resistance(self.liquid)?;
        Ok(())
    }

    pub fn run(&self) -> Result<WellReport, String> {
        self.validate()?;
        let pipe = self.pipe.resistance(self.liquid)?;
        let base = self.outlet_pressure_pa + self.liquid.head(self.pipe.rise_m);
        let available = self.reservoir_pressure_pa - base;
        let q = if available <= 0.0 {
            0.0
        } else {
            pipe.flow(available, self.productivity_m3_s_pa.recip())?.0
        };
        let drawdown_pa = q / self.productivity_m3_s_pa;
        let bottomhole_pressure_pa = self.reservoir_pressure_pa - drawdown_pa;
        let required_lift_pressure_pa = base + pipe.loss(q)?.pa;
        positive("calculated bottomhole_pressure_pa", bottomhole_pressure_pa)?;
        positive("required_lift_pressure_pa", required_lift_pressure_pa)?;
        Ok(WellReport {
            flowing: q > 0.0,
            rate_m3_s: q,
            bottomhole_pressure_pa,
            required_lift_pressure_pa,
            drawdown_pa,
        })
    }
}
