//! Lumped equipment at the inlet (machine) and outlet (choke) of a pipe.
use crate::{
    gathering::{local_rates, mass},
    liquid::GRAVITY,
    multiphase::Fluid,
    positive,
    tank::Components,
};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum Machine {
    Esp {
        shutoff_head_m: f64,
        runout_m3_s: f64,
        speed_ratio: f64,
        efficiency: f64,
    },
    Compressor(Compression),
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Compression {
    pub pressure_ratio: f64,
    pub heat_capacity_ratio: f64,
    pub efficiency: f64,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Choke {
    pub area_m2: f64,
    pub discharge_coefficient: f64,
    pub opening_fraction: f64,
    /// Required for dry gas. Omit for a nonflashing liquid.
    pub heat_capacity_ratio: Option<f64>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct GasLift {
    pub node: String,
    pub gas_sm3_s: f64,
    pub supply_pressure_pa: f64,
    pub compressor: Option<Compression>,
    #[serde(default)]
    pub min_valve_drop_pa: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct MachineReport {
    pub suction_pressure_pa: f64,
    pub discharge_pressure_pa: f64,
    pub inlet_volume_m3_s: f64,
    pub pressure_gain_pa: f64,
    pub shaft_power_w: f64,
    pub pump_head_m: Option<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct GasLiftReport {
    pub gas_sm3_s: f64,
    pub injection_pressure_pa: f64,
    pub valve_drop_pa: f64,
    pub compressor: Option<MachineReport>,
}

fn fraction(name: &str, x: f64) -> Result<(), String> {
    positive(name, x)?;
    if x > 1.0 {
        return Err(format!("{name} exceeds one"));
    }
    Ok(())
}

fn check_gamma(gamma: f64) -> Result<(), String> {
    if !gamma.is_finite() || gamma <= 1.0 {
        return Err("heat_capacity_ratio must exceed one".into());
    }
    Ok(())
}

fn pressure(fluid: &Fluid, p: f64) -> Result<(), String> {
    if !(fluid.min_pressure_pa..=fluid.max_pressure_pa).contains(&p) {
        return Err(format!("equipment pressure {p} Pa outside fluid range"));
    }
    Ok(())
}

// Only a bracketed zero can be accepted. A phase or range limit is not a root.
fn root(
    mut lo: f64,
    mut hi: f64,
    residual: impl Fn(f64) -> Result<f64, String>,
    name: &str,
) -> Result<f64, String> {
    let (left, right) = (residual(lo)?, residual(hi)?);
    if !(left <= 0.0 && right >= 0.0) {
        return Err(format!("{name} has no pressure solution in fluid range"));
    }
    if left == 0.0 {
        return Ok(lo);
    }
    if right == 0.0 {
        return Ok(hi);
    }
    for _ in 0..80 {
        let p = lo + (hi - lo) * 0.5;
        let r = residual(p)?;
        if !r.is_finite() {
            return Err(format!("nonfinite {name} residual"));
        }
        if r == 0.0 || hi - lo <= 4.0 * f64::EPSILON * hi {
            return Ok(p);
        }
        if r < 0.0 {
            lo = p;
        } else {
            hi = p;
        }
    }
    Err(format!("{name} pressure solve stalled"))
}

impl Compression {
    fn validate(&self) -> Result<(), String> {
        if !self.pressure_ratio.is_finite() || self.pressure_ratio < 1.0 {
            return Err("pressure_ratio must be at least one".into());
        }
        check_gamma(self.heat_capacity_ratio)?;
        fraction("efficiency", self.efficiency)
    }

    fn drive(&self, fluid: &Fluid, q: Components, suction: f64) -> Result<MachineReport, String> {
        if q.oil != 0.0 || q.water != 0.0 || q.gas <= 0.0 {
            return Err("compressor requires positive dry gas flow".into());
        }
        let discharge = suction * self.pressure_ratio;
        pressure(fluid, suction)?;
        pressure(fluid, discharge)?;
        let volume = local_rates(&fluid.pvt.partition(suction, q)?)?[2];
        // Integrate v dp on p v^gamma = constant, referenced to suction PVT.
        let exponent = (self.heat_capacity_ratio - 1.0) / self.heat_capacity_ratio;
        let factor = (exponent * self.pressure_ratio.ln()).exp_m1() / exponent;
        let power = suction * volume * factor / self.efficiency;
        if !power.is_finite() || power < 0.0 {
            return Err("invalid compressor power".into());
        }
        Ok(MachineReport {
            suction_pressure_pa: suction,
            discharge_pressure_pa: discharge,
            inlet_volume_m3_s: volume,
            pressure_gain_pa: discharge - suction,
            shaft_power_w: power,
            pump_head_m: None,
        })
    }
}

impl Machine {
    pub(super) fn validate(&self) -> Result<(), String> {
        match self {
            Self::Esp {
                shutoff_head_m,
                runout_m3_s,
                speed_ratio,
                efficiency,
            } => {
                positive("shutoff_head_m", *shutoff_head_m)?;
                positive("runout_m3_s", *runout_m3_s)?;
                positive("speed_ratio", *speed_ratio)?;
                fraction("efficiency", *efficiency)
            }
            Self::Compressor(c) => c.validate(),
        }
    }

    pub(super) fn drive(
        &self,
        fluid: &Fluid,
        q: Components,
        discharge: f64,
    ) -> Result<MachineReport, String> {
        let Self::Esp {
            shutoff_head_m,
            runout_m3_s,
            speed_ratio,
            efficiency,
        } = self
        else {
            let Self::Compressor(c) = self else {
                unreachable!()
            };
            return c.drive(fluid, q, discharge / c.pressure_ratio);
        };

        let m = mass(fluid.density_kg_m3, q)?;
        positive("ESP mass flow", m)?;
        let liquid = |p| -> Result<Option<f64>, String> {
            let [o, w, g] = local_rates(&fluid.pvt.partition(p, q)?)?;
            Ok((g == 0.0).then_some(o + w))
        };
        let error = || "ESP requires a liquid stream without free gas".to_owned();
        liquid(discharge)?.ok_or_else(error)?;
        let mut low = fluid.min_pressure_pa;
        if liquid(low)?.is_none() {
            // Restrict the pressure bracket to the liquid side of bubble point.
            let mut hi = discharge;
            for _ in 0..64 {
                let mid = low + (hi - low) * 0.5;
                if liquid(mid)?.is_some() {
                    hi = mid;
                } else {
                    low = mid;
                }
            }
            low = hi;
        }
        let head =
            |volume: f64| shutoff_head_m * (speed_ratio.powi(2) - (volume / runout_m3_s).powi(2));
        if head(liquid(discharge)?.ok_or_else(error)?) < 0.0 {
            return Err("ESP flow exceeds runout".into());
        }
        let residual = |p| {
            let v = liquid(p)?.ok_or_else(error)?;
            Ok((p - discharge) + m / v * GRAVITY * head(v))
        };
        let suction = root(low, discharge, residual, "liquid ESP")?;
        let volume = liquid(suction)?.ok_or_else(error)?;
        let gain = discharge - suction;
        let power = volume * gain / efficiency;
        if head(volume) < 0.0 || !power.is_finite() || residual(suction)?.abs() > 1e-5 {
            return Err("invalid ESP operating point".into());
        }
        Ok(MachineReport {
            suction_pressure_pa: suction,
            discharge_pressure_pa: discharge,
            inlet_volume_m3_s: volume,
            pressure_gain_pa: gain,
            shaft_power_w: power,
            pump_head_m: Some(head(volume)),
        })
    }
}

impl Choke {
    pub(super) fn validate(&self) -> Result<(), String> {
        positive("area_m2", self.area_m2)?;
        fraction("discharge_coefficient", self.discharge_coefficient)?;
        fraction("opening_fraction", self.opening_fraction)?;
        if let Some(k) = self.heat_capacity_ratio {
            check_gamma(k)?;
        }
        positive("effective choke area", self.effective_area())
    }

    fn effective_area(&self) -> f64 {
        self.area_m2 * self.opening_fraction * self.discharge_coefficient
    }

    pub(super) fn upstream(
        &self,
        fluid: &Fluid,
        q: Components,
        downstream: f64,
    ) -> Result<(f64, bool), String> {
        let m = mass(fluid.density_kg_m3, q)?;
        if m == 0.0 {
            return Ok((downstream, false));
        }
        let area = self.effective_area();
        if let Some(k) = self.heat_capacity_ratio {
            if q.water != 0.0 || q.oil != 0.0 {
                return Err("gas choke requires dry gas".into());
            }
            // Isentropic discharge to the receiver or the sonic throat,
            // whichever has the larger pressure.
            let critical = (2.0 / (k + 1.0)).powf(k / (k - 1.0));
            let residual = |p| {
                let rho = m / local_rates(&fluid.pvt.partition(p, q)?)?[2];
                let r = (downstream / p).max(critical);
                let diff = r.powf(2.0 / k) * -(((k - 1.0) / k) * r.ln()).exp_m1();
                Ok(area * (2.0 * k / (k - 1.0) * p * rho * diff).sqrt() - m)
            };
            let p = root(downstream, fluid.max_pressure_pa, residual, "gas choke")?;
            if residual(p)?.abs() > 1e-8 * m {
                return Err("gas choke mass balance unresolved at pressure precision".into());
            }
            Ok((p, downstream / p <= critical))
        } else {
            let [o, w, g] = local_rates(&fluid.pvt.partition(downstream, q)?)?;
            if g != 0.0 {
                return Err("liquid choke requires nonflashing liquid".into());
            }
            let p = downstream + 0.5 * (m / area) * ((o + w) / area);
            pressure(fluid, p)?;
            Ok((p, false))
        }
    }
}

impl GasLift {
    pub(super) fn validate(&self) -> Result<(), String> {
        positive("gas_sm3_s", self.gas_sm3_s)?;
        positive("supply_pressure_pa", self.supply_pressure_pa)?;
        if !self.min_valve_drop_pa.is_finite() || self.min_valve_drop_pa < 0.0 {
            return Err("min_valve_drop_pa must be nonnegative".into());
        }
        if let Some(c) = &self.compressor {
            c.validate()?;
        }
        Ok(())
    }

    pub(super) fn feed(&self) -> Components {
        Components {
            gas: self.gas_sm3_s,
            ..Components::default()
        }
    }

    pub(super) fn inject(&self, fluid: &Fluid, p: f64) -> Result<GasLiftReport, String> {
        pressure(fluid, self.supply_pressure_pa)?;
        let compressor = self
            .compressor
            .as_ref()
            .map(|c| c.drive(fluid, self.feed(), self.supply_pressure_pa))
            .transpose()?;
        let injection = compressor
            .as_ref()
            .map_or(self.supply_pressure_pa, |c| c.discharge_pressure_pa);
        let drop = injection - p;
        if drop < self.min_valve_drop_pa {
            return Err(format!("insufficient gas lift pressure at '{}'", self.node));
        }
        Ok(GasLiftReport {
            gas_sm3_s: self.gas_sm3_s,
            injection_pressure_pa: injection,
            valve_drop_pa: drop,
            compressor,
        })
    }
}
