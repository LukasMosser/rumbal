//! Variable-speed pumping of a separated water stream into a pressure boundary.
use super::{Lift, Liquid, Pipe, GRAVITY};
use crate::{positive, SCHEMA_VERSION};
use serde::{Deserialize, Serialize};
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct WaterPump {
    pub shutoff_head_m: f64,
    pub runout_m3_s: f64,
    pub efficiency: f64,
    pub max_discharge_pa: f64,
    pub max_bhp_pa: f64,
}
#[derive(Debug, Clone, Copy, Serialize)]
pub struct PumpDuty {
    pub discharge_pa: f64,
    pub speed_ratio: f64,
    pub shaft_power_w: f64,
    pub regulator_drop_pa: f64,
}
impl WaterPump {
    pub fn validate(&self) -> Result<(), String> {
        positive("pump head", self.shutoff_head_m)?;
        positive("pump runout", self.runout_m3_s)?;
        positive("pump efficiency", self.efficiency)?;
        if self.efficiency > 1.0 {
            return Err("pump efficiency exceeds one".into());
        }
        positive("discharge limit", self.max_discharge_pa)?;
        positive("injection BHP limit", self.max_bhp_pa)
    }
    /// Find speed for a separated water rate. The line runs from pump
    /// discharge down to the injection datum (negative rise for a descent).
    pub fn duty(
        &self,
        water: Liquid,
        line: Pipe,
        rate_m3_s: f64,
        suction_pa: f64,
        bhp_pa: f64,
    ) -> Result<PumpDuty, String> {
        self.validate()?;
        positive("suction pressure", suction_pa)?;
        positive("injection BHP", bhp_pa)?;
        if rate_m3_s < 0.0 || !rate_m3_s.is_finite() {
            return Err("invalid injection rate".into());
        }
        if bhp_pa > self.max_bhp_pa {
            return Err("injection BHP limit exceeded".into());
        }
        let flow = Lift {
            schema_version: SCHEMA_VERSION,
            liquid: water,
            pipe: line,
            rate_m3_s,
            outlet_pressure_pa: bhp_pa,
        }
        .run()?;
        let gain = if rate_m3_s == 0.0 {
            0.0
        } else {
            (flow.inlet_pressure_pa - suction_pa).max(0.0)
        };
        let discharge_pa = suction_pa + gain;
        if discharge_pa > self.max_discharge_pa {
            return Err("pump discharge limit exceeded".into());
        }
        let speed_ratio = if gain == 0.0 {
            0.0
        } else {
            (gain / (water.density_kg_m3 * GRAVITY * self.shutoff_head_m)
                + (rate_m3_s / self.runout_m3_s).powi(2))
            .sqrt()
        };
        let shaft_power_w = gain * rate_m3_s / self.efficiency;
        if !(0.0..=1.0).contains(&speed_ratio) || !shaft_power_w.is_finite() {
            return Err("water duty exceeds pump curve".into());
        }
        Ok(PumpDuty {
            discharge_pa,
            speed_ratio,
            shaft_power_w,
            regulator_drop_pa: if rate_m3_s == 0.0 {
                0.0
            } else {
                (discharge_pa - flow.inlet_pressure_pa).max(0.0)
            },
        })
    }
}
