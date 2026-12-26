//! Recover rates at single, datum-aligned completions from printed block
//! samples. No tank integration or second reservoir pressure loss is applied.
use crate::{
    check_version,
    multiphase::Fluid,
    positive,
    tank::{Components, Phase, RelPerm},
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

// Two saturations rounded to ten decimals can leave a 1e-10 deficit
// or excess in their sum at a gas/water endpoint.
const SATURATION_ROUNDOFF: f64 = 1.1e-10;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CompletionRates {
    pub schema_version: u32,
    pub fluid: Fluid,
    pub relperm: RelPerm,
    pub completions: Vec<Completion>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Completion {
    pub id: String,
    pub pressure_pa: f64,
    pub sw: f64,
    pub sg: f64,
    pub rs: f64,
    pub rv: f64,
    pub connection_m3: f64,
    pub bhp_pa: f64,
}

#[derive(Debug, Serialize)]
pub struct CompletionReport {
    pub rates_sm3_s: BTreeMap<String, Components>,
}

impl CompletionRates {
    pub fn validate(&self) -> Result<(), String> {
        self.run().map(drop)
    }

    pub fn run(&self) -> Result<CompletionReport, String> {
        check_version(self.schema_version)?;
        self.fluid.validate()?;
        self.relperm.validate()?;
        if self.completions.is_empty() {
            return Err("no completion samples".into());
        }
        let mut rates = BTreeMap::new();
        for c in &self.completions {
            if c.id.trim().is_empty() || rates.contains_key(&c.id) {
                return Err("empty or duplicate completion ID".into());
            }
            positive("connection_m3", c.connection_m3)?;
            positive("bhp_pa", c.bhp_pa)?;
            let p = c.pressure_pa;
            if !(self.fluid.min_pressure_pa..=self.fluid.max_pressure_pa).contains(&p)
                || !(0.0..=1.0).contains(&c.sw)
                || !(0.0..=1.0).contains(&c.sg)
                || c.sw + c.sg > 1.0 + SATURATION_ROUNDOFF
            {
                return Err(format!(
                    "invalid block pressure or saturations at '{}'",
                    c.id
                ));
            }
            // Darcy prints ten decimal places in FIELD units. Bound the
            // permissible mismatch in SI, then recover saturation from p.
            let (rs_sat, rv_sat) = self.fluid.pvt.saturated(p);
            let water = c.sw == 1.0 && c.sg == 0.0;
            let gas = c.sg > 0.0;
            let oil = if gas {
                c.sw + c.sg < 1.0 - SATURATION_ROUNDOFF
            } else {
                !water
            };
            let phase = Phase::from_presence(oil, gas);
            let ratio = |v: f64, sat: f64, tol: f64, saturated: bool| {
                if !v.is_finite()
                    || v < 0.0
                    || v > sat + tol
                    || (saturated && (v - sat).abs() > tol)
                {
                    return Err(format!("invalid solution ratio at '{}'", c.id));
                }
                Ok(if saturated { sat } else { v.min(sat) })
            };
            let rs = ratio(c.rs, rs_sat, 1.0e-8, gas)?;
            let rv = ratio(c.rv, rv_sat, 3.0e-13, oil && gas)?;
            if (!gas && rv != 0.0) || (water && rs != 0.0) {
                return Err(format!("inconsistent phases at '{}'", c.id));
            }
            let props = self.fluid.pvt.properties(p, rs, rv)?;
            let kr = self.relperm.values(phase, c.sw, c.sg);
            let mob = std::array::from_fn(|i| kr[i] * props.inv_b_mu[i]);
            let rate = Components::totals(mob, rs, rv) * c.connection_m3 * (p - c.bhp_pa).max(0.0);
            rate.check("completion rate")?;
            rates.insert(c.id.clone(), rate);
        }
        Ok(CompletionReport { rates_sm3_s: rates })
    }
}
