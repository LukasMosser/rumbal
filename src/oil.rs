//! Audit prescribed black-oil surveys with no vaporized oil. See docs/oil-balance.md.
use crate::positive;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OilBalance {
    pub schema_version: u32,
    pub initial: Initial,
    pub surveys: Vec<Survey>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Initial {
    pub oil_sm3: f64,
    pub water_sm3: f64,
    pub free_gas_sm3: f64,
    pub pvt: Pvt,
}

/// All factors are local m³ per standard m³. Rs is standard gas per standard oil.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Pvt {
    pub pressure_pa: f64,
    pub bo: f64,
    pub bw: f64,
    pub bg: f64,
    pub rs: f64,
}

/// Signed cumulative withdrawals from the initial state. Injection is negative.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Survey {
    pub elapsed_s: f64,
    pub pore_volume_m3: f64,
    pub pvt: Pvt,
    pub net_oil_produced_sm3: f64,
    pub net_water_produced_sm3: f64,
    pub net_gas_produced_sm3: f64,
    pub aquifer_influx_sm3: f64,
}

#[derive(Debug, Serialize)]
pub struct OilBalanceReport {
    pub initial_pore_volume_m3: f64,
    pub gas_cap_ratio: f64,
    pub max_abs_relative_volume_error: f64,
    pub rows: Vec<OilBalanceRow>,
}

#[derive(Debug, Serialize)]
pub struct OilBalanceRow {
    pub elapsed_s: f64,
    pub pressure_pa: f64,
    pub oil_sm3: f64,
    pub water_sm3: f64,
    pub gas_sm3: f64,
    pub free_gas_sm3: f64,
    pub oil_volume_m3: f64,
    pub water_volume_m3: f64,
    pub gas_volume_m3: f64,
    pub pore_volume_m3: f64,
    pub inventory_error_m3: f64,
    pub withdrawal_m3: f64,
    pub oil_expansion_m3: f64,
    pub gas_cap_expansion_m3: f64,
    pub rock_and_water_expansion_m3: f64,
    pub aquifer_volume_m3: f64,
    pub support_m3: f64,
    pub balance_error_m3: f64,
}

fn nonnegative(name: &str, value: f64) -> Result<(), String> {
    if !value.is_finite() || value < 0.0 {
        return Err(format!("{name} must be finite and nonnegative"));
    }
    Ok(())
}

impl Pvt {
    fn validate(&self) -> Result<(), String> {
        positive("pressure_pa", self.pressure_pa)?;
        positive("bo", self.bo)?;
        positive("bw", self.bw)?;
        positive("bg", self.bg)?;
        nonnegative("rs", self.rs)
    }
}

impl OilBalance {
    pub fn validate(&self) -> Result<(), String> {
        self.run().map(drop)
    }

    pub fn run(&self) -> Result<OilBalanceReport, String> {
        crate::check_version(self.schema_version)?;
        let i = &self.initial;
        i.pvt.validate()?;
        positive("initial oil_sm3", i.oil_sm3)?;
        nonnegative("initial water_sm3", i.water_sm3)?;
        nonnegative("initial free_gas_sm3", i.free_gas_sm3)?;
        let voi = i.oil_sm3 * i.pvt.bo;
        let vgi = i.free_gas_sm3 * i.pvt.bg;
        let vpi = voi + vgi + i.water_sm3 * i.pvt.bw;
        positive("initial oil volume", voi)?;
        positive("initial pore volume", vpi)?;
        let gas_cap_ratio = vgi / voi;
        nonnegative("gas cap ratio", gas_cap_ratio)?;
        if self.surveys.is_empty() {
            return Err("provide at least one survey".into());
        }
        let mut rows = Vec::with_capacity(self.surveys.len());
        let mut max_error = 0.0_f64;
        let (mut elapsed, mut influx) = (0.0, 0.0);
        for (index, survey) in self.surveys.iter().enumerate() {
            if survey.elapsed_s <= elapsed || survey.aquifer_influx_sm3 < influx {
                return Err(format!("survey {index} needs increasing elapsed_s and nondecreasing aquifer_influx_sm3"));
            }
            let row = survey
                .audit(i, vpi)
                .map_err(|e| format!("survey {index}: {e}"))?;
            let error = row.inventory_error_m3.abs() / row.pore_volume_m3;
            nonnegative("relative volume error", error)?;
            max_error = max_error.max(error);
            rows.push(row);
            elapsed = survey.elapsed_s;
            influx = survey.aquifer_influx_sm3;
        }
        Ok(OilBalanceReport {
            initial_pore_volume_m3: vpi,
            gas_cap_ratio,
            max_abs_relative_volume_error: max_error,
            rows,
        })
    }
}

impl Survey {
    fn audit(&self, i: &Initial, vpi: f64) -> Result<OilBalanceRow, String> {
        positive("elapsed_s", self.elapsed_s)?;
        let vp = self.pore_volume_m3;
        positive("pore_volume_m3", vp)?;
        let (p, pi) = (&self.pvt, &i.pvt);
        p.validate()?;
        let (np, wp, gp, we) = (
            self.net_oil_produced_sm3,
            self.net_water_produced_sm3,
            self.net_gas_produced_sm3,
            self.aquifer_influx_sm3,
        );
        nonnegative("aquifer_influx_sm3", we)?;

        // Route A. Count components, transfer solution gas, then fill pore space.
        let oil = i.oil_sm3 - np;
        let water = i.water_sm3 - wp + we;
        let gas = i.oil_sm3 * pi.rs + i.free_gas_sm3 - gp;
        let free = gas - oil * p.rs;
        nonnegative("remaining oil", oil)?;
        nonnegative("remaining water", water)?;
        nonnegative("remaining gas", gas)?;
        nonnegative("free gas after dissolution", free)?;
        let (vo, vw, vg) = (oil * p.bo, water * p.bw, free * p.bg);
        let inventory_error = vo + vw + vg - vp;

        // Route B. Evaluate withdrawals and expansion terms from the survey
        // alone, reducing N*m*Eg to initial free gas times the change in Bg.
        let withdrawal = np * p.bo + (gp - np * p.rs) * p.bg + wp * p.bw;
        let oil_expansion = i.oil_sm3 * (p.bo - pi.bo + (pi.rs - p.rs) * p.bg);
        let cap_expansion = i.free_gas_sm3 * (p.bg - pi.bg);
        let rock_water = (vpi - vp) + i.water_sm3 * (p.bw - pi.bw);
        let aquifer = we * p.bw;
        let support = oil_expansion + cap_expansion + rock_water + aquifer;
        let balance_error = support - withdrawal;
        if !balance_error.is_finite() || !inventory_error.is_finite() {
            return Err("non-finite reservoir volume".into());
        }
        Ok(OilBalanceRow {
            elapsed_s: self.elapsed_s,
            pressure_pa: p.pressure_pa,
            oil_sm3: oil,
            water_sm3: water,
            gas_sm3: gas,
            free_gas_sm3: free,
            oil_volume_m3: vo,
            water_volume_m3: vw,
            gas_volume_m3: vg,
            pore_volume_m3: vp,
            inventory_error_m3: inventory_error,
            withdrawal_m3: withdrawal,
            oil_expansion_m3: oil_expansion,
            gas_cap_expansion_m3: cap_expansion,
            rock_and_water_expansion_m3: rock_water,
            aquifer_volume_m3: aquifer,
            support_m3: support,
            balance_error_m3: balance_error,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn case() -> OilBalance {
        let crate::Case::OilBalance(case) =
            serde_json::from_str(include_str!("../examples/oil_balance.json")).unwrap()
        else {
            panic!("unexpected example kind")
        };
        case
    }

    fn equal(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() < 1e-10,
            "expected {expected}, got {actual}"
        );
    }

    #[test]
    fn hand_balance_with_gas_cap_water_injection_and_aquifer() {
        let result = case().run().unwrap();
        equal(result.initial_pore_volume_m3, 2000.);
        equal(result.gas_cap_ratio, 0.25);
        let row = &result.rows[0];
        equal(row.oil_sm3, 800.);
        equal(row.water_sm3, 600.);
        equal(row.gas_sm3, 100500.);
        equal(row.free_gas_sm3, 36500.);
        equal(row.oil_volume_m3, 936.);
        equal(row.water_volume_m3, 606.);
        equal(row.gas_volume_m3, 438.);
        equal(row.oil_expansion_m3, 210.);
        equal(row.gas_cap_expansion_m3, 60.);
        equal(row.rock_and_water_expansion_m3, 25.);
        equal(row.aquifer_volume_m3, 90.9);
        equal(row.support_m3, 385.9);
        equal(row.withdrawal_m3, 385.9);
        equal(row.inventory_error_m3, 0.);
        equal(row.balance_error_m3, 0.);
        assert!(result.max_abs_relative_volume_error < 1e-14);
    }

    #[test]
    fn extra_gas_produced_leaves_volume_deficit_on_both_routes() {
        let mut input = case();
        let mut second = input.surveys[0].clone();
        second.elapsed_s *= 2.;
        second.net_gas_produced_sm3 += 1000.;
        input.surveys.push(second);
        let report = input.run().unwrap();
        equal(report.rows[1].inventory_error_m3, -12.);
        equal(report.rows[1].balance_error_m3, -12.);
        equal(report.max_abs_relative_volume_error, 12. / 1980.);
    }

    #[test]
    fn no_gas_cap_and_only_solution_gas_left() {
        let mut input = case();
        input.initial.free_gas_sm3 = 0.;
        let s = &mut input.surveys[0];
        s.pvt = input.initial.pvt.clone();
        s.net_gas_produced_sm3 = s.net_oil_produced_sm3 * s.pvt.rs;
        s.net_water_produced_sm3 = -240.;
        s.aquifer_influx_sm3 = 0.;
        s.pore_volume_m3 = 1700.;
        let result = input.run().unwrap();
        equal(result.gas_cap_ratio, 0.);
        equal(result.rows[0].free_gas_sm3, 0.);
        equal(result.rows[0].inventory_error_m3, 0.);
        equal(result.rows[0].withdrawal_m3, 0.);
        input.surveys[0].net_gas_produced_sm3 += 1.;
        assert!(input.run().unwrap_err().contains("free gas"));
    }

    #[test]
    fn rejects_impossible_inventories_and_invalid_inputs() {
        for change in [
            (|s: &mut Survey| s.net_oil_produced_sm3 = 1001.) as fn(&mut Survey),
            |s| s.net_water_produced_sm3 = 591.,
            |s| s.net_gas_produced_sm3 = 130001.,
            |s| s.aquifer_influx_sm3 = -1.,
            |s| s.pvt.rs = -1.,
            |s| s.pvt.bo = 0.,
            |s| s.pvt.bg = f64::NAN,
            |s| s.pvt.pressure_pa = 0.,
            |s| s.pore_volume_m3 = f64::INFINITY,
        ] {
            let mut input = case();
            change(&mut input.surveys[0]);
            assert!(input.validate().is_err());
        }
        let mut input = case();
        input.surveys.push(input.surveys[0].clone());
        assert!(input.run().is_err());
        input.surveys[1].elapsed_s *= 2.;
        input.surveys[1].aquifer_influx_sm3 = 0.;
        assert!(input.run().is_err());
    }
}
