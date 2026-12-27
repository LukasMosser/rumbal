//! A single commingled completion at the tank datum. At trial pressure and
//! drawdown the water and gas balances each have a piecewise linear inverse.
use super::{Components, Phase};
use crate::positive;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Producer {
    pub connection_m3: f64,
    pub control: Control,
}

#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum Control {
    Bhp {
        pressure_pa: f64,
    },
    OilRate {
        rate_sm3_s: f64,
        min_bhp_pa: f64,
    },
    GasRate {
        rate_sm3_s: f64,
        min_bhp_pa: f64,
    },
    /// Combined standard oil and water component rate.
    LiquidRate {
        rate_sm3_s: f64,
        min_bhp_pa: f64,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ActiveControl {
    Initial,
    Prescribed,
    Bhp,
    OilRate,
    GasRate,
    LiquidRate,
    BhpLimit,
    Closed,
}

impl Producer {
    pub(super) fn validate(self) -> Result<(), String> {
        positive("connection_m3", self.connection_m3)?;
        match self.control {
            Control::Bhp { pressure_pa } => positive("BHP", pressure_pa),
            Control::OilRate {
                rate_sm3_s,
                min_bhp_pa,
            }
            | Control::GasRate {
                rate_sm3_s,
                min_bhp_pa,
            }
            | Control::LiquidRate {
                rate_sm3_s,
                min_bhp_pa,
            } => {
                positive("min_bhp_pa", min_bhp_pa)?;
                if rate_sm3_s < 0.0 || !rate_sm3_s.is_finite() {
                    return Err("invalid rate_sm3_s".into());
                }
                Ok(())
            }
        }
    }
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RelPerm {
    pub water_oil: Vec<RelPermPoint>,
    pub gas_oil: Vec<RelPermPoint>,
}

#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RelPermPoint {
    pub s: f64,
    pub kr: f64,
    pub kro: f64,
}

impl RelPerm {
    pub(crate) fn validate(&self) -> Result<(), String> {
        for (name, points) in [("water_oil", &self.water_oil), ("gas_oil", &self.gas_oil)] {
            if points.len() < 2 || points[0].kr != 0.0 || points[points.len() - 1].kro != 0.0 {
                return Err(format!(
                    "{name} needs at least two rows, initial kr=0 and final kro=0"
                ));
            }
            if points.iter().any(|pt| {
                [pt.s, pt.kr, pt.kro]
                    .iter()
                    .any(|v| !(0.0..=1.0).contains(v))
            }) || points
                .windows(2)
                .any(|x| x[0].s >= x[1].s || x[0].kr > x[1].kr || x[0].kro < x[1].kro)
            {
                return Err(format!("{name} requires fractions, increasing s, nondecreasing kr and nonincreasing kro"));
            }
        }
        let swc = self.water_oil[0].s;
        if self.gas_oil[0].s != 0.0 || oil_curve(&self.gas_oil, 1.0 - swc) > 1e-12 {
            return Err("gas_oil must start at sg=0 and reach kro=0 by sg=1-swc".into());
        }
        Ok(())
    }

    /// Evaluated directly at a trial end state in the connected solver.
    pub(crate) fn values(&self, phase: Phase, sw: f64, sg: f64) -> [f64; 3] {
        let ko = if matches!(phase, Phase::Gas | Phase::Water) {
            0.0
        } else {
            self.oil(sw, sg)
        };
        [
            ko,
            invert(&self.water_oil, sw, 0.0).1,
            invert(&self.gas_oil, sg, 0.0).1,
        ]
    }

    fn oil(&self, sw: f64, sg: f64) -> f64 {
        let swc = self.water_oil[0].s;
        let excess = (sw - swc).max(0.0);
        let h = excess + sg;
        let ow = oil_curve(&self.water_oil, swc + h);
        let og = oil_curve(&self.gas_oil, h);
        if h < 1e-10 {
            (ow + og) * 0.5
        } else {
            (excess * ow + sg * og) / h
        }
    }
}

fn oil_curve(points: &[RelPermPoint], s: f64) -> f64 {
    let j = points
        .partition_point(|r| r.s <= s)
        .clamp(1, points.len() - 1);
    let (a, b) = (points[j - 1], points[j]);
    let t = ((s - a.s) / (b.s - a.s)).clamp(0.0, 1.0);
    a.kro + t * (b.kro - a.kro)
}

// Solve S + lambda kr(S) = total. Interpolate S and kr on the transformed
// axis. Using a difference of inventories to obtain a tiny rate loses digits.
fn invert(points: &[RelPermPoint], total: f64, lambda: f64) -> (f64, f64) {
    let axis = |r: &RelPermPoint| r.s + lambda * r.kr;
    let j = points.partition_point(|r| axis(r) <= total);
    if j == 0 {
        return (total, 0.0);
    }
    let a = points[j - 1];
    if j == points.len() {
        return (total - lambda * a.kr, a.kr);
    }
    let b = points[j];
    let t = (total - axis(&a)) / (axis(&b) - axis(&a));
    (a.s + t * (b.s - a.s), a.kr + t * (b.kr - a.kr))
}

/// End-of-step volumes divided by pore volume, before the implicit producer.
pub(super) struct Mixture {
    pub p: f64,
    pub pv: f64,
    pub rs: f64,
    pub rv: f64,
    pub phase: Phase,
    pub total: [f64; 3],
    pub props: super::pvt::Properties,
}

pub(super) struct Flow {
    pub s: [f64; 3],
    pub rate: Components,
    pub bhp: Option<f64>,
    pub control: ActiveControl,
}

impl Mixture {
    pub fn produce(&self, kr: &RelPerm, producer: Producer, dt: f64) -> Result<Flow, String> {
        let flow = |dp: f64, control: ActiveControl| {
            let mobility = self.props.inv_b_mu.map(|m| m * producer.connection_m3 * dp);
            let lambda: [f64; 3] =
                std::array::from_fn(|i| (dt / self.pv) * mobility[i] / self.props.inv_b[i]);
            let (sw, kw) = invert(&kr.water_oil, self.total[1], lambda[1]);
            let (sg, kg) = invert(&kr.gas_oil, self.total[2], lambda[2]);
            let ko = if matches!(self.phase, Phase::Gas | Phase::Water) {
                0.0
            } else {
                kr.oil(sw, sg)
            };
            let so = self.total[0] - lambda[0] * ko;
            let rate = Components::totals(
                [ko * mobility[0], kw * mobility[1], kg * mobility[2]],
                self.rs,
                self.rv,
            );
            Flow {
                s: [so, sw, sg],
                rate,
                bhp: Some(self.p - dp),
                control,
            }
        };
        let (floor, target, control) = match producer.control {
            Control::Bhp { pressure_pa } => (pressure_pa, None, ActiveControl::Bhp),
            Control::OilRate {
                rate_sm3_s,
                min_bhp_pa,
            } => (min_bhp_pa, Some(rate_sm3_s), ActiveControl::OilRate),
            Control::GasRate {
                rate_sm3_s,
                min_bhp_pa,
            } => (min_bhp_pa, Some(rate_sm3_s), ActiveControl::GasRate),
            Control::LiquidRate {
                rate_sm3_s,
                min_bhp_pa,
            } => (min_bhp_pa, Some(rate_sm3_s), ActiveControl::LiquidRate),
        };
        if target == Some(0.0) {
            return Ok(flow(0.0, ActiveControl::Closed));
        }
        if self.p <= floor {
            // Datum pressure of a closed, externally pressured well.
            return Ok(Flow {
                bhp: Some(floor),
                ..flow(0.0, ActiveControl::Closed)
            });
        }
        let mut hi = self.p - floor;
        let limit = Flow {
            bhp: Some(floor),
            ..flow(
                hi,
                if target.is_some() {
                    ActiveControl::BhpLimit
                } else {
                    control
                },
            )
        };
        let Some(target) = target else {
            return Ok(limit);
        };
        let rate = |f: &Flow| match producer.control {
            Control::OilRate { .. } => f.rate.oil,
            Control::GasRate { .. } => f.rate.gas,
            Control::LiquidRate { .. } => f.rate.oil + f.rate.water,
            Control::Bhp { .. } => unreachable!("the BHP control has no rate target"),
        };
        if rate(&limit) <= target {
            return Ok(limit);
        }
        let mut lo = 0.0;
        for _ in 0..90 {
            let dp = lo + 0.5 * (hi - lo);
            let f = flow(dp, control);
            let err = rate(&f) - target;
            if err.abs() <= 2e-14 * target {
                return Ok(f);
            }
            if err > 0.0 {
                hi = dp;
            } else {
                lo = dp;
            }
        }
        Err(format!(
            "cannot resolve the requested rate at {} Pa",
            self.p
        ))
    }
}
