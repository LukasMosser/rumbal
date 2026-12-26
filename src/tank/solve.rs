//! Reduce the coupled implicit problem without sharing Darcy's nonlinear method.
use super::{
    well::{Flow, Mixture},
    ActiveControl, BlackOil, Components, Period, Phase,
};

pub(super) struct Solution {
    pub p: f64,
    pub pv: f64,
    pub s: [f64; 3],
    pub rs: f64,
    pub rv: f64,
    pub phase: Phase,
    pub inv_b: [f64; 3],
    pub rate: Components,
    pub bhp: Option<f64>,
    pub control: ActiveControl,
    pub residual: f64,
    pub iterations: u32,
}

impl Solution {
    pub(super) fn accept(mut self, iterations: u32) -> Result<Self, String> {
        if self.residual.abs() > 2e-13 * self.pv {
            return Err(format!(
                "pressure solve ended with volume mismatch {} m3",
                self.residual
            ));
        }
        // The scalar equation enforces sum(S) = 1. Remove only its roundoff,
        // scaling occupied phases together so absent phases stay exactly absent.
        let sum = self.s.iter().sum::<f64>();
        for s in &mut self.s {
            *s /= sum;
            if !(0.0..=1.0).contains(s) {
                return Err("negative or invalid saturation at pressure root".into());
            }
        }
        self.iterations = iterations;
        Ok(self)
    }
}

/// Equilibrium partition of standard component amounts or rates. The
/// principal volumes are oil in oil, water, and gas in gas, respectively.
#[derive(Debug, Clone, Copy)]
pub struct Partition {
    pub phase: Phase,
    pub rs: f64,
    pub rv: f64,
    pub principal: Components,
    pub props: super::pvt::Properties,
}

impl super::Pvt {
    /// Split a nonnegative inventory or stream at p using validated tables.
    /// Use the same reference conditions throughout the entire production system.
    pub fn partition(&self, p: f64, amount: Components) -> Result<Partition, String> {
        amount.check("component amounts")?;
        let (rs_sat, rv_sat) = self.saturated(p);
        let Components {
            oil: o,
            water: w,
            gas: g,
        } = amount;
        // Use the PVT tolerance on the component ratio. At saturation a
        // roundoff-sized excess must not change a shut-in tank's phase.
        let (phase, x, y, rs, rv) = if o == 0.0 && g == 0.0 {
            (Phase::Water, 0.0, 0.0, 0.0, 0.0)
        } else if g <= rs_sat * o * (1.0 + super::pvt::RATIO_TOL) {
            (Phase::Oil, o, 0.0, (g / o).min(rs_sat), 0.0)
        } else if o <= rv_sat * g * (1.0 + super::pvt::RATIO_TOL) {
            (Phase::Gas, 0.0, g, rs_sat, (o / g).min(rv_sat))
        } else {
            let d = 1.0 - rs_sat * rv_sat;
            (
                Phase::Both,
                (o - rv_sat * g) / d,
                (g - rs_sat * o) / d,
                rs_sat,
                rv_sat,
            )
        };
        let props = self.properties(p, rs, rv)?;
        let principal = Components {
            oil: x,
            water: w,
            gas: y,
        };
        principal.check("principal amounts")?;
        Ok(Partition {
            phase,
            rs,
            rv,
            principal,
            props,
        })
    }

    // At a fixed trial pressure the fluids still in the tank and those
    // entering a well at step end share the same Rs and Rv.
    pub(super) fn split(
        &self,
        rock: &super::Rock,
        p: f64,
        amount: Components,
    ) -> Result<Mixture, String> {
        let Partition {
            phase,
            rs,
            rv,
            principal,
            props,
        } = self.partition(p, amount)?;
        let pv = rock.volume(p);
        let total = std::array::from_fn(|i| principal.values()[i] / props.inv_b[i] / pv);
        if !total.iter().all(|v| v.is_finite() && *v >= 0.0) {
            return Err("invalid phase volume in equilibrium split".into());
        }
        Ok(Mixture {
            p,
            pv,
            rs,
            rv,
            phase,
            total,
            props,
        })
    }
}

impl BlackOil {
    fn trial(
        &self,
        p: f64,
        amount: Components,
        period: &Period,
        dt: f64,
    ) -> Result<Solution, String> {
        let mix = self.pvt.split(&self.rock, p, amount)?;
        let f = if let Some(well) = period.producer {
            mix.produce(self.relperm.as_ref().expect("producer validated"), well, dt)?
        } else {
            Flow {
                s: mix.total,
                rate: period.withdrawal_sm3_s,
                bhp: None,
                control: ActiveControl::Prescribed,
            }
        };
        f.rate.check("production rate")?;
        let residual = (f.s.iter().sum::<f64>() - 1.0) * mix.pv;
        if !residual.is_finite() {
            return Err("non-finite volume residual".into());
        }
        Ok(Solution {
            p,
            pv: mix.pv,
            rs: mix.rs,
            rv: mix.rv,
            phase: mix.phase,
            s: f.s,
            inv_b: mix.props.inv_b,
            rate: f.rate,
            bhp: f.bhp,
            control: f.control,
            residual,
            iterations: 0,
        })
    }

    pub(super) fn solve(
        &self,
        amount: Components,
        period: &Period,
        dt: f64,
        previous: f64,
    ) -> Result<Solution, String> {
        let eval = |p| self.trial(p, amount, period, dt);
        // Screen for multiple crossings and degenerate storage before selecting
        // a root. A stable tank has excess occupied volume below its root.
        let (min, max) = (self.min_pressure_pa, self.max_pressure_pa);
        let mut points = vec![min, max, previous];
        points.extend((1..32).map(|i| min + (max - min) * (f64::from(i) / 32.0)));
        use super::pvt::{Gas, Oil};
        match &self.pvt.oil {
            Oil::Dead { points: table } => points.extend(table.iter().map(|x| x.pressure_pa)),
            Oil::Live { branches } => {
                points.extend(branches.iter().map(|b| b.points[0].pressure_pa))
            }
        }
        match &self.pvt.gas {
            Gas::Dry { points: table } => points.extend(table.iter().map(|x| x.pressure_pa)),
            Gas::Wet { branches } => points.extend(branches.iter().map(|x| x.pressure_pa)),
        }
        points.retain(|p| (min..=max).contains(p));
        points.sort_by(f64::total_cmp);
        points.dedup_by(|a, b| (*a - *b).abs() <= 8.0 * f64::EPSILON * a.abs());
        let mut lo = None;
        let mut hi = None;
        let mut exact = None;
        for p in points {
            let trial = eval(p)?;
            if trial.residual.abs() <= 4.0 * f64::EPSILON * trial.pv {
                if exact.is_some() || hi.is_some() {
                    return Err("pressure is ambiguous or storage is unresolved".into());
                }
                exact = Some(trial);
            } else if trial.residual > 0.0 {
                if hi.is_some() || exact.is_some() {
                    return Err("multiple or unstable pressure roots in the solve interval".into());
                }
                lo = Some(trial);
            } else if hi.is_none() {
                hi = Some(trial);
            }
        }
        if let Some(point) = exact {
            return point.accept(0);
        }
        let (Some(mut a), Some(mut b)) = (lo, hi) else {
            return Err(format!("no volume balance root in [{min}, {max}] Pa"));
        };
        for k in 1..=80 {
            let p = a.p + 0.5 * (b.p - a.p);
            if p == a.p || p == b.p {
                let best = if a.residual.abs() < b.residual.abs() {
                    a
                } else {
                    b
                };
                return best.accept(k);
            }
            let mid = eval(p)?;
            if mid.residual == 0.0 {
                return mid.accept(k);
            }
            if mid.residual > 0.0 {
                a = mid;
            } else {
                b = mid;
            }
        }
        Err("tank pressure iteration limit".into())
    }
}
