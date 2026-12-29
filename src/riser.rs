//! Reduced terrain slugging model. SI units and absolute pressures.
//! See docs/riser.md for geometry, flow closures and limitations.
use crate::positive;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;
const G: f64 = 9.80665;
#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Riser {
    pub diameter_m: f64,
    pub height_m: f64,
    pub feed_length_m: f64,
    pub decline_rad: f64,
    pub density_kg_m3: f64,
    /// Specific gas constant times absolute temperature.
    pub rt_j_kg: f64,
    pub separator_pa: f64,
    pub gas_in_kg_s: f64,
    pub liquid_in_kg_s: f64,
    /// Effective discharge area, including the valve coefficient.
    pub choke_m2: f64,
    pub bend_cd: f64,
    pub flooding_m_s: f64,
}
#[derive(Clone, Copy, Debug)]
pub struct Inventory {
    pub liquid_kg: f64,
    pub feed_gas_kg: f64,
    pub riser_gas_kg: f64,
}
#[derive(Clone, Copy, Debug)]
pub struct Flow {
    pub feed_pa: f64,
    pub top_pa: f64,
    pub riser_holdup: f64,
    pub exposed: f64,
    pub transfer_kg_s: f64,
    pub liquid_out_kg_s: f64,
    pub gas_out_kg_s: f64,
}
#[derive(Clone, Copy, Debug)]
pub struct Step {
    pub next: Inventory,
    pub liquid_out_kg: f64,
    pub gas_out_kg: f64,
}
impl Riser {
    fn area(&self) -> f64 {
        PI * self.diameter_m.powi(2) / 4.
    }
    fn check(&self) -> Result<(), String> {
        for (name, x) in [
            ("diameter", self.diameter_m),
            ("height", self.height_m),
            ("feed", self.feed_length_m),
            ("liquid density", self.density_kg_m3),
            ("RT", self.rt_j_kg),
            ("separator", self.separator_pa),
            ("choke", self.choke_m2),
            ("flooding", self.flooding_m_s),
            ("gas inflow", self.gas_in_kg_s),
            ("liquid inflow", self.liquid_in_kg_s),
            ("bend", self.bend_cd),
        ] {
            positive(name, x)?;
        }
        if !(0.001..=0.5).contains(&self.decline_rad)
            || self.bend_cd > 1.
            || self.choke_m2 > self.area()
        {
            return Err("invalid decline or opening".into());
        }
        Ok(())
    }
    /// Initialize with a specified fraction of riser volume occupied by liquid,
    /// a covered bend, and hydrostatically consistent gas pressures.
    pub fn initial(&self, fill: f64) -> Result<Inventory, String> {
        self.check()?;
        if !(0.01..=0.99).contains(&fill) {
            return Err("initial fill out of range".into());
        }
        let a = self.area();
        let h = self.diameter_m / self.decline_rad.cos();
        let pool = a * h / self.decline_rad.sin();
        let v = a * self.height_m;
        let gas = self.separator_pa * (1. - fill) * v / self.rt_j_kg;
        let p = self.separator_pa
            + G * ((self.density_kg_m3 * fill * v + gas) / a - self.density_kg_m3 * h);
        let m = Inventory {
            liquid_kg: self.density_kg_m3 * (fill * v + pool),
            feed_gas_kg: p * (self.feed_length_m * a - pool) / self.rt_j_kg,
            riser_gas_kg: gas,
        };
        self.flow(m)?;
        Ok(m)
    }
    pub fn flow(&self, state: Inventory) -> Result<Flow, String> {
        self.check()?;
        let a = self.area();
        let rv = a * self.height_m;
        let fv = a * self.feed_length_m;
        let rho = self.density_kg_m3;
        let vl = state.liquid_kg / rho;
        let fg = state.feed_gas_kg;
        let rg = state.riser_gas_kg;
        if !(vl > 0. && vl < rv + fv && fg > 0. && rg > 0.) {
            return Err("invalid phase inventory, reduce the interval".into());
        }
        // Allocate the liquid between pool and riser from hydrostatic balance.
        // The residual is strictly increasing in pool volume.
        let head = |pool: f64| {
            let h = pool * self.decline_rad.sin() / a;
            let p1 = fg * self.rt_j_kg / (fv - pool);
            let p2 = rg * self.rt_j_kg / (rv - vl + pool);
            let base = p2 + G * (rho * (vl - pool) + rg) / a;
            (p1 + rho * G * h - base, p1, p2, h)
        };
        let mut lo = (vl - rv).max(0.);
        let mut hi = vl.min(fv);
        if hi < fv && head(hi).0 < 0. {
            return Err("liquid drained out of riser".into());
        }
        for _ in 0..42 {
            let x = 0.5 * (lo + hi);
            if head(x).0 < 0. {
                lo = x
            } else {
                hi = x
            }
        }
        let pool = 0.5 * (lo + hi);
        let (excess, p1, p2, h) = head(pool);
        let seal = self.diameter_m / self.decline_rad.cos();
        let open = (1. - h / seal).clamp(0., 1.);
        let angle = (1. - 2. * open).acos();
        let exposed = (angle - angle.cos() * angle.sin()) / PI;
        let r1 = p1 / self.rt_j_kg;
        let r2 = p2 / self.rt_j_kg;
        if !(r1 > 0. && r1 < rho && r2 > 0. && r2 < rho) {
            return Err("gas density outside model".into());
        }
        let drive = excess.max(0.) + rho * G * (seal - h).max(0.);
        let speed = self.bend_cd * open * (2. * drive / r1).sqrt();
        let transfer = a * exposed * r1 * speed;
        let fill = (vl - pool) / rv;
        // At low speed liquid collects below the exit. At high speed it
        // approaches the bulk fraction. The exit sits below a small gas cap.
        let q = (speed / self.flooding_m_s).powi(2) * r1 / (rho - r1);
        let entrainment = q.powi(2) / (1. + q.powi(2));
        let overflow = ((fill - 0.90) / 0.07).clamp(0., 1.);
        let wet = overflow + (fill - overflow) * entrainment;
        // Linearize the orifice below 500 Pa to avoid valve chatter near zero flow.
        let dp = (p2 - self.separator_pa).max(0.);
        let rate =
            self.choke_m2 * dp * (2. / (dp.max(500.) * (wet * rho + (1. - wet) * r2))).sqrt();
        if !rate.is_finite() || !transfer.is_finite() || !(0.0..=1.).contains(&fill) {
            return Err("invalid discharge".into());
        }
        Ok(Flow {
            feed_pa: p1,
            top_pa: p2,
            riser_holdup: fill,
            exposed,
            transfer_kg_s: transfer,
            liquid_out_kg_s: rate * wet * rho,
            gas_out_kg_s: rate * (1. - wet) * r2,
        })
    }
    /// RK4 uses identical integrated fluxes for inventory and discharge.
    pub fn step(&self, old: Inventory, dt: f64) -> Result<Step, String> {
        positive("time step", dt)?;
        let move_mass = |t: f64, f: [f64; 3]| Inventory {
            liquid_kg: old.liquid_kg + t * (self.liquid_in_kg_s - f[0]),
            feed_gas_kg: old.feed_gas_kg + t * (self.gas_in_kg_s - f[1]),
            riser_gas_kg: old.riser_gas_kg + t * (f[1] - f[2]),
        };
        let flux = |m| {
            self.flow(m)
                .map(|f| [f.liquid_out_kg_s, f.transfer_kg_s, f.gas_out_kg_s])
        };
        let a = flux(old)?;
        let b = flux(move_mass(0.5 * dt, a))?;
        let c = flux(move_mass(0.5 * dt, b))?;
        let d = flux(move_mass(dt, c))?;
        let f = std::array::from_fn(|i| (a[i] + 2. * b[i] + 2. * c[i] + d[i]) / 6.);
        let next = move_mass(dt, f);
        self.flow(next)?;
        Ok(Step {
            next,
            liquid_out_kg: f[0] * dt,
            gas_out_kg: f[2] * dt,
        })
    }
}
