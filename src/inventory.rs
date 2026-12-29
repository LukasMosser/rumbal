//! Lumped wellbore storage and pressure-controlled separator inventory.
//! All quantities are SI, with component volumes at standard conditions.
use crate::{gathering::SeparatorReport, multiphase::Fluid, positive, tank::Components};

#[derive(Clone, Copy, Debug)]
pub struct WellStorage {
    pub capacity_m3_pa: f64,
    pub pressure_pa: f64,
    /// Effective liquid-equivalent volume on the same basis as both rates.
    pub volume_m3: f64,
    pub inventory_sm3: Components,
}

impl WellStorage {
    /// Backward Euler with perfect mixing. The sandface stream is specified
    /// independently of the wellhead withdrawal. Return the next state and
    /// the withdrawn component rates without modifying the original state.
    pub fn step(
        &self,
        dt_s: f64,
        sandface_m3_s: f64,
        feed_sm3_s: Components,
        withdrawal_m3_s: f64,
    ) -> Result<(Self, Components), String> {
        positive("duration", dt_s)?;
        positive("wellbore volume", self.volume_m3)?;
        positive("storage coefficient", self.capacity_m3_pa)?;
        positive("wellbore pressure", self.pressure_pa)?;
        self.inventory_sm3.check("initial wellbore inventory")?;
        feed_sm3_s.check("sandface feed")?;
        for q in [sandface_m3_s, withdrawal_m3_s] {
            if !q.is_finite() || q < 0. {
                return Err("well rates must be finite and nonnegative".into());
            }
        }
        if (sandface_m3_s == 0.) != (feed_sm3_s == Components::default()) {
            return Err("inconsistent sandface volume and component feed".into());
        }
        let change = (sandface_m3_s - withdrawal_m3_s) * dt_s;
        let volume_m3 = self.volume_m3 + change;
        let pressure_pa = self.pressure_pa + change / self.capacity_m3_pa;
        positive("remaining volume", volume_m3)?;
        positive("new wellbore pressure", pressure_pa)?;
        let available = self.volume_m3 + sandface_m3_s * dt_s;
        positive("total supply", available)?;
        let density = (self.inventory_sm3 + feed_sm3_s * dt_s) * (1. / available);
        let inventory_sm3 = density * volume_m3;
        let out = density * withdrawal_m3_s;
        inventory_sm3.check("remaining inventory")?;
        out.check("outflow")?;
        Ok((
            Self {
                volume_m3,
                pressure_pa,
                inventory_sm3,
                ..*self
            },
            out,
        ))
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SeparatorStorage {
    pub pressure_pa: f64,
    pub residence_s: f64,
    pub inventory_sm3: Components,
}

impl SeparatorStorage {
    /// Fixed pressure and one residence time for all components. Partition
    /// the actual discharge at vessel pressure after updating the inventory.
    pub fn step(
        &self,
        fluid: &Fluid,
        dt_s: f64,
        feed_sm3_s: Components,
    ) -> Result<(Self, SeparatorReport), String> {
        positive("duration", dt_s)?;
        positive("residence time", self.residence_s)?;
        fluid.validate()?;
        if !(fluid.min_pressure_pa..=fluid.max_pressure_pa).contains(&self.pressure_pa) {
            return Err("vessel pressure outside PVT interval".into());
        }
        self.inventory_sm3.check("initial vessel inventory")?;
        feed_sm3_s.check("vessel feed")?;
        let denom = self.residence_s + dt_s;
        positive("combined time", denom)?;
        let out = (self.inventory_sm3 + feed_sm3_s * dt_s) * (1. / denom);
        let inventory_sm3 = out * self.residence_s;
        inventory_sm3.check("vessel inventory")?;
        let report = SeparatorReport::flash(fluid, out, self.pressure_pa)?;
        Ok((
            Self {
                inventory_sm3,
                ..*self
            },
            report,
        ))
    }
}
