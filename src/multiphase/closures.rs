//! Optional co-current gas slip and sensible-heat closures for a straight pipe.
use super::{positive, Components, Drift, Pipe, GRAVITY, PI};
use serde::{Deserialize, Serialize};

/// Slip closure in the direction of flow. Only Beggs-Brill infers a pattern.
#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
#[serde(tag = "model", rename_all = "snake_case", deny_unknown_fields)]
pub enum InclinedDrift {
    BeggsBrill {
        surface_tension_n_m: f64,
    },
    /// Axial projection of the low-gas-fraction Harmathy rise velocity.
    Bubbly {
        distribution: f64,
        surface_tension_n_m: f64,
    },
    /// Inertia-dominated elongated bubble at low mixture Froude number.
    TaylorBubble {
        distribution: f64,
    },
}

impl InclinedDrift {
    fn distribution(self) -> f64 {
        match self {
            Self::BeggsBrill { .. } => 1.,
            Self::Bubbly { distribution, .. } | Self::TaylorBubble { distribution } => distribution,
        }
    }

    pub(super) fn validate(self, pipe: &Pipe) -> Result<(), String> {
        if pipe.drift.is_some() {
            return Err("specify only one of drift and inclined_drift".into());
        }
        if let Self::BeggsBrill {
            surface_tension_n_m,
        } = self
        {
            if pipe.darcy_friction_factor.is_some() {
                return Err("Beggs-Brill requires computed friction".into());
            }
            return positive("surface_tension_n_m", surface_tension_n_m);
        }
        if pipe.rise_m < 0.0 {
            return Err("inclined_drift requires horizontal or upward flow".into());
        }
        if !self.distribution().is_finite() || self.distribution() < 1.0 {
            return Err("inclined_drift needs finite distribution >= 1".into());
        }
        if let Self::Bubbly {
            surface_tension_n_m,
            ..
        } = self
        {
            positive("surface_tension_n_m", surface_tension_n_m)?;
        }
        Ok(())
    }

    pub(super) fn drift(
        self,
        pipe: &Pipe,
        speed: f64,
        rho_l: f64,
        rho_g: f64,
    ) -> Result<Drift, String> {
        if rho_l <= rho_g {
            return Err("inclined_drift requires a denser liquid than gas".into());
        }
        let sin = pipe.rise_m / pipe.length_m;
        let velocity_m_s = match self {
            Self::BeggsBrill { .. } => return Err("pattern model requires liquid fraction".into()),
            Self::Bubbly {
                surface_tension_n_m,
                ..
            } => {
                let scale = GRAVITY * surface_tension_n_m * (1.0 - rho_g / rho_l) / rho_l;
                positive("bubble rise scale", scale)?;
                1.53 * scale.sqrt().sqrt() * sin
            }
            Self::TaylorBubble { .. } => {
                let scale = (GRAVITY * pipe.diameter_m).sqrt();
                if speed / scale > 3.5 {
                    return Err("Taylor bubble mixture Froude number exceeds 3.5".into());
                }
                let cos = ((1.0 - sin) * (1.0 + sin)).sqrt();
                (0.542 * cos + 0.345 * sin) * scale
            }
        };
        Ok(Drift {
            distribution: self.distribution(),
            velocity_m_s,
        })
    }
}

/// A constant-ambient, constant-capacity-rate sensible heat balance.
/// Transport properties are corrected relative to the supplied PVT tables.
#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Thermal {
    pub inlet_temperature_k: f64,
    pub ambient_temperature_k: f64,
    pub reference_temperature_k: f64,
    pub specific_heat_j_kg_k: f64,
    /// Overall coefficient based on the inside diameter.
    pub heat_transfer_w_m2_k: f64,
    #[serde(default)]
    pub oil_expansion_k_inv: f64,
    #[serde(default)]
    pub water_expansion_k_inv: f64,
    /// Signed d ln(mu) / dT for the three phases at fixed pressure.
    #[serde(default)]
    pub viscosity_slope_k_inv: Components,
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct HeatBalance {
    pub inlet_temperature_k: f64,
    pub outlet_temperature_k: f64,
    /// Positive from the stream to the surroundings.
    pub wall_heat_loss_w: f64,
    pub residual_w: f64,
}

impl Thermal {
    pub(super) fn validate(&self, rate: Components) -> Result<(), String> {
        if rate == Components::default() {
            return Err("thermal traverse requires a flowing stream".into());
        }
        positive("inlet_temperature_k", self.inlet_temperature_k)?;
        positive("ambient_temperature_k", self.ambient_temperature_k)?;
        positive("reference_temperature_k", self.reference_temperature_k)?;
        positive("specific_heat_j_kg_k", self.specific_heat_j_kg_k)?;
        if !self.heat_transfer_w_m2_k.is_finite() || self.heat_transfer_w_m2_k < 0.0 {
            return Err("heat_transfer_w_m2_k must be finite and nonnegative".into());
        }
        for coefficient in [self.oil_expansion_k_inv, self.water_expansion_k_inv] {
            if !coefficient.is_finite() || coefficient < 0.0 {
                return Err("thermal expansion coefficients must be finite and nonnegative".into());
            }
        }
        if !self
            .viscosity_slope_k_inv
            .values()
            .iter()
            .all(|x| x.is_finite())
        {
            return Err("viscosity slopes must be finite".into());
        }
        Ok(())
    }

    /// Apply B(T)/B(ref) and mu(T)/mu(ref) to the reciprocal fields
    /// used by the PVT evaluator. Rs and Rv remain functions of pressure.
    pub(super) fn correct(self, t: f64, b: &mut [f64; 3], bm: &mut [f64; 3]) -> Result<(), String> {
        let dt = t - self.reference_temperature_k;
        let expansion = [
            (self.oil_expansion_k_inv * dt).exp(),
            (self.water_expansion_k_inv * dt).exp(),
            t / self.reference_temperature_k,
        ];
        for (i, slope) in self.viscosity_slope_k_inv.values().into_iter().enumerate() {
            b[i] /= expansion[i];
            bm[i] = bm[i] / expansion[i] / (slope * dt).exp();
            positive("thermal inverse formation volume factor", b[i])?;
            positive("thermal inverse mobility denominator", bm[i])?;
            positive("thermal viscosity", b[i] / bm[i])?;
        }
        Ok(())
    }

    pub(super) fn profile(self, pipe: &Pipe, mass: f64) -> Result<HeatProfile, String> {
        let capacity = mass * self.specific_heat_j_kg_k;
        positive("heat capacity rate", capacity)?;
        let decay = self.heat_transfer_w_m2_k * PI * pipe.diameter_m / capacity;
        let exponent = -decay * pipe.length_m;
        if !exponent.is_finite() {
            return Err("nonfinite heat-transfer exponent".into());
        }
        let inlet_temperature_k = self.inlet_temperature_k;
        let outlet_temperature_k = self.temperature(exponent);
        positive("outlet_temperature_k", outlet_temperature_k)?;
        // Integrate U*pi*D*(T-Ta) independently of the temperature subtraction.
        let wall_heat_loss_w =
            capacity * ((self.ambient_temperature_k - inlet_temperature_k) * exponent.exp_m1());
        let residual_w = capacity * (inlet_temperature_k - outlet_temperature_k) - wall_heat_loss_w;
        if !residual_w.is_finite() {
            return Err("nonfinite sensible heat balance".into());
        }
        Ok(HeatProfile {
            thermal: self,
            decay,
            balance: HeatBalance {
                inlet_temperature_k,
                outlet_temperature_k,
                wall_heat_loss_w,
                residual_w,
            },
        })
    }

    fn temperature(self, exponent: f64) -> f64 {
        let delta = self.inlet_temperature_k - self.ambient_temperature_k;
        if exponent > -0.5 {
            self.inlet_temperature_k + delta * exponent.exp_m1()
        } else {
            self.ambient_temperature_k + delta * exponent.exp()
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub(super) struct HeatProfile {
    pub thermal: Thermal,
    decay: f64,
    pub balance: HeatBalance,
}

impl HeatProfile {
    pub fn temperature(self, distance: f64) -> f64 {
        self.thermal.temperature(-self.decay * distance)
    }
}
