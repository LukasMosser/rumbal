//! Steady frozen-mixture restrictions.
use super::{Choke, SurfaceNetwork, SurfaceReport};
use crate::{
    check_version,
    gathering::{local_rates, mass},
    multiphase::Fluid,
    positive,
    tank::Components,
};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Same network as Surface, with an explicit gas expansion exponent for
/// mixed-phase restrictions. Explicit dry-gas chokes retain their own law.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MultiphaseSurface {
    pub schema_version: u32,
    pub fluid: Fluid,
    pub network: SurfaceNetwork,
    #[serde(deserialize_with = "crate::gathering::read_rates")]
    pub rates_sm3_s: BTreeMap<String, Components>,
    pub separator_pressure_pa: f64,
    pub gas_exponent: f64,
}

impl MultiphaseSurface {
    pub fn validate(&self) -> Result<(), String> {
        check_version(self.schema_version)?;
        exponent(self.gas_exponent)?;
        self.network
            .check_inputs(&self.fluid, &self.rates_sm3_s, self.separator_pressure_pa)
            .map(drop)
    }
    pub fn run(&self) -> Result<SurfaceReport, String> {
        check_version(self.schema_version)?;
        self.network.solve_multiphase(
            &self.fluid,
            &self.rates_sm3_s,
            self.separator_pressure_pa,
            self.gas_exponent,
        )
    }
}

pub(super) fn exponent(k: f64) -> Result<(), String> {
    if !(1.0 < k && k <= 2.0) {
        return Err("gas_exponent must be in (1, 2]".into());
    }
    Ok(())
}

// v_l and v_g are inlet phase volumes per unit total mass. Frozen
// composition, incompressible liquid, polytropic gas, no approach velocity.
// Maximize 2 integral(v dp) / v_throat² over admissible pressure ratios.
fn capacity(p: f64, back: f64, l: f64, g: f64, k: f64) -> (f64, bool) {
    if g == 0.0 {
        return (((2.0 * (p - back)).max(0.) / l).sqrt(), false);
    }
    let a = (k - 1.0) / k;
    let eval = |r: f64| {
        let vg = g * r.powf(-1.0 / k);
        let v = l + vg;
        let e = l * (1.0 - r) - g * (a * r.ln()).exp_m1() / a;
        (2.0 * p * e / (v * v), 2.0 * e * vg - k * r * v * v)
    };
    let mut lo = back / p;
    let (flux2, derivative) = eval(lo);
    if derivative <= 0.0 {
        return (flux2.sqrt(), false);
    }
    let mut hi = 1.0;
    for _ in 0..26 {
        let r = (lo + hi) * 0.5;
        if eval(r).1 > 0.0 {
            lo = r
        } else {
            hi = r
        }
    }
    (eval((lo + hi) * 0.5).0.sqrt(), true)
}

impl Choke {
    /// Return upstream absolute pressure (Pa) and whether flow is critical.
    pub fn mixture_upstream(
        &self,
        fluid: &Fluid,
        q: Components,
        downstream: f64,
        k: f64,
    ) -> Result<(f64, bool), String> {
        self.validate()?;
        fluid.validate()?;
        q.check("choke inlet")?;
        exponent(k)?;
        if self.heat_capacity_ratio.is_some() {
            return Err("omit heat_capacity_ratio for mixture flow".into());
        }
        if !(fluid.min_pressure_pa..=fluid.max_pressure_pa).contains(&downstream) {
            return Err("choke outlet outside PVT range".into());
        }
        let m = mass(fluid.density_kg_m3, q)?;
        if m == 0.0 {
            return Ok((downstream, false));
        }
        let target = m / (self.area_m2 * self.opening_fraction * self.discharge_coefficient);
        positive("throat mass flux", target)?;
        let eval = |p: f64| -> Result<(f64, bool), String> {
            let [o, w, g] = local_rates(&fluid.pvt.partition(p, q)?)?;
            let (flux, critical) = capacity(p, downstream, (o + w) / m, g / m, k);
            if !flux.is_finite() {
                return Err("invalid mixture choke mass flux".into());
            }
            Ok((flux - target, critical))
        };
        let (mut lo, mut hi) = (downstream, fluid.max_pressure_pa);
        let (mut fl, mut fh) = (-target, eval(hi)?.0);
        if fh < 0.0 {
            return Err("mixture choke demand exceeds capacity in PVT range".into());
        }
        // Safeguarded false position with Illinois damping.
        let mut previous = None;
        for _ in 0..70 {
            let p = lo + (hi - lo) * (-fl / (fh - fl));
            let (f, critical) = eval(p)?;
            if f.abs() <= 1e-9 * target {
                return Ok((p, critical));
            }
            if f < 0.0 {
                lo = p;
                fl = f;
                if previous == Some(false) {
                    fh *= 0.5
                }
            } else {
                hi = p;
                fh = f;
                if previous == Some(true) {
                    fl *= 0.5
                }
            }
            previous = Some(f >= 0.0);
        }
        Err("mixture choke mass flux unresolved at pressure precision".into())
    }
}
