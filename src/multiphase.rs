//! Steady, constant-area tubing or flowline. Component fluxes
//! are fixed. Local equilibrium and holdup are recomputed along the path.
mod beggs;
mod closures;
use crate::{
    check_version,
    liquid::{self, Liquid, GRAVITY},
    positive,
    tank::{pvt::Pvt, Components, Phase},
    SCHEMA_VERSION,
};
pub use beggs::Pattern;
pub use closures::{HeatBalance, InclinedDrift, Thermal};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Fluid {
    pub pvt: Pvt,
    pub density_kg_m3: Components,
    pub min_pressure_pa: f64,
    pub max_pressure_pa: f64,
}

impl Fluid {
    pub fn validate(&self) -> Result<(), String> {
        for rho in self.density_kg_m3.values() {
            positive("standard density_kg_m3", rho)?;
        }
        self.pvt
            .validate(self.min_pressure_pa, self.max_pressure_pa)
    }

    fn check_pressure(&self, p: f64) -> Result<(), String> {
        if !(self.min_pressure_pa..=self.max_pressure_pa).contains(&p) {
            return Err(format!(
                "pipe pressure {p} Pa outside the fluid pressure interval"
            ));
        }
        Ok(())
    }
}

/// j_g = H_g (distribution * j + velocity_m_s), applied to gas + liquid only.
#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Drift {
    pub distribution: f64,
    pub velocity_m_s: f64,
}

#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Pipe {
    pub length_m: f64,
    /// Inlet depth minus outlet depth.
    pub rise_m: f64,
    pub diameter_m: f64,
    pub roughness_m: f64,
    pub segments: u32,
    /// Zero rates do not define a composition. This is the specified
    /// mean column density for that case only.
    pub static_density_kg_m3: f64,
    pub drift: Option<Drift>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub inclined_drift: Option<InclinedDrift>,
    /// Prescribed Darcy factor, e.g. for analytical verification. Omit
    /// to use Poiseuille, transition and Colebrook at local conditions.
    pub darcy_friction_factor: Option<f64>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MultiphaseLift {
    pub schema_version: u32,
    pub fluid: Fluid,
    pub pipe: Pipe,
    pub rate_sm3_s: Components,
    pub outlet_pressure_pa: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub thermal: Option<Thermal>,
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct PhaseValues {
    pub oil: f64,
    pub water: f64,
    pub gas: f64,
}

impl From<[f64; 3]> for PhaseValues {
    fn from([oil, water, gas]: [f64; 3]) -> Self {
        Self { oil, water, gas }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct Station {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pattern: Option<Pattern>,
    /// Measured along the pipe from the inlet.
    pub distance_m: f64,
    pub pressure_pa: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub temperature_k: Option<f64>,
    pub phase: Phase,
    pub rs: f64,
    pub rv: f64,
    pub local_rate_m3_s: PhaseValues,
    pub holdup: PhaseValues,
    pub velocity_m_s: PhaseValues,
    pub density_kg_m3: PhaseValues,
    pub mixture_density_kg_m3: f64,
    pub momentum_pa: f64,
    /// Local estimate of d(p+M)/dp at fixed component rates.
    pub subcritical_margin: f64,
    pub reynolds: f64,
    pub darcy_friction_factor: f64,
    pub friction_gradient_pa_m: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct Traverse {
    pub inlet_pressure_pa: f64,
    pub outlet_pressure_pa: f64,
    pub gravity_pa: f64,
    pub friction_pa: f64,
    pub acceleration_pa: f64,
    pub residual_pa: f64,
    pub max_segment_residual_pa: f64,
    pub mass_rate_kg_s: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub heat_balance: Option<HeatBalance>,
    /// Inlet first. Empty for a prescribed static column.
    pub profile: Vec<Station>,
}

impl MultiphaseLift {
    pub fn validate(&self) -> Result<(), String> {
        check_version(self.schema_version)?;
        self.pipe.validate()?;
        self.fluid.validate()?;
        self.fluid.check_pressure(self.outlet_pressure_pa)?;
        self.rate_sm3_s.check("rate_sm3_s")?;
        if let Some(thermal) = self.thermal {
            thermal.validate(self.rate_sm3_s)?;
        }
        Ok(())
    }

    pub fn run(&self) -> Result<Traverse, String> {
        check_version(self.schema_version)?;
        self.pipe.solve(
            &self.fluid,
            self.rate_sm3_s,
            self.outlet_pressure_pa,
            self.thermal,
        )
    }
}

impl Pipe {
    fn has_slip(&self) -> bool {
        match self.inclined_drift {
            // The bubbly rise term is projected onto the pipe axis.
            Some(InclinedDrift::Bubbly { distribution, .. }) => {
                distribution > 1.0 || self.rise_m > 0.0
            }
            Some(InclinedDrift::TaylorBubble { .. } | InclinedDrift::BeggsBrill { .. }) => true,
            None => self
                .drift
                .is_some_and(|d| d.distribution > 1.0 || d.velocity_m_s > 0.0),
        }
    }

    fn segment(&self) -> liquid::Pipe {
        liquid::Pipe {
            length_m: self.length_m / f64::from(self.segments),
            rise_m: self.rise_m / f64::from(self.segments),
            diameter_m: self.diameter_m,
            roughness_m: self.roughness_m,
        }
    }

    pub fn validate(&self) -> Result<(), String> {
        if !(1..=4096).contains(&self.segments) {
            return Err("multiphase pipe requires 1 to 4096 segments".into());
        }
        self.segment().validate()?;
        positive("pipe area", PI * self.diameter_m.powi(2) / 4.0)?;
        positive("static_density_kg_m3", self.static_density_kg_m3)?;
        if let Some(f) = self.darcy_friction_factor {
            if !f.is_finite() || f < 0.0 {
                return Err("Darcy friction factor must be finite and nonnegative".into());
            }
        }
        if let Some(model) = self.inclined_drift {
            model.validate(self)?;
        }
        if let Some(d) = self.drift {
            if !d.distribution.is_finite()
                || d.distribution < 1.0
                || !d.velocity_m_s.is_finite()
                || d.velocity_m_s < 0.0
            {
                return Err("drift needs finite distribution >= 1 and velocity_m_s >= 0".into());
            }
        }
        Ok(())
    }

    /// March against the direction of a nonnegative component stream. No
    /// inventory is retained. A failed pressure solve returns no partial path.
    pub fn traverse(
        &self,
        fluid: &Fluid,
        rate: Components,
        outlet_pressure_pa: f64,
    ) -> Result<Traverse, String> {
        self.solve(fluid, rate, outlet_pressure_pa, None)
    }

    /// Prescribe the stream temperature at the inlet and pressure at the outlet.
    pub fn traverse_thermal(
        &self,
        fluid: &Fluid,
        rate: Components,
        outlet_pressure_pa: f64,
        thermal: Thermal,
    ) -> Result<Traverse, String> {
        self.solve(fluid, rate, outlet_pressure_pa, Some(thermal))
    }

    fn solve(
        &self,
        fluid: &Fluid,
        rate: Components,
        outlet_pressure_pa: f64,
        thermal: Option<Thermal>,
    ) -> Result<Traverse, String> {
        self.validate()?;
        fluid.validate()?;
        fluid.check_pressure(outlet_pressure_pa)?;
        rate.check("rate_sm3_s")?;
        if let Some(model) = thermal {
            model.validate(rate)?;
        }
        if rate == Components::default() {
            let head = self.static_density_kg_m3 * GRAVITY * self.rise_m;
            let inlet_pressure_pa = outlet_pressure_pa + head;
            fluid.check_pressure(inlet_pressure_pa)?;
            return Ok(Traverse {
                inlet_pressure_pa,
                outlet_pressure_pa,
                gravity_pa: head,
                friction_pa: 0.0,
                acceleration_pa: 0.0,
                residual_pa: inlet_pressure_pa - outlet_pressure_pa - head,
                max_segment_residual_pa: 0.0,
                mass_rate_kg_s: 0.0,
                heat_balance: None,
                profile: vec![],
            });
        }
        let mass: f64 = rate
            .values()
            .iter()
            .zip(fluid.density_kg_m3.values())
            .map(|(q, rho)| q * rho)
            .sum();
        positive("mass rate", mass)?;
        let path = Path {
            pipe: self,
            fluid,
            rate,
            mass,
            heat: thermal.map(|model| model.profile(self, mass)).transpose()?,
            segment: self.segment(),
            area: PI * self.diameter_m.powi(2) / 4.0,
        };
        path.march(outlet_pressure_pa)
    }
}

/// State at fixed pressure. Friction uses no-slip volume fractions while
/// the gravity and momentum terms use the chosen in-place holdups.
struct Local {
    pattern: Option<Pattern>,
    wall_multiplier: f64,
    p: f64,
    distance: f64,
    phase: Phase,
    rs: f64,
    rv: f64,
    rate: [f64; 3],
    rho: [f64; 3],
    holdup: [f64; 3],
    velocity: [f64; 3],
    in_place: f64,
    momentum: f64,
    bulk: Liquid,
    volume: f64,
}

struct Path<'a> {
    pipe: &'a Pipe,
    segment: liquid::Pipe,
    fluid: &'a Fluid,
    rate: Components,
    mass: f64,
    area: f64,
    heat: Option<closures::HeatProfile>,
}

struct Segment {
    upstream: Station,
    gravity: f64,
    friction: f64,
    residual: f64,
}

impl Path<'_> {
    fn local(&self, p: f64, distance: f64) -> Result<Local, String> {
        self.fluid.check_pressure(p)?;
        let split = self.fluid.pvt.partition(p, self.rate)?;
        let (rs, rv) = (split.rs, split.rv);
        let mut b = split.props.inv_b;
        let mut bm = split.props.inv_b_mu;
        if let Some(heat) = self.heat {
            heat.thermal
                .correct(heat.temperature(distance), &mut b, &mut bm)?;
        }
        let standard = self.fluid.density_kg_m3;
        let rho = [
            b[0] * (standard.oil + rs * standard.gas),
            b[1] * standard.water,
            b[2] * (standard.gas + rv * standard.oil),
        ];
        for density in rho {
            positive("phase density", density)?;
        }
        let rates = split.principal.values();
        let rate: [f64; 3] = std::array::from_fn(|i| rates[i] / b[i]);
        let volume = rate.iter().sum::<f64>();
        positive("pipe volume rate", volume)?;
        let speed = volume / self.area;
        positive("mixture velocity", speed)?;
        let (mut ul, mut ug) = (speed, speed);
        let liquid = rate[0] + rate[1];
        let mut pattern = None;
        let mut wall_multiplier = 1.;
        if liquid > 0.0 && rate[2] > 0.0 {
            if let Some(InclinedDrift::BeggsBrill {
                surface_tension_n_m,
            }) = self.pipe.inclined_drift
            {
                let rho_l = (rate[0] * rho[0] + rate[1] * rho[1]) / liquid;
                let (regime, hl, f) = beggs::closure(
                    self.pipe,
                    speed,
                    liquid / volume,
                    rho_l,
                    surface_tension_n_m,
                )?;
                pattern = Some(regime);
                wall_multiplier = f;
                ul = liquid / self.area / hl;
                ug = rate[2] / self.area / (1. - hl);
            } else {
                let drift = if let Some(model) = self.pipe.inclined_drift {
                    let liquid_density = (rate[0] / liquid) * rho[0] + (rate[1] / liquid) * rho[1];
                    Some(model.drift(self.pipe, speed, liquid_density, rho[2])?)
                } else {
                    self.pipe.drift
                };
                if let Some(d) = drift {
                    ug = d.distribution * speed + d.velocity_m_s;
                    // Evaluate 1-Hg without cancellation near the pure gas limit.
                    let hl =
                        (liquid / self.area + (d.distribution - 1.0) * speed + d.velocity_m_s) / ug;
                    ul = (liquid / self.area) / hl;
                    positive("drift gas velocity", ug)?;
                    positive("drift liquid velocity", ul)?;
                }
            }
        }
        let velocity = std::array::from_fn(|i| if rate[i] == 0.0 { 0.0 } else { [ul, ul, ug][i] });
        let holdup: [f64; 3] = std::array::from_fn(|i| {
            if rate[i] == 0.0 {
                0.0
            } else {
                rate[i] / self.area / velocity[i]
            }
        });
        if (holdup.iter().sum::<f64>() - 1.0).abs() > 1e-12
            || holdup
                .iter()
                .any(|&h| !h.is_finite() || !(0.0..=1.0).contains(&h))
        {
            return Err("inadmissible phase holdup".into());
        }
        let mut in_place = 0.0;
        let mut momentum = 0.0;
        let mut viscosity = 0.0;
        for k in 0..3 {
            in_place += holdup[k] * rho[k];
            momentum += rho[k] * (rate[k] / self.area) * velocity[k];
            viscosity += (rate[k] / volume) * (b[k] / bm[k]);
        }
        positive("holdup-weighted density", in_place)?;
        if !momentum.is_finite() {
            return Err("nonfinite momentum flux".into());
        }
        let bulk = Liquid {
            density_kg_m3: self.mass / volume,
            viscosity_pa_s: viscosity,
        };
        bulk.validate()?;
        Ok(Local {
            pattern,
            wall_multiplier,
            p,
            distance,
            phase: split.phase,
            rs,
            rv,
            rate,
            rho,
            holdup,
            velocity,
            in_place,
            momentum,
            bulk,
            volume,
        })
    }

    fn wall(&self, loc: &Local) -> Result<(f64, f64, f64), String> {
        if let Some(f) = self.pipe.darcy_friction_factor {
            let j = loc.volume / self.area;
            let reynolds =
                loc.bulk.density_kg_m3 * j * self.pipe.diameter_m / loc.bulk.viscosity_pa_s;
            let dp = 0.5 * f * loc.bulk.density_kg_m3 * j * j * self.segment.length_m
                / self.pipe.diameter_m;
            if !dp.is_finite() || !reynolds.is_finite() {
                return Err("nonfinite prescribed pipe friction".into());
            }
            return Ok((dp, reynolds, f));
        }
        // Use the existing single-liquid kernel without applying head twice.
        let loss = liquid::Lift {
            schema_version: SCHEMA_VERSION,
            pipe: liquid::Pipe {
                rise_m: 0.0,
                ..self.segment
            },
            rate_m3_s: loc.volume,
            liquid: loc.bulk,
            outlet_pressure_pa: loc.p,
        }
        .run()?;
        Ok((
            loss.friction_pa * loc.wall_multiplier,
            loss.reynolds,
            loss.darcy_friction_factor.ok_or("unresolved pipe flow")? * loc.wall_multiplier,
        ))
    }

    // Estimate both one-sided slopes at knots. The subcritical branch must
    // allow inversion of p+M at fixed rates. Never floor a singular slope.
    fn margin(&self, loc: &Local) -> Result<f64, String> {
        let p = loc.p;
        let h = 1e-6 * p;
        let mut margin = f64::INFINITY;
        for q in [
            (p - h).max(self.fluid.min_pressure_pa),
            (p + h).min(self.fluid.max_pressure_pa),
        ] {
            if (q - p).abs() < 1e-9 * p {
                continue;
            }
            let neighbor = self.local(q, loc.distance)?;
            let slope = 1.0 + (neighbor.momentum - loc.momentum) / (q - p);
            margin = margin.min(slope);
        }
        if !margin.is_finite() || margin <= 1e-5 {
            return Err(format!(
                "no resolved subcritical branch at {p} Pa (d(p+M)/dp = {margin})"
            ));
        }
        Ok(margin)
    }

    fn station(&self, loc: Local) -> Result<Station, String> {
        let subcritical_margin = self.margin(&loc)?;
        let (friction, reynolds, darcy_friction_factor) = self.wall(&loc)?;
        let friction_gradient_pa_m = friction / self.segment.length_m;
        if !friction_gradient_pa_m.is_finite() {
            return Err("nonfinite wall pressure gradient".into());
        }
        Ok(Station {
            pattern: loc.pattern,
            distance_m: loc.distance,
            pressure_pa: loc.p,
            temperature_k: self.heat.map(|heat| heat.temperature(loc.distance)),
            phase: loc.phase,
            rs: loc.rs,
            rv: loc.rv,
            local_rate_m3_s: loc.rate.into(),
            holdup: loc.holdup.into(),
            velocity_m_s: loc.velocity.into(),
            density_kg_m3: loc.rho.into(),
            mixture_density_kg_m3: loc.in_place,
            momentum_pa: loc.momentum,
            subcritical_margin,
            reynolds,
            darcy_friction_factor,
            friction_gradient_pa_m,
        })
    }

    fn step(&self, out: &Station, distance: f64) -> Result<Segment, String> {
        let po = out.pressure_pa;
        let center = distance + 0.5 * (out.distance_m - distance);
        // The residual at zero pressure increment must include thermal
        // acceleration. Cooling can reverse the sign even in horizontal flow.
        let head = if self.heat.is_some() {
            let inlet = self.local(po, distance)?;
            let midpoint = self.local(po, center)?;
            (out.momentum_pa - inlet.momentum)
                + midpoint.in_place * GRAVITY * self.segment.rise_m
                + self.wall(&midpoint)?.0
        } else {
            out.mixture_density_kg_m3 * GRAVITY * self.segment.rise_m
                + out.friction_gradient_pa_m * self.segment.length_m
        };
        let sign = if head < 0.0 { -1.0 } else { 1.0 };
        let space = if sign > 0.0 {
            self.fluid.max_pressure_pa - po
        } else {
            po - self.fluid.min_pressure_pa
        };
        // Seek the root contiguous with zero length. A signed pressure
        // increment keeps the same algorithm valid on descending pipes.
        let mut left = 0.0;
        let mut right = space;
        let (mut x0, mut y0) = (0.0, -head.abs());
        let mut x = head.abs().min(space);
        for _ in 0..60 {
            let p = (po + sign * x).clamp(self.fluid.min_pressure_pa, self.fluid.max_pressure_pa);
            let inlet = self.local(p, distance)?;
            let midpoint = self.local(po + 0.5 * (p - po), center)?;
            let gravity = midpoint.in_place * GRAVITY * self.segment.rise_m;
            let friction = self.wall(&midpoint)?.0;
            let residual = (p - po) - (out.momentum_pa - inlet.momentum) - gravity - friction;
            if residual.abs() <= 1e-9 + 16.0 * f64::EPSILON * p.max(po) {
                // A fixed nonzero drift leaves finite liquid holdup as j_l
                // tends to zero. Its pure-gas continuation would jump.
                if self.pipe.has_slip() {
                    let gas_only = out.local_rate_m3_s.oil + out.local_rate_m3_s.water == 0.0;
                    if [&inlet, &midpoint]
                        .iter()
                        .any(|s| (s.rate[0] + s.rate[1] == 0.0) != gas_only)
                    {
                        return Err("drift is discontinuous at liquid disappearance".into());
                    }
                }
                self.margin(&midpoint)?;
                return Ok(Segment {
                    upstream: self.station(inlet)?,
                    gravity,
                    friction,
                    residual,
                });
            }
            let y = sign * residual;
            if y < 0.0 {
                if x >= right {
                    return Err(format!(
                        "no pressure root inside the fluid pressure interval from {po} Pa"
                    ));
                }
                left = x;
            } else {
                right = x;
            }
            // A secant in the latest two points, safeguarded by the current
            // sign bounds. Unbracketed steps can expand to the PVT endpoint.
            let dx = -y * (x - x0) / (y - y0);
            let mut proposed = x + dx;
            if y < 0.0 && right == space {
                if proposed <= left || !proposed.is_finite() {
                    proposed = 2.0 * x;
                }
                proposed = proposed.min(space);
            }
            if proposed <= left || proposed > right || proposed == x || !proposed.is_finite() {
                proposed = left + 0.5 * (right - left);
            }
            (x0, y0) = (x, y);
            x = proposed;
        }
        Err(format!(
            "segment did not converge from {po} Pa, refine the traverse"
        ))
    }

    fn march(&self, outlet_pressure_pa: f64) -> Result<Traverse, String> {
        let outlet = self.station(self.local(outlet_pressure_pa, self.pipe.length_m)?)?;
        let mut profile = Vec::with_capacity(self.pipe.segments as usize + 1);
        let mut gravity_pa = 0.0;
        let mut friction_pa = 0.0;
        let mut max_segment_residual_pa: f64 = 0.0;
        let outlet_momentum = outlet.momentum_pa;
        let mut current = outlet;
        for i in (0..self.pipe.segments).rev() {
            let step = self
                .step(&current, f64::from(i) * self.segment.length_m)
                .map_err(|e| format!("pipe segment {}: {e}", i + 1))?;
            gravity_pa += step.gravity;
            friction_pa += step.friction;
            max_segment_residual_pa = max_segment_residual_pa.max(step.residual.abs());
            profile.push(current);
            current = step.upstream;
        }
        let inlet_pressure_pa = current.pressure_pa;
        let acceleration_pa = outlet_momentum - current.momentum_pa;
        let residual_pa =
            (inlet_pressure_pa - outlet_pressure_pa) - gravity_pa - friction_pa - acceleration_pa;
        if !residual_pa.is_finite() {
            return Err("nonfinite total pressure balance".into());
        }
        profile.push(current);
        profile.reverse();
        Ok(Traverse {
            inlet_pressure_pa,
            outlet_pressure_pa,
            gravity_pa,
            friction_pa,
            acceleration_pa,
            residual_pa,
            max_segment_residual_pa,
            mass_rate_kg_s: self.mass,
            heat_balance: self.heat.map(|heat| heat.balance),
            profile,
        })
    }
}
