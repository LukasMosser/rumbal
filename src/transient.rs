//! Isothermal finite-volume linepack with equilibrium phase partition,
//! mixed cell discharge and quasi-steady momentum. Positive flow only.
use crate::{
    gathering::local_rates,
    multiphase::{Fluid, Pipe},
    positive,
    tank::Components,
};
use std::f64::consts::PI;

/// Cells are ordered from inlet to outlet. Each carries three standard
/// component amounts, irrespective of the local number of phases.
#[derive(Clone, Debug)]
pub struct Line {
    pipe: Pipe,
    cell_volume: f64,
    inventory: Vec<Components>,
    pressure: Vec<f64>,
}

#[derive(Debug)]
pub struct Advance {
    pub next: Line,
    pub inlet_pressure_pa: f64,
    pub discharge_sm3_s: Components,
    pub balance_error_sm3: Components,
    pub iterations: usize,
    pub pressure_residual_pa: f64,
}

fn volume(fluid: &Fluid, pressure: f64, u: Components) -> Result<f64, String> {
    if !(fluid.min_pressure_pa..=fluid.max_pressure_pa).contains(&pressure) {
        return Err("pressure outside PVT interval".into());
    }
    let v = local_rates(&fluid.pvt.partition(pressure, u)?)?
        .iter()
        .sum();
    positive("fluid volume", v)?;
    Ok(v)
}
impl Line {
    /// A horizontal, initially static line filled to its geometric volume.
    /// Only the ratios of the three feed components are significant here.
    pub fn filled(
        pipe: Pipe,
        fluid: &Fluid,
        pressure_pa: f64,
        mixture: Components,
    ) -> Result<Self, String> {
        pipe.validate()?;
        fluid.validate()?;
        if pipe.rise_m != 0. {
            return Err("initialization requires a horizontal pipe".into());
        }
        let count = pipe.segments as usize;
        let cell_volume = PI * pipe.diameter_m.powi(2) * pipe.length_m / (4. * count as f64);
        positive("cell volume", cell_volume)?;
        let initial = mixture * (cell_volume / volume(fluid, pressure_pa, mixture)?);
        initial.check("initial inventory")?;
        Ok(Self {
            pipe,
            cell_volume,
            inventory: vec![initial; count],
            pressure: vec![pressure_pa; count],
        })
    }
    pub fn cells_sm3(&self) -> &[Components] {
        &self.inventory
    }
    pub fn pressures_pa(&self) -> &[f64] {
        &self.pressure
    }
    pub fn total_sm3(&self) -> Components {
        self.inventory
            .iter()
            .copied()
            .fold(Components::default(), |a, b| a + b)
    }
    /// Given inlet component rates and downstream pressure, advance without
    /// changing the accepted state. Supply the same fluid used to fill the line.
    pub fn step(
        &self,
        fluid: &Fluid,
        dt_s: f64,
        inlet_sm3_s: Components,
        outlet_pa: f64,
    ) -> Result<Advance, String> {
        positive("duration", dt_s)?;
        fluid.validate()?;
        inlet_sm3_s.check("inlet rate")?;
        if !(fluid.min_pressure_pa..=fluid.max_pressure_pa).contains(&outlet_pa) {
            return Err("outlet pressure outside PVT interval".into());
        }
        let n = self.pressure.len();
        let dx = Pipe {
            segments: 1,
            length_m: self.pipe.length_m / n as f64,
            ..self.pipe
        };
        let mut next = self.clone();
        let mut face = vec![Components::default(); n];
        // Forward component balance and reverse momentum traversal. Always
        // re-evaluate from the same old inventory, including on retries.
        for iterations in 1..=40 {
            let mut flux = inlet_sm3_s;
            let mut short = false;
            for (i, q) in face.iter_mut().enumerate() {
                let supply = self.inventory[i] + flux * dt_s;
                let v = volume(fluid, next.pressure[i], supply)?;
                let keep = self.cell_volume / v;
                short |= keep > 1. + 1e-10;
                let fraction = keep.min(1.);
                next.inventory[i] = supply * fraction;
                flux = supply * ((1. - fraction) / dt_s);
                flux.check("discharge")?;
                *q = flux;
            }
            let mut p = outlet_pa;
            let mut residual = 0_f64;
            for (i, &q) in face.iter().enumerate().rev() {
                let up = dx.traverse(fluid, q, p)?.inlet_pressure_pa;
                let mean = 0.5 * (up + p);
                residual = residual.max((mean - next.pressure[i]).abs());
                next.pressure[i] = mean;
                p = up;
            }
            if residual < 1e-4 {
                if short {
                    return Err("filling this line would require reverse flow".into());
                }
                let balance_error_sm3 =
                    next.total_sm3() - self.total_sm3() + (flux - inlet_sm3_s) * dt_s;
                if balance_error_sm3.values().iter().any(|v| !v.is_finite()) {
                    return Err("invalid component balance".into());
                }
                return Ok(Advance {
                    next,
                    inlet_pressure_pa: p,
                    discharge_sm3_s: flux,
                    balance_error_sm3,
                    iterations,
                    pressure_residual_pa: residual,
                });
            }
        }
        Err("line pressure iteration did not converge, reduce the interval".into())
    }
}
