//! Metric three-phase equilibration of corner-point cells.
//! Pressures are absolute bar, lengths are metres and volumes are cubic metres.

use super::{Cell, Grid, Input};
use crate::fluid::{c, Fluid};
mod pressure;
pub(super) mod tables;
use pressure::Profile;
use tables::{sample, Tables};

/// A cell at day zero. Oil and gas volumes are split by where each component
/// resides. Add liquid and vaporized oil, and free and dissolved gas, for totals.
#[derive(Debug, Clone, Copy)]
pub struct State {
    pub pressure: f64,
    /// Reservoir volume including the ROCK multiplier at day zero.
    pub pore_volume: f64,
    pub water_pressure: f64,
    /// Multiplier on the local endpoint-scaled SWOF capillary pressure.
    pub pcow_scale: f64,
    /// Scaled maximum oil-water capillary pressure (PPCW) in bar.
    pub pcow_max: f64,
    pub sw: f64,
    pub sg: f64,
    pub rs: f64,
    pub rv: f64,
    pub oil: f64,
    pub vaporized_oil: f64,
    pub water: f64,
    pub free_gas: f64,
    pub dissolved_gas: f64,
}

// Saturated oil follows the bubble-point curve.
fn inverse_oil(f: &Fluid, p: f64, rs: f64) -> f64 {
    if rs >= f.sat_rs(c(p)).0 {
        return f.oil_pvt(c(p), c(rs))[0].0;
    }
    super::properties::undersaturated_oil(f, c(p), c(rs))[0].0
}

struct Column<'a> {
    fluid: &'a Fluid,
    rsvd: &'a [Vec<f64>],
    contact: f64,
    rv_max: f64,
    oil: Profile,
    water: Profile,
    gas: Profile,
}

impl<'a> Column<'a> {
    fn new(
        t: &'a Tables,
        region: usize,
        pvt: usize,
        range: [f64; 2],
        steps: usize,
    ) -> Result<Self, String> {
        let f = &t.pvt[pvt];
        let r = &t.equil[region];
        let rsvd = &t.rsvd[region];
        let (datum, datum_p, woc, pcow, contact, pcgo) = (r[0], r[1], r[2], r[3], r[4], r[5]);
        let [ro, rw, rg] = f.rho;
        let oil = Profile::new(datum, datum_p, range, steps, |z, p| {
            let rs = sample(rsvd, z, 1).min(f.sat_rs(c(p)).0);
            inverse_oil(f, p, rs) * (ro + rs * rg)
        })?;
        let water = Profile::new(woc, oil.at(woc) - pcow, range, steps, |_, p| {
            f.water_pvt(c(p))[0].0 * rw
        })?;
        let pg = oil.at(contact) + pcgo;
        let rv_max = f.sat_rv(c(pg)).0;
        let gas = Profile::new(contact, pg, range, steps, |_, p| {
            let rv = f.sat_rv(c(p)).0.min(rv_max);
            f.gas_pvt(c(p), c(rv))[0].0 * (rg + rv * ro)
        })?;
        Ok(Self {
            fluid: f,
            rsvd,
            contact,
            rv_max,
            oil,
            water,
            gas,
        })
    }

    fn state(
        &self,
        cell: &Cell,
        swl: f64,
        sw_init: f64,
        swof: &[Vec<f64>],
    ) -> Result<State, String> {
        let z = cell.depth;
        let pw = self.water.at(z);
        let cap = z < self.contact;
        let mut pressure = if cap { self.gas.at(z) } else { self.oil.at(z) };
        // With zero gas-oil capillary pressure, a gas cap and an
        // overlapping water transition leave no liquid oil at this depth.
        let (sw, pcow_scale) = water_contact(swof, swl, sw_init, pressure - pw);
        let pcow_max = pcow_scale * swof[0][3];
        let sg = if cap { 1. - sw } else { 0. };
        let so = 1. - sw - sg;
        let pcow = pcow_scale * scaled_pc(swof, swl, sw);
        if sw >= 1. - 1e-6 {
            pressure = pw + pcow;
        }
        let water_pressure = pressure - pcow;

        let f = self.fluid;
        let rs_sat = f.sat_rs(c(pressure)).0;
        let rv_sat = f.sat_rv(c(pressure)).0;
        let rs = if sg > 0. {
            rs_sat
        } else {
            rs_sat.min(sample(self.rsvd, z, 1))
        };
        let rv = if so > 0. {
            rv_sat
        } else {
            rv_sat.min(self.rv_max)
        };
        // The static grid reports reference PV. Fluid inventory is based
        // on the pressure-adjusted volume at the initial oil pressure.
        let dp = (pressure - f.rock[0]) * f.rock[1];
        let pv = cell.pv * (1. + dp * (1. + 0.5 * dp));
        let oil = pv * so * inverse_oil(f, pressure, rs);
        let water = pv * sw * f.water_pvt(c(water_pressure))[0].0;
        let free_gas = pv * sg * f.gas_pvt(c(pressure), c(rv))[0].0;
        let dissolved_gas = oil * rs;
        let vaporized_oil = free_gas * rv;
        if pressure <= 0.
            || water_pressure <= 0.
            || rs * rv >= 1.
            || ![
                pressure,
                water_pressure,
                pcow_scale,
                pcow_max,
                pv,
                sw,
                sg,
                rs,
                rv,
                oil,
                vaporized_oil,
                water,
                free_gas,
                dissolved_gas,
            ]
            .iter()
            .all(|&v| v.is_finite() && v >= 0.)
        {
            return Err(format!(
                "invalid initial state in global block {}",
                cell.global + 1
            ));
        }
        Ok(State {
            pressure,
            pore_volume: pv,
            water_pressure,
            pcow_scale,
            pcow_max,
            sw,
            sg,
            rs,
            rv,
            oil,
            vaporized_oil,
            water,
            free_gas,
            dissolved_gas,
        })
    }
}

fn scaled_pc(curve: &[Vec<f64>], swl: f64, sw: f64) -> f64 {
    let start = curve[0][0];
    let end = curve.last().unwrap()[0];
    sample(curve, start + (end - start) * (sw - swl) / (1. - swl), 3)
}

// Positive oil-minus-water pressure rescales Pcow to match SWATINIT.
// Below the water contact, or if scaling is undefined, invert the
// unscaled curve with endpoint clipping.
fn water_contact(curve: &[Vec<f64>], swl: f64, sw_init: f64, delta: f64) -> (f64, f64) {
    let sw = sw_init.max(swl);
    let base = scaled_pc(curve, swl, sw);
    if delta > 0. && base > 1e-11 {
        return (sw, delta / base);
    }
    if delta <= curve.last().unwrap()[3] {
        return (1., 1.);
    }
    if delta >= curve[0][3] {
        return (swl, 1.);
    }
    let i = curve.partition_point(|row| row[3] > delta);
    let (a, b) = (&curve[i - 1], &curve[i]);
    let x = a[0] + (delta - a[3]) / (b[3] - a[3]) * (b[0] - a[0]);
    let first = curve[0][0];
    let end = curve.last().unwrap()[0];
    (swl + (1. - swl) * (x - first) / (end - first), 1.)
}

fn index(x: f64, len: usize, name: &str) -> Result<usize, String> {
    if x.fract() != 0. || x < 1. || x > len as f64 {
        return Err(format!("invalid {name} value {x}, expected 1..={len}"));
    }
    Ok(x as usize - 1)
}

/// Initialize a wet-gas and live-oil model in active-cell order. Requires
/// depth-varying solution gas, a sharp gas contact, and SWATINIT scaling.
pub fn initialize(input: &Input, grid: &Grid) -> Result<Vec<State>, String> {
    for key in ["METRIC", "DISGAS", "VAPOIL", "OIL", "WATER", "GAS"] {
        input.records(key)?;
    }
    let t = Tables::read(input)?;
    let steps = match input
        .keywords
        .get("EQLDIMS")
        .and_then(|v| v.first())
        .and_then(|v| v.get(1))
        .map(String::as_str)
    {
        None | Some("*") => 2000,
        Some(v) => v
            .parse::<usize>()
            .ok()
            .filter(|n| (1..=100_000).contains(n))
            .ok_or("invalid EQLDIMS depth node count")?,
    };
    let field = |name| {
        let v = input.field(name)?;
        if v.len() != grid.local.len() {
            return Err(format!("unexpected {name} array length"));
        }
        Ok(v)
    };
    let regions = field("EQLNUM")?;
    let pvt = field("PVTNUM")?;
    let sat = field("SATNUM")?;
    let sw_init = field("SWATINIT")?;
    let swl = field("SWL")?;
    let swu = field("SWU")?;
    let sgl = field("SGL")?;
    let sgu = field("SGU")?;
    let mut ranges: Vec<_> = t.equil.iter().map(|r| [r[4], r[2]]).collect();
    let mut fluids = vec![None; t.equil.len()];
    let mut selection = Vec::with_capacity(grid.cells.len());
    for cell in &grid.cells {
        let i = cell.global;
        if i >= regions.len() {
            return Err("invalid logical block index".into());
        }
        let r = index(regions[i], t.equil.len(), "EQLNUM")?;
        let j = index(pvt[i], t.pvt.len(), "PVTNUM")?;
        let s = index(sat[i], t.swof.len(), "SATNUM")?;
        if fluids[r].replace(j).is_some_and(|k| k != j) {
            return Err(format!(
                "mixed PVT regions in equilibration region {}",
                r + 1
            ));
        }
        if !(0.0..1.).contains(&swl[i])
            || swu[i] != 1.
            || sgl[i] != 0.
            || !sgu[i].is_finite()
            || (sgu[i] - (1. - swl[i])).abs() > 1e-9
            || !(0.0..=1.).contains(&sw_init[i])
        {
            return Err(format!(
                "invalid SWATINIT or incompatible saturation endpoints in block {}",
                i + 1
            ));
        }
        for point in cell.corners {
            ranges[r][0] = ranges[r][0].min(point[2]);
            ranges[r][1] = ranges[r][1].max(point[2]);
        }
        selection.push((r, s));
    }
    let columns = fluids
        .iter()
        .enumerate()
        .map(|(r, pvt)| {
            pvt.map(|j| Column::new(&t, r, j, ranges[r], steps))
                .transpose()
        })
        .collect::<Result<Vec<_>, _>>()?;
    grid.cells
        .iter()
        .zip(selection)
        .map(|(cell, (r, s))| {
            let i = cell.global;
            columns[r]
                .as_ref()
                .unwrap()
                .state(cell, swl[i], sw_init[i], &t.swof[s])
        })
        .collect()
}

#[cfg(test)]
pub(super) mod tests;
