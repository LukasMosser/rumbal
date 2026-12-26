//! Fully implicit live-oil/wet-gas properties in METRIC units.
//! Differentiation variables are oil pressure (bar), Sw, and Sg, Rs or Rv.
//! Only accepted states update saturation extrema and scanning curves.
use super::{
    equil::{tables::Tables, State as Initial},
    Grid, Input,
};
use crate::fluid::{c, Fluid, Hydrocarbon, Props, State, D};
use crate::linear::V;
#[cfg(any(feature = "cuda", test))]
mod pack;
mod scaling;
use scaling::{Curves, Scaling};
#[cfg(test)]
mod tests;

pub(crate) fn primary(s: &Initial) -> State {
    // Ratios cannot serve as primary variables without any hydrocarbons.
    // Retain the Sg column in water-only cells so the Jacobian has full rank.
    let (phase, x) = if s.sw >= 1. {
        (Hydrocarbon::Both, 0.)
    } else if s.sg <= 0. {
        (Hydrocarbon::Oil, s.rs)
    } else if 1. - s.sw - s.sg <= 0. {
        (Hydrocarbon::Gas, s.rv)
    } else {
        (Hydrocarbon::Both, s.sg)
    };
    State {
        p: s.pressure,
        sw: s.sw,
        x,
        phase,
    }
}

// VAPPARS modifies the saturation limit as the oil phase recedes from
// its largest accepted saturation. The exponent on Rv comes first.
fn limit(value: D, so: D, maximum: f64, exponent: f64) -> D {
    if exponent <= 0. || maximum <= 0.01 || so.0 >= maximum {
        return value;
    }
    let oil = so.0.max(0.001);
    let scale = (oil / maximum).powf(exponent);
    if scale <= 0.001 {
        return value * 0.001;
    }
    if so.0 <= 0.001 {
        return value * scale;
    }
    value * D(scale, so.1 * (exponent * scale / oil))
}

// Flow 2024.10 uses a common absolute pressure on adjacent undersaturated
// PVTO branches. Return (1/B, 1/(mu B)) in both static and dynamic models.
pub(super) fn undersaturated_oil(f: &Fluid, p: D, rs: D) -> [D; 2] {
    let i = f
        .oil
        .partition_point(|r| r.rs <= rs.0)
        .clamp(1, f.oil.len() - 1);
    let a = &f.oil[i - 1];
    let b = &f.oil[i];
    let t = (rs - c(a.rs)) * (1. / (b.rs - a.rs));
    let lo = a.pvt.eval(p - c(a.pb), false);
    let hi = b.pvt.eval(p - c(b.pb), false);
    [lo[0] + t * (hi[0] - lo[0]), lo[1] + t * (hi[1] - lo[1])]
}

struct CellLaw {
    pvt: usize,
    scaling: Scaling,
    max_oil: f64,
    max_gas: f64,
}

pub(crate) struct Properties {
    fluids: Vec<Fluid>,
    curves: Vec<Curves>,
    laws: Vec<CellLaw>,
    vappars: [f64; 2],
}

impl Properties {
    pub(crate) fn new(
        input: &Input,
        grid: &Grid,
        initial: &[Initial],
        vappars: [f64; 2],
    ) -> Result<Self, String> {
        if initial.len() != grid.cells.len() || vappars.iter().any(|v| !v.is_finite() || *v < 0.) {
            return Err("invalid initial state count or VAPPARS".into());
        }
        let hysteresis = scaling::options(input)?;
        let t = Tables::read(input)?;
        let curves = t
            .swof
            .iter()
            .zip(&t.sgof)
            .map(|(ow, go)| Curves::new(ow, go))
            .collect::<Result<Vec<_>, _>>()?;
        let pvt = input.field("PVTNUM")?;
        let mut laws = Vec::with_capacity(initial.len());
        for (cell, s) in grid.cells.iter().zip(initial) {
            let g = cell.global;
            let number = *pvt.get(g).ok_or("missing PVTNUM")?;
            if number.fract() != 0. || number < 1. || number > t.pvt.len() as f64 {
                return Err(format!("invalid PVTNUM in block {}", g + 1));
            }
            let mut scaling = Scaling::new(input, g, &curves, s.pcow_scale, hysteresis)?;
            let max_oil = (1. - s.sw - s.sg).max(0.);
            scaling.reverse(&curves, max_oil, s.sg);
            laws.push(CellLaw {
                pvt: number as usize - 1,
                scaling,
                max_oil,
                max_gas: s.sg,
            });
        }
        Ok(Self {
            fluids: t.pvt,
            curves,
            laws,
            vappars,
        })
    }
    pub(crate) fn pvt(&self, i: usize) -> &Fluid {
        &self.fluids[self.laws[i].pvt]
    }

    pub(crate) fn pv_mult(&self, i: usize, p: f64) -> f64 {
        let [reference, compressibility] = self.pvt(i).rock;
        let dp = (p - reference) * compressibility;
        1. + dp * (1. + 0.5 * dp)
    }
    pub(crate) fn rs_sat(&self, i: usize, p: f64, so: f64) -> f64 {
        limit(
            self.pvt(i).sat_rs(c(p)),
            c(so),
            self.laws[i].max_oil,
            self.vappars[1],
        )
        .0
    }
    pub(crate) fn rv_sat(&self, i: usize, p: f64, so: f64) -> f64 {
        limit(
            self.pvt(i).sat_rv(c(p)),
            c(so),
            self.laws[i].max_oil,
            self.vappars[0],
        )
        .0
    }
    pub(crate) fn accept(&mut self, i: usize, s: State) {
        let law = &mut self.laws[i];
        let sg = s.sg();
        let so = 1. - s.sw - sg;
        if sg > law.max_gas || so > law.max_oil {
            law.max_oil = law.max_oil.max(so.min(1.));
            law.max_gas = law.max_gas.max(sg);
            law.scaling.reverse(&self.curves, law.max_oil, law.max_gas);
        }
    }

    pub(crate) fn eval(&self, i: usize, s: State) -> Props {
        let law = &self.laws[i];
        let f = &self.fluids[law.pvt];
        let p = D(s.p, V([1., 0., 0.]));
        let sw = D(s.sw, V([0., 1., 0.]));
        let x = D(s.x, V([0., 0., 1.]));
        let sg = match s.phase {
            Hydrocarbon::Oil => c(0.),
            Hydrocarbon::Gas => c(1.) - sw,
            Hydrocarbon::Both => x,
        };
        let so = c(1.) - sw - sg;
        let sat_rs = f.sat_rs(p);
        let sat_rv = f.sat_rv(p);
        let rs = match s.phase {
            Hydrocarbon::Oil => x,
            _ => limit(sat_rs, so, law.max_oil, self.vappars[1]),
        };
        let rv = match s.phase {
            Hydrocarbon::Gas => x,
            _ => limit(sat_rv, so, law.max_oil, self.vappars[0]),
        };
        let [bo, mo] = if s.phase != Hydrocarbon::Oil && rs.0 >= sat_rs.0 * (1. - 1e-10) {
            f.oil_pvt(p, sat_rs)
        } else {
            undersaturated_oil(f, p, rs)
        };
        let [bg, mg] = f.gas_pvt(p, rv);
        let [kro, krw, krg, pcow] =
            law.scaling
                .eval(&self.curves, sw, sg, law.max_oil, law.max_gas);
        let pw = p - pcow;
        let [bw, mw] = f.water_pvt(pw);
        let dp = (p - c(f.rock[0])) * f.rock[1];
        let pv = c(1.) + dp * (c(1.) + dp * 0.5);
        let oil = pv * so * bo;
        let gas = pv * sg * bg;
        Props {
            pressure: [p, pw, p],
            rho: [
                bo * (c(f.rho[0]) + rs * f.rho[2]),
                bw * f.rho[1],
                bg * (c(f.rho[2]) + rv * f.rho[0]),
            ],
            b: [bo, bw, bg],
            mob: [kro * mo, krw * mw, krg * mg],
            rs,
            rv,
            mass: [oil + gas * rv, pv * sw * bw, gas + oil * rs],
        }
    }
}
