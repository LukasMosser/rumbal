//! History producers and gas injectors with explicit METRIC well indices. Surface component
//! rates are oil, water, gas (m³/day), positive from cell to well.
use super::properties::undersaturated_oil;
use crate::fluid::{c, Fluid, Props, D};
use crate::linear::{System, V};

mod schedule;
#[cfg(test)]
mod tests;
pub use schedule::read_schedule;

#[derive(Default, Clone)]
pub struct Interval {
    /// End of the interval, as elapsed days from START.
    pub days: f64,
    pub initial_dt: f64,
    pub max_dt: f64,
    pub growth: f64,
    pub vappars: [f64; 2],
    pub wells: Vec<Well>,
    start: f64,
    drsdt: Option<f64>,
}

#[derive(Default, Clone, Copy, PartialEq)]
enum Control {
    #[default]
    Unspecified,
    Voidage,
    Stopped,
    GasRate,
}

#[derive(Default, Clone)]
pub struct Well {
    pub name: String,
    pub bhp: f64,
    pub q: [f64; 3],
    pub target: f64,
    limit: f64,
    bhp_limited: bool,
    datum: Option<f64>,
    control: Control,
    observed: [f64; 3],
    perf: Vec<Perf>,
    field: [f64; 3],
}

#[derive(Default, Clone)]
struct Perf {
    cell: usize,
    wi: f64,
    depth: f64,
    head: f64,
    q: [f64; 3],
}

// Volume occupied by surface components at local reservoir conditions.
// First invert the mutual dissolution/vaporization, then apply B factors.
fn volume([o, w, g]: [D; 3], [bo, bw, bg]: [D; 3], rs: D, rv: D) -> D {
    ((o - rv * g) / bo + (g - rs * o) / bg) / (c(1.) - rs * rv) + w / bw
}

fn ratios([o, _, g]: [D; 3], rs: f64, rv: f64) -> (D, D) {
    let rs = if o.0 > 0. && g.0 < rs * o.0 {
        g / o
    } else {
        c(rs)
    };
    let rv = if g.0 > 0. && o.0 < rv * g.0 {
        o / g
    } else {
        c(rv)
    };
    (rs, rv)
}

// Convert the observed and the calculated production independently: their
// gas-oil ratios can be on opposite sides of the field-average solution GOR.
fn voidage(f: &Fluid, [p, rs, rv]: [f64; 3], q: [D; 3]) -> D {
    let (rs, rv) = ratios(q, rs, rv);
    let p = c(p);
    let b = [
        undersaturated_oil(f, p, rs)[0],
        f.water_pvt(p)[0],
        f.gas_pvt(p, rv)[0],
    ];
    volume(q, b, rs, rv)
}

fn local_density(v: &Props) -> f64 {
    let mut mass = 0.;
    let mut total = 0.;
    for k in 0..3 {
        let mobility = v.mob[k].0 / v.b[k].0;
        mass += v.rho[k].0 * mobility;
        total += mobility;
    }
    if total > 0. {
        mass / total
    } else {
        v.rho[0].0
    }
}

impl Well {
    pub fn injector(&self) -> bool {
        self.control == Control::GasRate
    }

    /// Carry the accepted column into a new rate target. Never seed a gas
    /// injector from a stopped producer's crossflow or a changed well path.
    pub fn inherit(&mut self, old: &Self) {
        if self.name != old.name
            || self.control != old.control
            || self.datum != old.datum
            || !self.cells().eq(old.cells())
        {
            return;
        }
        self.bhp = old.bhp;
        self.q = old.q;
        for (p, previous) in self.perf.iter_mut().zip(&old.perf) {
            p.head = previous.head;
            p.q = previous.q;
        }
    }

    pub fn cells(&self) -> impl Iterator<Item = usize> + '_ {
        self.perf.iter().map(|p| p.cell)
    }

    /// Active-cell index, flowing pressure (bar) and signed surface rates.
    pub fn perforations(&self) -> impl Iterator<Item = (usize, f64, [f64; 3])> + '_ {
        self.perf.iter().map(|p| (p.cell, self.bhp + p.head, p.q))
    }

    /// Freeze conversion conditions and hydrostatic heads for one timestep.
    /// Use the previous accepted flow below each segment, including signed
    /// depth differences for deviated wells. A stopped well has no net flow.
    pub fn prepare(&mut self, props: &[Props], f: &Fluid, pressure: f64, rs: f64, rv: f64) {
        self.field = [pressure, rs, rv];
        if !self.injector() {
            self.target = voidage(f, self.field, self.observed.map(c)).0;
        }
        self.heads(props, f);
    }

    fn heads(&mut self, props: &[Props], f: &Fluid) {
        let mut flow = V::default();
        for j in (0..self.perf.len()).rev() {
            let perf = &self.perf[j];
            let (z, h) = if j == 0 {
                (self.datum.unwrap(), 0.)
            } else {
                (self.perf[j - 1].depth, self.perf[j - 1].head)
            };
            flow = flow + V(perf.q);
            let rho = if self.injector() && flow.norm() < 1e-12 {
                let p = props[perf.cell].pressure[0];
                f.rho[2] * f.gas_pvt(p, c(0.))[0].0
            } else if self.control == Control::Stopped || flow.norm() < 1e-12 {
                local_density(&props[perf.cell])
            } else {
                let p = c(self.bhp + (h + perf.head) * 0.5);
                let limits = [p.0, f.sat_rs(p).0, f.sat_rv(p).0];
                let q = flow.0.map(f64::abs);
                let mass = (0..3).map(|i| q[i] * f.rho[i]).sum::<f64>();
                mass / voidage(f, limits, q.map(c)).0
            };
            self.perf[j].head = (perf.depth - z) * (9.80665 / 1e5) * rho;
        }
        let mut head = 0.;
        for perf in &mut self.perf {
            head += perf.head;
            perf.head = head;
        }
    }

    // At BHP b, all inflows mix before flowing back to any lower-pressure
    // cells. A single zero-net-flow equation thus balances *each* component,
    // including when the well has zero ORAT and internal crossflow.
    // 'active' selects one cell's three AD directions, or none for d/dx.
    fn rates(
        &self,
        props: &[Props],
        f: &Fluid,
        x: D,
        active: Option<usize>,
        q: &mut [[D; 3]],
    ) -> D {
        // Injection adds a surface gas stream to any reservoir inflows.
        // At the pressure ceiling the local unknown changes from BHP to
        // signed gas rate. The residual decreases with x in either mode.
        let (b, gas) = if self.bhp_limited {
            (c(self.limit), -x)
        } else if self.injector() {
            (x, c(self.target))
        } else {
            (x, c(0.))
        };
        let mut mix = [c(0.), c(0.), gas];
        for (p, row) in self.perf.iter().zip(q.iter_mut()) {
            let v = &props[p.cell];
            let local = |x: D| if active == Some(p.cell) { x } else { c(x.0) };
            let dp = local(v.pressure[0]) - c(p.head) - b;
            if dp.0 >= 0. {
                *row = [
                    v.mob[0] + v.rv * v.mob[2],
                    v.mob[1],
                    v.mob[2] + v.rs * v.mob[0],
                ]
                .map(|x| local(x) * dp * p.wi);
                for k in 0..3 {
                    mix[k] = mix[k] + row[k];
                }
            }
        }
        let mut fraction = c(1.);
        for (p, row) in self.perf.iter().zip(q.iter_mut()) {
            let v = &props[p.cell];
            let local = |x: D| if active == Some(p.cell) { x } else { c(x.0) };
            let dp = local(v.pressure[0]) - c(p.head) - b;
            if dp.0 < 0. {
                let mob = v.mob[0] / v.b[0] + v.mob[1] / v.b[1] + v.mob[2] / v.b[2];
                let vol = volume(mix, v.b.map(local), local(v.rs), local(v.rv));
                let back = local(mob) * dp * p.wi / vol;
                *row = mix.map(|x| x * back);
                fraction = fraction + back;
            }
        }
        if self.injector() {
            return mix[2] * fraction;
        }
        let rate = if self.control == Control::Stopped {
            mix[0] + mix[1] + mix[2]
        } else {
            voidage(f, self.field, mix)
        };
        rate * fraction - c(self.target)
    }

    // Safeguard the BHP Newton solve across changes in flow direction.
    fn solve(
        &mut self,
        props: &[Props],
        f: &Fluid,
        q: &mut [[D; 3]],
    ) -> Result<(f64, f64), String> {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for p in &self.perf {
            let pressure = props[p.cell].pressure[0].0 - p.head;
            lo = lo.min(pressure);
            hi = hi.max(pressure);
        }
        self.bhp_limited = false;
        if self.injector() {
            hi = self.limit;
            if self.rates(props, f, c(hi), None, q).0 > 0. {
                self.bhp_limited = true;
                lo = -self.target;
                hi = 0.;
            }
        } else if self.control == Control::Voidage {
            lo = 1.01325;
        }
        let mut x = (lo + hi) * 0.5;
        let mut iterations = 0;
        let slope = loop {
            let error = self.rates(props, f, D(x, V([1., 0., 0.])), None, q);
            let slope = error.1 .0[0];
            if !error.0.is_finite() || !slope.is_finite() || slope >= 0. {
                return Err(format!("invalid productivity for {}", self.name));
            }
            if error.0.abs() <= 1e-9 || (error.0 / slope).abs() < 1e-12 {
                break slope;
            }
            iterations += 1;
            if iterations >= 50 || hi - lo < 1e-13 {
                return Err(format!(
                    "{} could not meet history target within BHP bounds",
                    self.name
                ));
            }
            if error.0 > 0. {
                lo = x;
            } else {
                hi = x;
            }
            let next = x - error.0 / slope;
            x = if lo < next && next < hi {
                next
            } else {
                (lo + hi) * 0.5
            };
        };
        self.bhp = if self.bhp_limited { self.limit } else { x };
        self.q = [0.; 3];
        for (p, row) in self.perf.iter_mut().zip(q) {
            p.q = row.map(|x| x.0);
            for k in 0..3 {
                self.q[k] += p.q[k];
            }
        }
        if self.control == Control::Stopped {
            self.q = [0.; 3];
        }
        Ok((x, slope))
    }

    /// Eliminate BHP locally and differentiate the constraint implicitly.
    pub fn assemble(&mut self, props: &[Props], f: &Fluid, sys: &mut System) -> Result<(), String> {
        let mut q = vec![[c(0.); 3]; self.perf.len()];
        if self.bhp == 0. && (self.control == Control::Voidage || self.injector()) {
            // At startup there is no accepted column. Predict the flows
            // from local densities and flash that column once at the
            // resulting flowing pressures before coupling.
            self.solve(props, f, &mut q)?;
            self.heads(props, f);
        }
        let (x, slope) = self.solve(props, f, &mut q)?;
        for p in &self.perf {
            sys.rhs[p.cell] = sys.rhs[p.cell] + V(p.q);
        }
        let mut jac = q.clone();
        for j in self.cells() {
            let error = self.rates(props, f, c(x), Some(j), &mut jac);
            let dx = error.1 * (-1. / slope);
            for ((p, deriv), partial) in self.perf.iter().zip(&jac).zip(&q) {
                let e = sys.index(p.cell, j);
                for k in 0..3 {
                    let row = &mut sys.a[e].0[k];
                    *row = *row + deriv[k].1 + dx * partial[k].1 .0[0];
                }
            }
        }
        Ok(())
    }
}
