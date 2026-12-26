//! Local forward-mode derivatives. Each cell has three primary unknowns:
//! oil pressure, water saturation, and gas saturation, solution GOR or vaporized oil ratio.
use crate::{deck::Deck, linear::V};
use std::ops::{Add, Div, Mul, Neg, Sub};

pub(crate) const FT3_PER_BBL: f64 = 5.614583333333333;
pub(crate) const DARCY: f64 = 0.001127116;

#[derive(Default, Debug, Clone, Copy)]
pub(crate) struct D(pub f64, pub V);

#[inline(always)]
pub(crate) fn c(v: f64) -> D {
    D(v, V([0.; 3]))
}

impl Add for D {
    type Output = Self;
    #[inline(always)]
    fn add(self, r: Self) -> Self {
        D(self.0 + r.0, self.1 + r.1)
    }
}

impl Sub for D {
    type Output = Self;
    #[inline(always)]
    fn sub(self, r: Self) -> Self {
        D(self.0 - r.0, self.1 - r.1)
    }
}

impl Neg for D {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        self * (-1.)
    }
}

impl Mul<f64> for D {
    type Output = Self;
    #[inline(always)]
    fn mul(self, r: f64) -> Self {
        D(self.0 * r, self.1 * r)
    }
}

#[allow(clippy::suspicious_arithmetic_impl)]
impl Mul for D {
    type Output = Self;
    #[inline(always)]
    fn mul(self, r: Self) -> Self {
        D(self.0 * r.0, self.1 * r.0 + r.1 * self.0)
    }
}

impl Div for D {
    type Output = Self;
    #[inline(always)]
    fn div(self, r: Self) -> Self {
        let t = 1. / r.0;
        let y = self.0 * t;
        D(y, (self.1 - r.1 * y) * t)
    }
}

#[derive(Default, Clone, Copy, Debug)]
pub(crate) struct State {
    pub p: f64,
    pub sw: f64,
    pub x: f64,
    pub phase: Hydrocarbon,
}

impl State {
    pub fn sg(self) -> f64 {
        match self.phase {
            Hydrocarbon::Both => self.x,
            Hydrocarbon::Oil => 0.,
            Hydrocarbon::Gas => 1. - self.sw,
        }
    }
}

#[derive(Default, Clone, Copy)]
pub(crate) struct Props {
    pub pressure: [D; 3],
    pub rho: [D; 3],
    pub b: [D; 3],   // inverse formation volume factors
    pub mob: [D; 3], // kr / (mu B)
    pub rs: D,
    pub rv: D,
    pub mass: [D; 3], // component volumes per reference pore volume
}

// Search once per temperature-independent property table. PVT tables
// extrapolate linearly, saturation tables hold their end values.
#[derive(Default)]
pub(crate) struct Table<const N: usize>(pub(crate) Vec<(f64, [f64; N])>);

fn bracket<T>(a: &[T], x: f64, key: impl Fn(&T) -> f64) -> usize {
    let mut lo = 0;
    let mut hi = a.len() - 1;
    while hi > lo + 1 {
        let i = (lo + hi) >> 1;
        if x < key(&a[i]) {
            hi = i;
        } else {
            lo = i;
        }
    }
    lo
}

impl<const N: usize> Table<N> {
    pub(crate) fn eval(&self, x: D, clamp: bool) -> [D; N] {
        let v = &self.0;
        if clamp {
            if x.0 < v[0].0 {
                return v[0].1.map(c);
            }
            if x.0 > v[v.len() - 1].0 {
                return v[v.len() - 1].1.map(c);
            }
        }
        let i = bracket(v, x.0, |a| a.0);
        let (x0, y0) = v[i];
        let (x1, y1) = v[i + 1];
        let t = (x - c(x0)) * (1. / (x1 - x0));
        std::array::from_fn(|k| c(y0[k]) + t * (y1[k] - y0[k]))
    }
}

fn pvt(rows: &[Vec<f64>]) -> Table<2> {
    Table(
        rows.iter()
            .map(|r| (r[0], [1. / r[1], 1. / (r[1] * r[2])]))
            .collect(),
    )
}

fn sat(rows: &[Vec<f64>]) -> Table<3> {
    Table(rows.iter().map(|r| (r[0], [r[1], r[2], r[3]])).collect())
}

pub(crate) struct Branch {
    pub(crate) rs: f64,
    pub(crate) pb: f64,
    pub(crate) pvt: Table<2>,
}

pub(crate) struct GasBranch {
    pub(crate) p: f64,
    pub(crate) rv: f64,
    pub(crate) pvt: Table<2>,
}

pub(crate) struct Fluid {
    pub(crate) wet: Vec<GasBranch>,
    pub(crate) oil: Vec<Branch>,
    pub(crate) dead: Table<2>,
    pub(crate) gas: Table<2>,
    pub(crate) water: [f64; 5],
    pub(crate) rock: [f64; 2],
    pub(crate) ow: Table<3>,
    pub(crate) go: Table<3>,
    pub(crate) rho: [f64; 3],
    pub swc: f64,
}

fn quadratic(x: D) -> D {
    c(1.) + x * (c(1.) + x * 0.5)
}

impl Fluid {
    pub fn new(d: &Deck) -> Self {
        let mut oil = vec![];
        for (i, row) in d.pvto.iter().enumerate() {
            // Short PVTO branches inherit relative B and mu changes
            // at equal overpressure from the next complete branch.
            let master = d.pvto[i..].iter().find(|r| r.len() >= 7).unwrap();
            let mut pvt = Table::default();
            for r in master[1..].chunks_exact(3) {
                let b = r[1] * row[2] / master[2];
                let mu = r[2] * row[3] / master[3];
                pvt.0.push((r[0] - master[1], [1. / b, 1. / (mu * b)]));
            }
            oil.push(Branch {
                rs: row[0],
                pb: row[1],
                pvt,
            });
        }
        let mut wet = vec![];
        for (i, row) in d.pvtg.iter().enumerate() {
            let master = d.pvtg[i..].iter().find(|r| r.len() >= 7).unwrap();
            let mut pvt = Table::default();
            for r in master[1..].chunks_exact(3).rev() {
                let b = r[1] * row[2] / master[2];
                let mu = r[2] * row[3] / master[3];
                let rv = row[1] + (r[0] - master[1]);
                pvt.0.push((rv, [1. / b, 1. / (mu * b)]));
            }
            wet.push(GasBranch {
                p: row[0],
                rv: row[1],
                pvt,
            });
        }
        Self {
            wet,
            oil,
            dead: pvt(&d.pvdo),
            gas: pvt(&d.pvdg),
            water: std::array::from_fn(|i| d.pvtw[i]),
            rock: [d.rock[0], d.rock[1]],
            ow: sat(&d.swof),
            go: sat(&d.sgof),
            rho: [
                d.density[0],
                d.density[1],
                d.density[2] * 1000. / FT3_PER_BBL,
            ],
            swc: d.swof[0][0],
        }
    }

    pub fn live(&self) -> bool {
        !self.oil.is_empty()
    }

    pub fn sat_rs(&self, p: D) -> D {
        if !self.live() {
            return c(0.);
        }
        let i = bracket(&self.oil, p.0, |b| b.pb);
        let lo = &self.oil[i];
        let hi = &self.oil[i + 1];
        let rs = c(lo.rs) + (p - c(lo.pb)) * ((hi.rs - lo.rs) / (hi.pb - lo.pb));
        if rs.0 < 0. {
            c(0.)
        } else {
            rs
        }
    }

    /// Pressure and component volume units follow the supplied PVT tables.
    pub(crate) fn oil_pvt(&self, p: D, rs: D) -> [D; 2] {
        if !self.live() {
            return self.dead.eval(p, false);
        }
        let i = bracket(&self.oil, rs.0, |b| b.rs);
        let lo = &self.oil[i];
        let hi = &self.oil[i + 1];
        let alpha = (rs - c(lo.rs)) * (1. / (hi.rs - lo.rs));
        let dp = p - c(lo.pb) - alpha * (hi.pb - lo.pb);
        let a = lo.pvt.eval(dp, false);
        let b = hi.pvt.eval(dp, false);
        [a[0] + alpha * (b[0] - a[0]), a[1] + alpha * (b[1] - a[1])]
    }

    pub fn wet(&self) -> bool {
        !self.wet.is_empty()
    }

    pub fn sat_rv(&self, p: D) -> D {
        if !self.wet() {
            return c(0.);
        }
        let i = bracket(&self.wet, p.0, |b| b.p);
        let a = &self.wet[i];
        let b = &self.wet[i + 1];
        c(a.rv) + (p - c(a.p)) * ((b.rv - a.rv) / (b.p - a.p))
    }

    // Interpolate PVTG at the same fraction of saturated Rv on each isobar.
    /// Pressure and component volume units follow the supplied PVT tables.
    pub(crate) fn gas_pvt(&self, p: D, rv: D) -> [D; 2] {
        if !self.wet() {
            return self.gas.eval(p, false);
        }
        let i = bracket(&self.wet, p.0, |b| b.p);
        let lo = &self.wet[i];
        let hi = &self.wet[i + 1];
        let t = (p - c(lo.p)) * (1. / (hi.p - lo.p));
        let f = rv / (c(lo.rv) + t * (hi.rv - lo.rv));
        let a = lo.pvt.eval(f * lo.rv, false);
        let b = hi.pvt.eval(f * hi.rv, false);
        [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
    }

    pub(crate) fn water_pvt(&self, p: D) -> [D; 2] {
        let [pr, bw, cw, mu, cv] = self.water;
        let dp = p - c(pr);
        [
            quadratic(dp * cw) * (1. / bw),
            quadratic(dp * (cw - cv)) * (1. / (bw * mu)),
        ]
    }

    pub fn eval(&self, s: State, limit: f64) -> Props {
        let p = D(s.p, V([1., 0., 0.]));
        let sw = D(s.sw, V([0., 1., 0.]));
        let x = D(s.x, V([0., 0., 1.]));
        let (sg, rs, rv) = match s.phase {
            Hydrocarbon::Oil => (c(0.), x, c(0.)),
            Hydrocarbon::Both => {
                let r = self.sat_rs(p);
                (x, if r.0 > limit { c(limit) } else { r }, self.sat_rv(p))
            }
            Hydrocarbon::Gas => (c(1.) - sw, self.sat_rs(p), x),
        };
        let so = c(1.) - sw - sg;
        let [krw, _, pcw] = self.ow.eval(sw, true);
        let [krg, _, pcg] = self.go.eval(sg, true);
        let excess = if sw.0 > self.swc {
            sw - c(self.swc)
        } else {
            c(0.)
        };
        let hydro = excess + sg;
        let krow = self.ow.eval(hydro + c(self.swc), true)[1];
        let krog = self.go.eval(hydro, true)[1];
        let kro = if hydro.0 < 1e-10 {
            (krow + krog) * 0.5
        } else {
            (krow * excess + krog * sg) / hydro
        };
        let pw = p - pcw;
        let pg = p + pcg;
        let [bo, mo] = self.oil_pvt(p, rs);
        let [bg, mg] = self.gas_pvt(pg, rv);
        let [bw, mw] = self.water_pvt(pw);
        let pv = quadratic((p - c(self.rock[0])) * self.rock[1]);
        let oil = pv * so * bo;
        let gas = pv * sg * bg;
        Props {
            pressure: [p, pw, pg],
            rs,
            rv,
            b: [bo, bw, bg],
            rho: [
                (c(self.rho[0]) + rs * self.rho[2]) * bo,
                bw * self.rho[1],
                bg * (c(self.rho[2]) + rv * self.rho[0]),
            ],
            mob: [kro * mo, krw * mw, krg * mg],
            mass: [oil + gas * rv, pv * sw * bw, oil * rs + gas],
        }
    }

    // Flash surface rates at an estimated wellbore pressure for the head
    // correction. Rates are ordered oil, water, gas.
    pub fn mixture_density(&self, q: V, p: f64) -> f64 {
        let [o, w, g] = q.0;
        let p = c(p.max(14.7));
        let rs = if o > 1e-15 {
            self.sat_rs(p).0.min(g / o)
        } else {
            0.
        };
        let rv = if g > 1e-15 {
            self.sat_rv(p).0.min(o / g)
        } else {
            0.
        };
        let vol = ((o - rv * g) / self.oil_pvt(p, c(rs))[0].0
            + (g - rs * o) / self.gas_pvt(p, c(rv))[0].0)
            / (1. - rs * rv)
            + w / self.water_pvt(p)[0].0;
        (o * self.rho[0] + w * self.rho[1] + g * self.rho[2]) / vol
    }

    pub fn initial(&self, d: &Deck, i: usize, z: f64) -> State {
        if !d.pressure.is_empty() {
            let sg = d.sgas[i];
            let free = sg > 0. || !self.live();
            return State {
                p: d.pressure[i],
                sw: d.swat[i],
                x: if free { sg } else { d.rs[i] },
                phase: if free {
                    Hydrocarbon::Both
                } else {
                    Hydrocarbon::Oil
                },
            };
        }
        let eq = &d.equil;
        let rs_at = |depth: f64, p: f64| {
            if !self.live() {
                return 0.;
            }
            let j = bracket(&d.rsvd, depth, |r| r[0]);
            let a = &d.rsvd[j];
            let b = &d.rsvd[j + 1];
            let t = ((depth - a[0]) / (b[0] - a[0])).clamp(0., 1.);
            (a[1] + (b[1] - a[1]) * t).min(self.sat_rs(c(p)).0)
        };
        let hydrocarbon_gradient = |depth: f64, p: f64| {
            if self.wet() {
                let rv = self.sat_rv(c(p));
                return self.gas_pvt(c(p), rv)[0].0 * (self.rho[2] + rv.0 * self.rho[0]) / 144.;
            }
            let rs = rs_at(depth, p);
            self.oil_pvt(c(p), c(rs))[0].0 * (self.rho[0] + self.rho[2] * rs) / 144.
        };
        let mut po = integrate(eq[0], eq[1], z, hydrocarbon_gradient);
        let (sw_max, [_, _, pc_min]) = *self.ow.0.last().unwrap();
        let flat = self.ow.0[0].1[2] == pc_min;
        let water_pressure = || {
            let pwc = integrate(eq[0], eq[1], eq[2], hydrocarbon_gradient) - eq[3];
            integrate(eq[2], pwc, z, |_, p| {
                self.rho[1] * self.water_pvt(c(p))[0].0 / 144.
            })
        };
        let pc = if flat {
            if z <= eq[2] {
                f64::INFINITY
            } else {
                f64::NEG_INFINITY
            }
        } else {
            po - water_pressure()
        };
        let mut sw = self.swc;
        for v in self.ow.0.windows(2) {
            let (s0, [_, _, p0]) = v[0];
            let (s1, [_, _, p1]) = v[1];
            if pc >= p0 {
                break;
            }
            if pc <= p1 {
                sw = s1;
            } else {
                sw = s0 + (pc - p0) / (p1 - p0) * (s1 - s0);
                break;
            }
        }
        if let Some(&v) = d.swatinit.get(i) {
            sw = v.max(self.swc);
        }
        // At the upper Sw endpoint the mobile water column fixes pressure.
        // Continuing the oil gradient with a clamped Pc would destroy
        // hydrostatic equilibrium in the water zone, even with residual oil.
        if !self.wet() && sw >= sw_max {
            let pw = if flat { water_pressure() } else { po - pc };
            po = pw + pc_min;
        }
        if self.wet() {
            State {
                p: po,
                sw,
                phase: Hydrocarbon::Gas,
                x: self.sat_rv(c(po)).0,
            }
        } else {
            State {
                p: po,
                sw,
                phase: if self.live() {
                    Hydrocarbon::Oil
                } else {
                    Hydrocarbon::Both
                },
                x: rs_at(z, po),
            }
        }
    }
}

fn integrate(z0: f64, p0: f64, z: f64, gradient: impl Fn(f64, f64) -> f64) -> f64 {
    let n = ((z - z0).abs() / 100.).ceil().max(1.) as usize;
    let h = (z - z0) / n as f64;
    let mut p = p0;
    for j in 0..n {
        let a = z0 + j as f64 * h;
        p += h * gradient(a + 0.5 * h, p + 0.5 * h * gradient(a, p));
    }
    p
}

#[derive(Default, Debug, Clone, Copy, PartialEq)]
pub(crate) enum Hydrocarbon {
    #[default]
    Oil,
    Both,
    Gas,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn local_jacobians_match_centered_differences() {
        let mut deck = crate::deck::read_deck("tests/small.DATA").unwrap();
        deck.pvtg = vec![
            vec![1000., 0.02, 3., 0.015],
            vec![4000., 0.10, 0.8, 0.03, 0., 0.72, 0.02],
        ];
        let f = Fluid::new(&deck);
        for (phase, x) in [
            (Hydrocarbon::Oil, 0.63),
            (Hydrocarbon::Both, 0.18),
            (Hydrocarbon::Gas, 0.038),
        ] {
            let s = State {
                p: 2400.,
                sw: 0.27,
                x,
                phase,
            };
            let quantities = |s| {
                let v = f.eval(s, f64::INFINITY);
                [v.mass, v.rho, v.mob, v.b].concat()
            };
            let base = quantities(s);
            for (k, h) in [1e-3, 1e-6, 1e-6].into_iter().enumerate() {
                let shift = |h: f64| {
                    let mut state = s;
                    match k {
                        0 => state.p += h,
                        1 => state.sw += h,
                        _ => state.x += h,
                    }
                    quantities(state)
                };
                for ((x, a), b) in base.iter().zip(shift(h)).zip(shift(-h)) {
                    let fd = (a.0 - b.0) / (2. * h);
                    assert!(
                        (fd - x.1 .0[k]).abs() < 1e-7 * (1. + fd.abs()),
                        "{phase:?} column {k}: {fd} vs {x:?}"
                    );
                }
            }
        }
    }
}
