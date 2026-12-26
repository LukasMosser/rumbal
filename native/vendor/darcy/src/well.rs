//! Peaceman well model. Eliminate the common well pressure analytically
//! to couple the perforations, including derivatives of the rate constraint.
mod crossflow;
use crate::deck::{Deck, DeckWell};
use crate::fluid::{c, Fluid, Props, D, DARCY};
use crate::linear::{System, V};

pub(crate) struct Well {
    pub name: String,
    pub injector: bool,
    pub crossflow: bool,
    target: usize,
    rate: f64,
    pub resv: Option<f64>,
    limit: f64,
    perf: Vec<Perf>,
    pub bhp: f64,
    pub q: V,
}

struct Perf {
    i: usize,
    wi: f64,
    dz: f64,
    head: f64,
    p: D,
    coef: [D; 3],
    dbhp: V,
    q: V,
}

pub(crate) fn connection_index(d: &Deck, w: &DeckWell, g: usize) -> f64 {
    let a = (d.permy[g] / d.permx[g]).sqrt();
    let re = 0.28 * (a * d.dx[g].powi(2) + d.dy[g].powi(2) / a).sqrt() / (a.sqrt() + 1. / a.sqrt());
    w.mult
        * if w.wi > 0. {
            w.wi
        } else {
            DARCY * std::f64::consts::TAU * (d.permx[g] * d.permy[g]).sqrt() * d.dz[g]
                / ((2. * re / w.diameter).ln() + w.skin)
        }
}

impl Well {
    pub(crate) fn completions(&self) -> impl Iterator<Item = (f64, f64, [f64; 3])> + '_ {
        self.perf.iter().map(|p| (p.head, p.wi, p.q.0))
    }

    pub fn new(d: &Deck, w: &DeckWell, local: &[usize]) -> Result<Self, String> {
        let mut perf = Vec::new();
        for &g in &w.cells {
            let wi = connection_index(d, w, g);
            if !(wi.is_finite() && wi > 0.) || local[g] == usize::MAX {
                return Err(format!("invalid well connection for {}", w.name));
            }
            perf.push(Perf {
                i: local[g],
                wi,
                dz: d.tops[g] + 0.5 * d.dz[g] - w.depth,
                head: 0.,
                p: c(0.),
                coef: [c(0.); 3],
                dbhp: V::default(),
                q: V::default(),
            });
        }
        let target = if !w.injector {
            if w.phase == "GAS" {
                2
            } else {
                0
            }
        } else {
            match w.phase.as_str() {
                "WATER" => 1,
                "GAS" => 2,
                _ => return Err("only water and gas injection supported".into()),
            }
        };
        Ok(Self {
            name: w.name.clone(),
            injector: w.injector,
            crossflow: false,
            target,
            rate: w.rate,
            resv: w.resv.then_some(w.rate),
            limit: w.bhp,
            perf,
            bhp: 0.,
            q: V::default(),
        })
    }

    // A new rate target does not reset the fluid column. Reuse the last
    // accepted inflows for the first head calculation under the new target.
    pub fn inherit_column(&mut self, old: &Self) {
        if self.injector == old.injector
            && self.name == old.name
            && self
                .perf
                .iter()
                .map(|p| p.i)
                .eq(old.perf.iter().map(|p| p.i))
        {
            self.bhp = old.bhp;
            for (current, last) in self.perf.iter_mut().zip(&old.perf) {
                current.q = last.q;
                current.head = last.head;
            }
        }
    }

    // Lag the hydrostatic correction for one timestep. Flash the accumulated
    // inflow below each segment, falling back to local density at startup.
    pub fn head(&mut self, props: &[Props], fluid: &Fluid) -> Option<()> {
        if self.crossflow && self.bhp == 0. && self.rate > 0. {
            // Initially the composition is unknown. Seed a pure target-phase
            // column from the cell pressures, then solve once at fixed cells
            // to determine the provisional pressure and mixed inflows.
            self.bhp = if self.rate.is_finite() {
                0.99 * props[self.perf[0].i].pressure[0].0
            } else {
                self.limit
            };
            for p in &mut self.perf {
                p.head = props[p.i].pressure[0].0 - self.bhp;
                p.q.0[self.target] = 1.;
            }
            self.column(props, fluid);
            self.solve_bhp(props);
            if self.has_return() {
                self.mixed_producer(props, None)?;
            } else {
                for p in &mut self.perf {
                    let dp = (p.p.0 - self.bhp).max(0.);
                    p.q = V(p.coef.map(|x| x.0 * dp));
                }
            }
        }
        self.column(props, fluid);
        if self.injector && self.bhp == 0. && self.rate > 0. {
            // A new injector has known composition but no accepted BHP.
            // Predict it with the actual rate limit and initial mobilities,
            // then re-evaluate the fluid column once before Newton.
            self.solve_bhp(props);
            for perf in &mut self.perf {
                perf.q.0[self.target] = perf.coef[self.target].0 * (self.bhp - perf.p.0).max(0.);
            }
            self.column(props, fluid);
        }
        Some(())
    }

    fn column(&mut self, props: &[Props], fluid: &Fluid) {
        let mut q = V::default();
        for j in (0..self.perf.len()).rev() {
            let p = &self.perf[j];
            let prev = if j == 0 { 0. } else { self.perf[j - 1].dz };
            q = q + p.q;
            let dz = p.dz - prev;
            let rho = if q.norm() > 1e-12 {
                // Both endpoints still hold their accepted cumulative heads
                // because this pass moves from bottom to top.
                let above = if j == 0 { 0. } else { self.perf[j - 1].head };
                fluid.mixture_density(V(q.0.map(f64::abs)), self.bhp + (above + p.head) * 0.5)
            } else {
                props[p.i].rho[self.target].0
            };
            self.perf[j].head = dz * rho / 144.;
        }
        let mut head = 0.;
        for p in &mut self.perf {
            head += p.head;
            p.head = head;
        }
    }

    pub fn set_voidage(&mut self, inv_bw: f64) {
        if let Some(resv) = self.resv {
            self.rate = resv * inv_bw;
        }
    }

    pub fn assemble(&mut self, props: &[Props], sys: &mut System) -> Option<()> {
        if self.rate == 0. {
            let mut p = 0.;
            let mut sum = 0.;
            for perf in &mut self.perf {
                perf.q = V::default();
                let coef = perf.wi * props[perf.i].mob[self.target].0;
                p += coef * (props[perf.i].pressure[0].0 - perf.head);
                sum += coef;
            }
            self.bhp = if sum > 0. { p / sum } else { self.limit };
            self.q = V::default();
            return Some(());
        }
        let sign = if self.injector { -1. } else { 1. };
        let controlled = self.solve_bhp(props);
        if self.crossflow && self.has_return() {
            return self.mixed_producer(props, Some(sys));
        }
        self.q = V::default();
        for j in 0..self.perf.len() {
            let perf = &self.perf[j];
            let dp = perf.p - c(self.bhp);
            let i = perf.i;
            if sign * dp.0 <= 0. {
                self.perf[j].q = V::default();
                continue;
            }
            let flux = perf.coef.map(|x| x * dp);
            let q = V(flux.map(|x| x.0));
            sys.rhs[i] = sys.rhs[i] + q;
            for (r, f) in flux.iter().enumerate() {
                let block = &mut sys.a[sys.diag[i]].0[r];
                *block = *block + f.1;
            }
            if controlled {
                for other in &self.perf {
                    let idx = sys.index(i, other.i);
                    for r in 0..3 {
                        let block = &mut sys.a[idx].0[r];
                        *block = *block - other.dbhp * perf.coef[r].0;
                    }
                }
            }
            self.perf[j].q = q * sign;
            self.q = self.q + q * sign;
        }
        Some(())
    }

    // Return true if the rate constraint controls the common BHP.
    fn solve_bhp(&mut self, props: &[Props]) -> bool {
        let sign = if self.injector { -1. } else { 1. };
        let k = self.target;
        for perf in &mut self.perf {
            let v = &props[perf.i];
            perf.p = v.pressure[0] - c(perf.head);
            if self.injector {
                let m = v.mob[0] / v.b[0] + v.mob[1] / v.b[1] + v.mob[2] / v.b[2];
                perf.coef[k] = m * v.b[k] * perf.wi;
            } else {
                perf.coef = [
                    v.mob[0] + v.rv * v.mob[2],
                    v.mob[1],
                    v.mob[2] + v.rs * v.mob[0],
                ]
                .map(|x| x * perf.wi);
            }
        }
        // Perforations with reversed drawdown are closed. Starting at the
        // pressure bound, each pass can only remove more connections.
        self.bhp = self.limit;
        let mut controlled = false;
        let mut total = 0.;
        if self.rate.is_finite() {
            for _ in 0..=self.perf.len() {
                let mut weighted = 0.;
                total = 0.;
                for perf in &self.perf {
                    if sign * (perf.p.0 - self.bhp) > 0. {
                        total += perf.coef[k].0;
                        weighted += perf.coef[k].0 * perf.p.0;
                    }
                }
                if total <= 0. {
                    break;
                }
                let bhp = (weighted - sign * self.rate) / total;
                if sign * (bhp - self.limit) <= 0. {
                    break;
                }
                controlled = true;
                if (bhp - self.bhp).abs() < 1e-10 {
                    break;
                }
                self.bhp = bhp;
            }
        }
        for perf in &mut self.perf {
            let dp = perf.p - c(self.bhp);
            perf.dbhp = if controlled && sign * dp.0 > 0. && total > 0. {
                (perf.coef[k] * dp).1 * (1. / total)
            } else {
                V::default()
            };
        }
        controlled
    }
}
