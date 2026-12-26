//! Elimination of the common pressure and flowing composition for a producer.
//! Every returning perforation receives the same mixture. Hence the surface
//! mixture is proportional to the sum of all positive inflows, even after
//! subtracting returns. No separate well composition unknown is necessary.
use super::{c, Perf, Props, System, Well, D, V};

const NO_CELL: usize = usize::MAX;

// Keep local forward derivatives in one block column at a time.
impl Perf {
    fn local(&self, x: D, col: usize) -> D {
        if self.i == col {
            x
        } else {
            c(x.0)
        }
    }

    fn inflow(&self, bhp: D, col: usize) -> [D; 3] {
        let dp = self.local(self.p, col) - bhp;
        self.coef.map(|a| self.local(a, col) * dp)
    }

    fn flux(&self, props: &[Props], bhp: D, mix: [D; 3], col: usize) -> Option<[D; 3]> {
        if self.p.0 > bhp.0 {
            return Some(self.inflow(bhp, col));
        }
        // Solving the oil/gas component transformation in the receiving
        // cell converts the mixed surface stream into reservoir barrels.
        let v = &props[self.i];
        let [o, w, g] = mix;
        let rs = self.local(v.rs, col);
        let rv = self.local(v.rv, col);
        let det = c(1.) - rs * rv;
        if det.0 <= 0. {
            return None;
        }
        let [bo, bw, bg] = v.b.map(|b| self.local(b, col));
        let volume = ((o - rv * g) / bo + (g - rs * o) / bg) / det + w / bw;
        if volume.0 <= 0. || !volume.0.is_finite() {
            return None;
        }
        let m = v.mob[0] / v.b[0] + v.mob[1] / v.b[1] + v.mob[2] / v.b[2];
        let dp = self.local(self.p, col) - bhp;
        let fraction = self.local(m, col) * self.wi * dp / volume;
        Some(mix.map(|q| q * fraction))
    }
}

impl Well {
    pub(super) fn has_return(&self) -> bool {
        self.perf.iter().any(|p| p.p.0 < self.bhp)
    }

    fn mixture(&self, bhp: D, col: usize) -> [D; 3] {
        let mut mix = [c(0.); 3];
        for p in self.perf.iter().filter(|p| p.p.0 > bhp.0) {
            for (m, q) in mix.iter_mut().zip(p.inflow(bhp, col)) {
                *m = *m + q;
            }
        }
        mix
    }

    fn net(&self, props: &[Props], bhp: D, col: usize) -> Option<[D; 3]> {
        let mix = self.mixture(bhp, col);
        let mut net = mix;
        if mix.iter().all(|x| x.0 == 0.) {
            return Some(net);
        }
        for p in self.perf.iter().filter(|p| p.p.0 <= bhp.0) {
            for (n, q) in net.iter_mut().zip(p.flux(props, bhp, mix, col)?) {
                *n = *n + q;
            }
        }
        Some(net)
    }

    /// The unilateral pressure solve supplies an upper bound. At that BHP
    /// allowing returns can only decrease surface production. The lower bound
    /// is the specified pressure floor. At fixed BHP the bounds coincide.
    pub(super) fn mixed_producer(
        &mut self,
        props: &[Props],
        sys: Option<&mut System>,
    ) -> Option<()> {
        let mut high = self.bhp;
        let mut low = self.limit;
        let floor = self.net(props, c(low), NO_CELL)?;
        self.q = V::default();
        if floor.iter().all(|x| x.0 <= 0.) {
            // No external source of injected fluid is available to a producer.
            self.bhp = low;
            for p in &mut self.perf {
                p.q = V::default();
            }
            return Some(());
        }
        let k = self.target;
        let controlled = high > low && floor[k].0 > self.rate;
        if controlled {
            for _ in 0..64 {
                let mid = low + 0.5 * (high - low);
                if mid == low || mid == high {
                    break;
                }
                if self.net(props, c(mid), NO_CELL)?[k].0 > self.rate {
                    low = mid;
                } else {
                    high = mid;
                }
            }
        }
        self.bhp = low;
        let mix = self.mixture(c(low), NO_CELL);
        for p in &mut self.perf {
            p.q = V(p.flux(props, c(low), mix, NO_CELL)?.map(|q| q.0));
            self.q = self.q + p.q;
        }
        let Some(sys) = sys else { return Some(()) };
        // Implicit differentiation of F_k(x,b) = net_rate_k - target = 0
        // gives db/dx = -F_x/F_b. A second pass evaluates each signed flux
        // with that total BHP derivative and the corresponding shared mixture.
        let slope = if controlled {
            let b = D(low, V([1., 0., 0.]));
            let s = self.net(props, b, NO_CELL)?[k].1 .0[0];
            if !s.is_finite() || s >= 0. {
                return None;
            }
            s
        } else {
            0.
        };
        for p in &self.perf {
            let col = p.i;
            sys.rhs[col] = sys.rhs[col] + p.q;
            let mut bhp = c(low);
            if controlled {
                bhp.1 = self.net(props, bhp, col)?[k].1 * (-1. / slope);
            }
            let mix = self.mixture(bhp, col);
            for other in &self.perf {
                let idx = sys.index(other.i, col);
                let q = other.flux(props, bhp, mix, col)?;
                for (row, f) in sys.a[idx].0.iter_mut().zip(q) {
                    *row = *row + f.1;
                }
            }
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        deck::read_deck,
        fluid::{Fluid, Hydrocarbon, State},
    };

    #[test]
    fn mixed_live_oil_and_wet_gas_conserve_volume_and_differentiate_all_blocks() {
        let mut deck = read_deck("tests/small.DATA").unwrap();
        deck.pvtg = vec![
            vec![1000., 0.02, 3., 0.015],
            vec![4000., 0.10, 0.8, 0.03, 0., 0.72, 0.02],
        ];
        let fluid = Fluid::new(&deck);
        let mut spec = deck.wells.iter().find(|w| !w.injector).unwrap().clone();
        spec.cells = vec![0, 1, 2];
        spec.wi = 0.8;
        let states = [
            [2800., 0.23, 0.12],
            [2550., 0.32, 0.08],
            [2050., 0.35, 0.10],
        ];
        let properties = |cells: [[f64; 3]; 3]| {
            cells.map(|[p, sw, x]| {
                fluid.eval(
                    State {
                        p,
                        sw,
                        x,
                        phase: Hydrocarbon::Both,
                    },
                    f64::INFINITY,
                )
            })
        };
        for (phase, rate, limit) in [
            ("OIL", 70., 1000.),
            ("GAS", 140., 1000.),
            ("OIL", f64::INFINITY, 2300.),
        ] {
            spec.phase = phase.to_string();
            spec.rate = rate;
            spec.bhp = limit;
            let evaluate = |cells| {
                let mut well = Well::new(&deck, &spec, &[0, 1, 2]).unwrap();
                well.crossflow = true;
                let mut sys = System::new(vec![spec.cells.clone(); 3]);
                well.assemble(&properties(cells), &mut sys).unwrap();
                (well, sys)
            };
            let (w, sys) = evaluate(states);
            assert!(w.bhp > states[2][0] && w.bhp < states[1][0], "{}", w.bhp);
            if rate.is_finite() {
                assert!((w.q.0[w.target] - rate).abs() < 1e-8);
            } else {
                assert_eq!(w.bhp, limit);
            }
            let total = sys.rhs[0] + sys.rhs[1];
            let returned = sys.rhs[2];
            for k in [1, 2] {
                assert!((total.0[k] / total.0[0] - returned.0[k] / returned.0[0]).abs() < 1e-11);
            }
            let v = properties(states)[2];
            let [o, water, g] = returned.0;
            let oil = (o - v.rv.0 * g) / (1. - v.rs.0 * v.rv.0);
            let gas = g - v.rs.0 * oil;
            let volume = oil / v.b[0].0 + water / v.b[1].0 + gas / v.b[2].0;
            let mobility: f64 = v.mob.iter().zip(v.b).map(|(m, b)| m.0 / b.0).sum();
            assert!((volume - spec.wi * mobility * (states[2][0] - w.bhp)).abs() < 1e-9);

            // Two independent inflows and a receiving cell. The receiver's
            // rates depend on every upstream unknown even at fixed pressure.
            for col in 0..3 {
                for (k, h) in [1e-3, 1e-6, 1e-6].into_iter().enumerate() {
                    let shift = |delta| {
                        let mut x = states;
                        x[col][k] += delta;
                        evaluate(x).1.rhs
                    };
                    let (lo, hi) = (shift(-h), shift(h));
                    for row in 0..3 {
                        let block = sys.a[sys.index(row, col)];
                        let numerical = (hi[row] - lo[row]) * (0.5 / h);
                        for (component, derivatives) in block.0.iter().enumerate() {
                            let actual = derivatives.0[k];
                            let expected = numerical.0[component];
                            assert!((expected-actual).abs() < 2e-6 * actual.abs().max(1.),
                                "{phase} {rate} block {row},{col} entry {component},{k} {actual} vs {expected}");
                        }
                    }
                }
            }
        }
    }
}
