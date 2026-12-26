//! Integrate dP/dz = rho g above and below each phase's reference depth.

struct Branch {
    h: f64,
    // (pressure [bar], gradient [bar/m]) pairs for cubic Hermite interpolation.
    samples: Vec<(f64, f64)>,
}

pub(super) struct Profile {
    datum: f64,
    up: Branch,
    down: Branch,
}

impl Profile {
    pub fn new(
        datum: f64,
        p: f64,
        range: [f64; 2],
        steps: usize,
        density: impl Fn(f64, f64) -> f64,
    ) -> Result<Self, String> {
        let slope = |z, p| density(z, p) * (9.80665 / 1e5);
        let march = |end| -> Result<Branch, String> {
            let h = (end - datum) / steps as f64;
            let mut samples = Vec::with_capacity(steps + 1);
            let mut p = p;
            for i in 0..=steps {
                let z = datum + i as f64 * h;
                let a = slope(z, p);
                if !(p.is_finite() && a.is_finite() && p > 0. && a > 0.) {
                    return Err(format!(
                        "invalid hydrostatic pressure or density at depth {z}"
                    ));
                }
                samples.push((p, a));
                if i == steps {
                    break;
                }
                let b = slope(z + 0.5 * h, p + 0.5 * h * a);
                let c = slope(z + 0.5 * h, p + 0.5 * h * b);
                let d = slope(z + h, p + h * c);
                p += h * (a + 2. * (b + c) + d) / 6.;
            }
            Ok(Branch { h, samples })
        };
        Ok(Self {
            datum,
            up: march(range[0])?,
            down: march(range[1])?,
        })
    }
    pub fn at(&self, z: f64) -> f64 {
        let branch = if z < self.datum { &self.up } else { &self.down };
        if z == self.datum || branch.h == 0. {
            return branch.samples[0].0;
        }
        let x = (z - self.datum) / branch.h;
        let i = (x as usize).min(branch.samples.len() - 2);
        let t = (x - i as f64).clamp(0., 1.);
        let (a, da) = branch.samples[i];
        let (b, db) = branch.samples[i + 1];
        a + (b - a) * t * t * (3. - 2. * t) + branch.h * t * (1. - t) * ((1. - t) * da - t * db)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reversible_hydrostatic_column() {
        // Density proportional to pressure gives an exponential profile.
        let profile = Profile::new(1000., 100., [0., 2000.], 100, |_, p| 3. * p).unwrap();
        for z in [0., 115.34, 1000., 1421., 2000.] {
            let exact = 100. * (3_f64 * 9.80665 / 1e5 * (z - 1000.)).exp();
            assert!((profile.at(z) - exact).abs() < 1e-8);
        }
    }
}
