//! Beggs–Brill holdup and two-phase wall correction, SI inputs.
//! The existing momentum integrator handles acceleration, including slip.
use super::{Pipe, GRAVITY};
use serde::Serialize;

#[derive(Clone, Copy, Debug, Serialize, PartialEq)]
#[serde(rename_all = "snake_case")]
pub enum Pattern {
    Segregated,
    Transition,
    Intermittent,
    Distributed,
}

pub(super) fn closure(
    pipe: &Pipe,
    speed: f64,
    x: f64,
    rho: f64,
    sigma: f64,
) -> Result<(Pattern, f64, f64), String> {
    let fr = speed * speed / (GRAVITY * pipe.diameter_m);
    let l1 = 316. * x.powf(0.302);
    let l2 = 0.0009252 * x.powf(-2.4684);
    let l3 = 0.1 * x.powf(-1.4516);
    let l4 = 0.5 * x.powf(-6.738);
    let pattern = if (x < 0.01 && fr < l1) || (x >= 0.01 && fr <= l2) {
        Pattern::Segregated
    } else if x >= 0.01 && fr < l3 {
        Pattern::Transition
    } else if (0.01..0.4).contains(&x) && fr <= l1 || x >= 0.4 && fr <= l4 {
        Pattern::Intermittent
    } else {
        Pattern::Distributed
    };
    let nlv = x * speed * (rho / (GRAVITY * sigma)).sqrt().sqrt();
    let sin = (1.8 * (pipe.rise_m / pipe.length_m).asin()).sin();
    let h = |a: f64, b: f64, c: f64, up: [f64; 4]| {
        let horizontal = (a * x.powf(b) * fr.powf(-c)).max(x);
        if sin == 0.0 {
            return horizontal;
        }
        let [d, e, f, g] = if sin < 0.0 {
            [4.70, -0.3692, 0.1244, -0.5056]
        } else {
            up
        };
        let coeff = ((1. - x) * (d.ln() + e * x.ln() + f * nlv.ln() + g * fr.ln())).max(0.);
        horizontal * (1. + coeff * (sin - sin.powi(3) / 3.))
    };
    let seg = || h(0.98, 0.4846, 0.0868, [0.011, -3.768, 3.539, -1.614]);
    let inter = || h(0.845, 0.5351, 0.0173, [2.96, 0.305, -0.4473, 0.0978]);
    let hl = match pattern {
        Pattern::Segregated => seg(),
        Pattern::Intermittent => inter(),
        Pattern::Transition => {
            let a = (l3 - fr) / (l3 - l2);
            a * seg() + (1. - a) * inter()
        }
        Pattern::Distributed => h(1.065, 0.5824, 0.0609, [1., 0., 0., 0.]),
    };
    if !hl.is_finite() || hl <= 0. || hl >= 1. {
        return Err("Beggs-Brill holdup outside mixed-phase range".into());
    }
    let y = x / (hl * hl);
    let z = y.ln();
    let s = if y > 1. && y < 1.2 {
        (2.2 * y - 1.2).ln()
    } else {
        z / (-0.0523 + 3.182 * z - 0.8725 * z * z + 0.01853 * z.powi(4))
    };
    let multiplier = s.exp();
    if !multiplier.is_finite() || multiplier <= 0. {
        return Err("invalid Beggs-Brill wall correction".into());
    }
    Ok((pattern, hl, multiplier))
}
