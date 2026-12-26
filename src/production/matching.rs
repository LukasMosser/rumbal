//! Reduced BHP solve shared by tank and native Darcy integrations.
use super::PRESSURE_TOLERANCE_PA;
use crate::{
    gathering::{GatheringReport, Network},
    multiphase::Fluid,
    tank::{connected, Components},
};
use std::collections::BTreeMap;

/// Reservoir trial and the matching surface result in the given well order.
pub struct PressureTrial<T, G = GatheringReport> {
    pub reservoir: T,
    pub gathering: G,
    pub rates: BTreeMap<String, Components>,
    pub residual: Vec<f64>,
    pub restriction: Vec<f64>,
}

/// Accepted trial, matched BHPs in well order and reservoir evaluation count.
pub type PressureMatch<T, G = GatheringReport> = (PressureTrial<T, G>, Vec<f64>, usize);

fn norm(r: &[f64]) -> f64 {
    r.iter().map(|x| x.abs()).fold(0.0, f64::max)
}

/// Damped Newton on the reduced BHP equations. The callback must evaluate
/// from the same accepted reservoir state for each trial. Each well supplies
/// its name and minimum BHP in Pa, or zero for an unrestricted or shut path.
pub fn match_pressures<T>(
    fluid: &Fluid,
    network: &Network,
    outlet: f64,
    wells: &[(&str, f64)],
    guesses: &[f64],
    reservoir_trial: impl FnMut(&[f64]) -> Result<(T, BTreeMap<String, Components>), String>,
) -> Result<PressureMatch<T>, String> {
    pressure_iteration(
        fluid,
        &network.wells,
        wells,
        guesses,
        reservoir_trial,
        |rates| network.solve(fluid, rates, outlet),
        |report, id| report.pressures_pa[id],
    )
}

pub(crate) fn pressure_iteration<T, G>(
    fluid: &Fluid,
    network_wells: &[String],
    wells: &[(&str, f64)],
    guesses: &[f64],
    mut reservoir_trial: impl FnMut(&[f64]) -> Result<(T, BTreeMap<String, Components>), String>,
    surface_trial: impl Fn(&BTreeMap<String, Components>) -> Result<G, String>,
    node_pressure: impl Fn(&G, &str) -> f64,
) -> Result<PressureMatch<T, G>, String> {
    let (min, max) = (fluid.min_pressure_pa, fluid.max_pressure_pa);
    if guesses.len() != wells.len()
        || wells.len() != network_wells.len()
        || wells.is_empty()
        || !guesses.iter().all(|p| (min..=max).contains(p))
        || wells.iter().enumerate().any(|(i, &(id, p))| {
            !network_wells.iter().any(|w| w == id)
                || wells[..i].iter().any(|w| w.0 == id)
                || (p != 0. && !(min..=max).contains(&p))
        })
    {
        return Err("inconsistent pressure matching wells, limits or guesses".into());
    }
    let mut count = 0;
    let mut evaluate = |b: &[f64]| -> Result<PressureTrial<T, G>, String> {
        count += 1;
        let (reservoir, rates) = reservoir_trial(b)?;
        let gathering = surface_trial(&rates)?;
        let mut residual = vec![];
        let mut restriction = vec![];
        for (i, &(id, floor)) in wells.iter().enumerate() {
            let required = node_pressure(&gathering, id);
            residual.push(b[i] - required.max(floor));
            restriction.push((floor - required).max(0.));
        }
        Ok(PressureTrial {
            reservoir,
            gathering,
            rates,
            residual,
            restriction,
        })
    };
    let mut x = guesses.to_vec();
    let n = x.len();
    let mut trial = evaluate(&x);
    // The supplied starting rate may put a pipe outside the subcritical
    // domain. Seek a feasible seed by reducing reservoir drawdown.
    for _ in 0..10 {
        if trial.is_ok() {
            break;
        }
        for p in &mut x {
            *p = 0.5 * (*p + max);
        }
        trial = evaluate(&x);
    }
    let mut current = trial?;
    let mut reopened = vec![false; n];
    for _ in 0..32 {
        let error = norm(&current.residual);
        if error <= PRESSURE_TOLERANCE_PA {
            return Ok((current, x, count));
        }
        let mut jac = vec![vec![0.0; n]; n];
        for j in 0..n {
            let h = (1e-5 * x[j]).max(0.1);
            let mut y = x.clone();
            let mut column = None;
            for sign in [1.0, -1.0] {
                y[j] = (x[j] + sign * h).clamp(min, max);
                if y[j] != x[j] {
                    if let Ok(next) = evaluate(&y) {
                        column = Some((next.residual, y[j] - x[j]));
                        break;
                    }
                }
            }
            let (r, step) = column
                .ok_or_else(|| format!("no feasible pressure perturbation for '{}'", wells[j].0))?;
            for i in 0..n {
                jac[i][j] = (r[i] - current.residual[i]) / step;
            }
        }
        let correction = connected::direction(jac, &current.residual)?;
        let mut alpha = 1.0;
        loop {
            let y: Vec<_> = x
                .iter()
                .zip(&correction)
                .map(|(p, d)| (p + alpha * d).clamp(min, max))
                .collect();
            if let Ok(next) = evaluate(&y) {
                // A static column has prescribed density. When drawdown
                // turns positive the flowing head can jump. Allow one
                // branch change per well before resuming descent.
                let mut changed = false;
                for (i, w) in wells.iter().enumerate() {
                    if !reopened[i]
                        && current.rates[w.0] == Components::default()
                        && next.rates[w.0] != Components::default()
                    {
                        reopened[i] = true;
                        changed = true;
                    }
                }
                if changed || norm(&next.residual) < error * (1.0 - 1e-4 * alpha) {
                    current = next;
                    x = y;
                    break;
                }
            }
            alpha *= 0.5;
            if alpha < 1e-8 {
                return Err(format!(
                    "well pressure matching stalled, residual {error:e} Pa"
                ));
            }
        }
    }
    Err(format!(
        "well pressure iteration limit, residual {:e} Pa",
        norm(&current.residual)
    ))
}
