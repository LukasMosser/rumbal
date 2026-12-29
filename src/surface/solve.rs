//! Eliminate component conservation by a forward sweep and node pressures
//! by a reverse sweep. The only unknowns are independent splitter fractions.
use super::{Junction, SurfaceLink, SurfaceLinkReport, SurfaceNetwork, SurfaceReport};
use crate::{
    gathering::{audit, mass, SeparatorReport},
    multiphase::Fluid,
    tank::{connected::direction, Components},
};
use std::collections::{BTreeMap, BTreeSet};

const LOOP_TOLERANCE_PA: f64 = 1e-7;
const LIMIT_MARGIN: f64 = 1.0 + 1e-12;

impl SurfaceLink {
    fn evaluate(
        &self,
        fluid: &Fluid,
        q: Components,
        fraction: f64,
        downstream: f64,
        exponent: Option<f64>,
    ) -> Result<(f64, SurfaceLinkReport), String> {
        let (pipe_out, sonic) = match (&self.choke, exponent) {
            (Some(c), Some(k)) if c.heat_capacity_ratio.is_none() => {
                c.mixture_upstream(fluid, q, downstream, k)?
            }

            (Some(c), _) => c.upstream(fluid, q, downstream)?,
            (None, _) => (downstream, false),
        };
        let traverse = self.pipe.traverse(fluid, q, pipe_out)?;
        let machine = self
            .machine
            .as_ref()
            .map(|m| m.drive(fluid, q, traverse.inlet_pressure_pa))
            .transpose()?;
        let inlet = machine
            .as_ref()
            .map_or(traverse.inlet_pressure_pa, |m| m.suction_pressure_pa);
        Ok((
            inlet,
            SurfaceLinkReport {
                from: self.from.clone(),
                to: self.to.clone(),
                fraction,
                rate_sm3_s: q,
                mass_kg_s: mass(fluid.density_kg_m3, q)?,
                machine,
                traverse,
                choke_drop_pa: pipe_out - downstream,
                sonic,
                capacity_active: false,
                regulator_drop_pa: 0.0,
                pressure_error_pa: 0.0,
            },
        ))
    }
}

struct Split<'a> {
    node: &'a Junction<'a>,
    free: Vec<usize>,
    capped: Vec<usize>,
    // Index of the first free fraction. The final fraction closes the sum.
    start: usize,
}

struct Trial {
    pressures: BTreeMap<String, f64>,
    mixed: BTreeMap<String, Components>,
    reports: BTreeMap<String, SurfaceLinkReport>,
    residuals: Vec<f64>,
}

fn norm(r: &[f64]) -> f64 {
    r.iter().map(|x| x.abs()).fold(0.0, f64::max)
}

impl SurfaceNetwork {
    fn evaluate(
        &self,
        fluid: &Fluid,
        feeds: &BTreeMap<String, Components>,
        outlet: f64,
        exponent: Option<f64>,
        splits: &[Split<'_>],
        x: &[f64],
    ) -> Result<Trial, String> {
        let mut mixed = feeds.clone();
        for lift in &self.gas_lift {
            let q = mixed.entry(lift.node.clone()).or_default();
            *q = *q + lift.feed();
            q.check(&lift.node)?;
        }
        let mut fractions = vec![0.0; self.links.len()];
        for split in splits {
            let node = split.node;
            let q = mixed[node.id];
            let total = mass(fluid.density_kg_m3, q)?;
            let mut available = 1.0;
            for &i in &split.capped {
                fractions[i] = self.links[i].max_mass_rate_kg_s.unwrap() / total;
                available -= fractions[i];
            }
            if available <= 0.0 {
                return Err(format!("inconsistent active limits at '{}'", node.id));
            }
            let mut last = 1.0;
            let (&dependent, independent) = split.free.split_last().unwrap();
            for (j, &i) in independent.iter().enumerate() {
                let share = x[split.start + j];
                last -= share;
                fractions[i] = available * share;
            }
            fractions[dependent] = available * last;
            let mut outgoing = Components::default();
            for &i in &node.outlets {
                let edge = &self.links[i];
                if !(fractions[i] > 0.0 && fractions[i] <= 1.0) {
                    return Err(format!("nonpositive or invalid split at '{}'", node.id));
                }
                let flow = q * fractions[i];
                outgoing = outgoing + flow;
                let received = mixed.entry(edge.to.clone()).or_default();
                *received = *received + flow;
                received.check(&edge.to)?;
            }
            audit(q, outgoing)?;
        }

        let mut pressures = BTreeMap::from([(self.separator.clone(), outlet)]);
        let mut reports = BTreeMap::new();
        let mut required = vec![0.0; self.links.len()];
        let mut residuals = vec![0.0; x.len()];
        for split in splits.iter().rev() {
            let node = split.node;
            let q = mixed[node.id];
            for &i in &node.outlets {
                let e = &self.links[i];
                let (p, report) = e
                    .evaluate(
                        fluid,
                        q * fractions[i],
                        fractions[i],
                        pressures[&e.to],
                        exponent,
                    )
                    .map_err(|err| format!("surface link '{}': {err}", e.id))?;
                required[i] = p;
                reports.insert(e.id.clone(), report);
            }
            let (&dependent, independent) = split.free.split_last().unwrap();
            let p = required[dependent];
            pressures.insert(node.id.to_owned(), p);
            for (j, &i) in independent.iter().enumerate() {
                // No composition is defined in a static loop. Fix equal
                // shares of zero, and require equal hydrostatic heads.
                let k = split.start + j;
                residuals[k] = if q == Components::default() {
                    if (required[i] - p).abs() > LOOP_TOLERANCE_PA {
                        return Err(format!("inconsistent static heads at '{}'", node.id));
                    }
                    x[k] - 1.0 / split.free.len() as f64
                } else {
                    required[i] - p
                };
            }
            for &i in &split.capped {
                let report = reports.get_mut(&self.links[i].id).unwrap();
                report.capacity_active = true;
                report.regulator_drop_pa = p - required[i];
            }
        }
        Ok(Trial {
            pressures,
            mixed,
            reports,
            residuals,
        })
    }

    /// Solve at prescribed positive-direction well component rates. The
    /// surface network and input streams are immutable across trial solves.
    pub fn solve(
        &self,
        fluid: &Fluid,
        rates: &BTreeMap<String, Components>,
        separator_pressure_pa: f64,
    ) -> Result<SurfaceReport, String> {
        self.solve_with(fluid, rates, separator_pressure_pa, None)
    }

    /// Opt in to frozen-mixture chokes on all restrictions without an
    /// explicit dry-gas exponent. The default solve keeps strict phase checks.
    pub fn solve_multiphase(
        &self,
        fluid: &Fluid,
        rates: &BTreeMap<String, Components>,
        separator_pressure_pa: f64,
        gas_exponent: f64,
    ) -> Result<SurfaceReport, String> {
        super::steady::exponent(gas_exponent)?;
        self.solve_with(fluid, rates, separator_pressure_pa, Some(gas_exponent))
    }

    fn solve_with(
        &self,
        fluid: &Fluid,
        rates: &BTreeMap<String, Components>,
        separator_pressure_pa: f64,
        exponent: Option<f64>,
    ) -> Result<SurfaceReport, String> {
        let nodes = self.check_inputs(fluid, rates, separator_pressure_pa)?;
        let mut active = BTreeSet::new();
        let mut weights: Vec<_> = self
            .links
            .iter()
            .map(|e| e.initial_weight.unwrap_or(1.0))
            .collect();
        let mut iterations = 0;
        let mut retries = BTreeSet::new();
        for changes in 0..=4 * self.links.len() {
            let mut x = Vec::new();
            let mut splits = Vec::new();
            for node in &nodes {
                let (capped, free): (Vec<_>, Vec<_>) = node
                    .outlets
                    .iter()
                    .copied()
                    .partition(|i| active.contains(i));
                let start = x.len();
                let sum: f64 = free.iter().map(|&i| weights[i]).sum();
                for &i in free.iter().take(free.len() - 1) {
                    x.push(weights[i] / sum);
                }
                splits.push(Split {
                    node,
                    free,
                    capped,
                    start,
                });
            }
            let eval = |v: &[f64]| {
                self.evaluate(fluid, rates, separator_pressure_pa, exponent, &splits, v)
            };
            let mut trial = eval(&x)?;
            let status = converge(x, eval, &mut trial, &mut iterations);
            for (i, e) in self.links.iter().enumerate() {
                weights[i] = trial.reports[&e.id].fraction;
            }
            if let Err(err) = status {
                // Preserve the feasible split as a seed only. No partial
                // solution is eligible for the final report.
                let i = self
                    .retry_limit(&splits, &trial, &active, &mut retries)
                    .ok_or(err)?;
                active.insert(i);
                continue;
            }

            // A limiting valve may only dissipate pressure. Re-open one
            // valve with the wrong sign before admitting a new active limit.
            let release = splits.iter().flat_map(|s| &s.capped).find(|&&i| {
                trial.reports[&self.links[i].id].regulator_drop_pa < -LOOP_TOLERANCE_PA
            });
            if let Some(i) = release {
                active.remove(i);
                continue;
            }
            let mut bind = None;
            for split in &splits {
                for &i in &split.free {
                    let e = &self.links[i];
                    let flow = trial.reports[&e.id].mass_kg_s;
                    if let Some(cap) = e.max_mass_rate_kg_s {
                        if flow > cap * LIMIT_MARGIN {
                            if split.free.len() == 1 {
                                return Err(format!(
                                    "insufficient capacity at '{}'",
                                    split.node.id
                                ));
                            }
                            bind = Some(i);
                            break;
                        }
                    }
                }
                if bind.is_some() {
                    break;
                }
            }
            if let Some(i) = bind {
                active.insert(i);
                continue;
            }
            return self.finish(fluid, rates, trial, iterations, changes);
        }
        Err("surface flow regulator active set did not converge".into())
    }

    // A strong pump can prevent *any* positive open-valve split. On
    // failure, try a valve on a route that requires less upstream pressure
    // than its neighbors. The new active set must still satisfy the full
    // equations, including the nonnegative pressure drop check.
    fn retry_limit(
        &self,
        splits: &[Split<'_>],
        trial: &Trial,
        active: &BTreeSet<usize>,
        tried: &mut BTreeSet<(BTreeSet<usize>, usize)>,
    ) -> Option<usize> {
        if norm(&trial.residuals) <= LOOP_TOLERANCE_PA {
            // An indeterminate split cannot be resolved by forcing a limit.
            return None;
        }
        for split in splits {
            let free = &split.free;
            if free.len() == 1 {
                continue;
            }
            let available: f64 = free
                .iter()
                .map(|&i| trial.reports[&self.links[i].id].mass_kg_s)
                .sum();
            // Required pressure relative to the last free route, whose
            // own residual is zero. Static splits have zero available mass.
            let errors = &trial.residuals[split.start..split.start + free.len() - 1];
            let highest = errors.iter().copied().fold(0.0, f64::max);
            for (&i, loss) in free.iter().zip(errors.iter().copied().chain([0.0])) {
                if self.links[i]
                    .max_mass_rate_kg_s
                    .is_some_and(|cap| cap < available)
                    && highest - loss > LOOP_TOLERANCE_PA
                    && tried.insert((active.clone(), i))
                {
                    return Some(i);
                }
            }
        }
        None
    }

    fn finish(
        &self,
        fluid: &Fluid,
        rates: &BTreeMap<String, Components>,
        trial: Trial,
        iterations: usize,
        changes: usize,
    ) -> Result<SurfaceReport, String> {
        let Trial {
            pressures,
            mixed,
            mut reports,
            ..
        } = trial;
        let mut gas_lift = BTreeMap::new();
        for lift in &self.gas_lift {
            gas_lift.insert(
                lift.node.clone(),
                lift.inject(fluid, pressures[&lift.node])?,
            );
        }
        let mut power: f64 = gas_lift
            .values()
            .filter_map(|l| l.compressor.as_ref())
            .map(|c| c.shaft_power_w)
            .sum();
        let mut max_error: f64 = 0.0;
        for r in reports.values_mut() {
            r.regulator_drop_pa = r.regulator_drop_pa.max(0.0);
            let gain = if let Some(m) = &r.machine {
                power += m.shaft_power_w;
                m.pressure_gain_pa
            } else {
                0.0
            };
            let t = &r.traverse;
            r.pressure_error_pa = pressures[&r.from] - pressures[&r.to] + gain
                - r.regulator_drop_pa
                - t.gravity_pa
                - t.friction_pa
                - t.acceleration_pa
                - r.choke_drop_pa;
            if !r.pressure_error_pa.is_finite()
                || r.pressure_error_pa.abs() > 2.0 * LOOP_TOLERANCE_PA + t.residual_pa.abs()
            {
                return Err(format!(
                    "unresolved surface pressure balance from '{}'",
                    r.from
                ));
            }
            max_error = max_error
                .max(r.pressure_error_pa.abs())
                .max(t.max_segment_residual_pa);
        }
        if !power.is_finite()
            || self
                .max_shaft_power_w
                .is_some_and(|limit| power > limit * LIMIT_MARGIN)
        {
            return Err("surface shaft power exceeds capacity".into());
        }
        let separator =
            SeparatorReport::flash(fluid, mixed[&self.separator], pressures[&self.separator])?;
        if self
            .max_separator_mass_kg_s
            .is_some_and(|limit| separator.mass_kg_s > limit * LIMIT_MARGIN)
        {
            return Err("separator mass rate exceeds capacity".into());
        }
        let well_feed_sm3_s = rates
            .values()
            .copied()
            .fold(Components::default(), |a, b| a + b);
        let lift_gas_sm3_s = gas_lift.values().map(|x| x.gas_sm3_s).sum();
        let feed = well_feed_sm3_s
            + Components {
                gas: lift_gas_sm3_s,
                ..Components::default()
            };
        let products = separator.oil_sm3_s + separator.water_sm3_s + separator.gas_sm3_s;
        let balance_error_sm3_s = audit(feed, products)?;
        let m = mass(fluid.density_kg_m3, feed)?;
        let mass_error_kg_s = mass(fluid.density_kg_m3, products)? - m;
        if mass_error_kg_s.abs() > 1e-11 * m {
            return Err("surface mass imbalance".into());
        }
        Ok(SurfaceReport {
            pressures_pa: pressures,
            rates_sm3_s: mixed,
            links: reports,
            gas_lift,
            shaft_power_w: power,
            well_feed_sm3_s,
            lift_gas_sm3_s,
            separator,
            balance_error_sm3_s,
            mass_error_kg_s,
            max_abs_pressure_error_pa: max_error,
            iterations,
            active_set_changes: changes,
        })
    }
}

fn converge(
    mut x: Vec<f64>,
    eval: impl Fn(&[f64]) -> Result<Trial, String>,
    trial: &mut Trial,
    iterations: &mut usize,
) -> Result<(), String> {
    let n = x.len();
    for iter in 0..=40 {
        let error = norm(&trial.residuals);
        if iter == 40 && error > LOOP_TOLERANCE_PA {
            break;
        }
        let mut jac = vec![vec![0.0; n]; n];
        for j in 0..n {
            let mut y = x.clone();
            let mut step = 1e-5;
            let mut column = None;
            for _ in 0..10 {
                for sign in [1.0, -1.0] {
                    y[j] = x[j] + sign * step;
                    if let Ok(next) = eval(&y) {
                        column = Some((next.residuals, y[j] - x[j]));
                        break;
                    }
                }
                if column.is_some() {
                    break;
                }
                step *= 0.1;
            }
            let (r, h) = column.ok_or("no feasible surface split perturbation")?;
            for i in 0..n {
                jac[i][j] = (r[i] - trial.residuals[i]) / h;
            }
        }
        // Equal route pressures alone cannot determine the split between
        // two lossless paths. Check local rank even for a zero residual at
        // the initial guess, so initial weights cannot silently select a rate.
        let delta = direction(jac, &trial.residuals)
            .map_err(|e| format!("indeterminate surface split: {e}"))?;
        if error <= LOOP_TOLERANCE_PA {
            return Ok(());
        }
        *iterations += 1;
        let mut alpha = 1.0;
        loop {
            let y: Vec<_> = x.iter().zip(&delta).map(|(v, d)| v + alpha * d).collect();
            if let Ok(next) = eval(&y) {
                if norm(&next.residuals) < error * (1.0 - 1e-4 * alpha) {
                    *trial = next;
                    x = y;
                    break;
                }
            }
            alpha *= 0.5;
            if alpha < 1e-9 {
                return Err(format!(
                    "surface split stalled at {error:e} Pa, check flow directions"
                ));
            }
        }
    }
    Err(format!(
        "surface iteration limit, residual {:e} Pa",
        norm(&trial.residuals)
    ))
}
