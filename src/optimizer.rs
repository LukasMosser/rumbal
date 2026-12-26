//! Exhaustive, open-loop control search over a finite production ensemble.
//! Every candidate starts with the original inventory and a fresh hydraulic solve.
use crate::{
    check_version, positive,
    production::{Mode, Period, Production, Step},
    tank::{connected::TankControl, Components},
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

pub const MAX_DECISIONS: usize = 64;
pub const MAX_CANDIDATES: usize = 4096;
pub const MAX_SCENARIO_RUNS: usize = 8192;
pub const MAX_TOTAL_STEPS: usize = 100_000;
const YEAR_S: f64 = 365.25 * 86_400.0;

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Optimize {
    pub schema_version: u32,
    pub production: Production,
    pub decisions: Vec<Decision>,
    pub scenarios: Vec<Scenario>,
    pub economics: Economics,
    pub objective: Objective,
    #[serde(default)]
    pub limits: Limits,
}

#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Objective {
    ExpectedNpv,
    WorstNpv,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Decision {
    pub id: String,
    /// One-based periods sharing the same choice.
    pub periods: Vec<usize>,
    pub choices: Vec<Choice>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Choice {
    pub id: String,
    pub separator_pressure_pa: Option<f64>,
    /// Replaces the full shut list when supplied.
    pub shut_wells: Option<Vec<String>>,
    /// Replaces the full injection list when supplied.
    pub controls: Option<Vec<TankControl>>,
}

impl Choice {
    fn apply(&self, schedule: &mut [Period], periods: &[usize]) {
        for &n in periods {
            let period = &mut schedule[n - 1];
            if let Some(value) = self.separator_pressure_pa {
                period.separator_pressure_pa = value;
            }
            if let Some(list) = &self.shut_wells {
                period.shut_wells.clone_from(list);
            }
            if let Some(list) = &self.controls {
                period.controls.clone_from(list);
            }
        }
    }
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Scenario {
    pub id: String,
    pub weight: f64,
    #[serde(default, deserialize_with = "crate::strict_json::unique_map")]
    pub well_connection_factors: BTreeMap<String, f64>,
    /// Optional alternative signed component netbacks.
    pub netback_per_sm3: Option<Components>,
}

#[derive(Debug, Clone, Copy, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Economics {
    pub netback_per_sm3: Components,
    pub injection_cost_per_sm3: Components,
    pub discount_rate_year_inv: f64,
}

#[derive(Debug, Clone, Copy, Default, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Limits {
    pub min_oil_sm3_s: Option<f64>,
    pub max_liquid_sm3_s: Option<f64>,
    pub max_water_sm3_s: Option<f64>,
    pub max_gas_sm3_s: Option<f64>,
    pub max_separator_gas_m3_s: Option<f64>,
    pub max_injection_sm3_s: Option<Components>,
    pub max_water_cut: Option<f64>,
    pub min_flowing_bhp_pa: Option<f64>,
    pub min_tank_pressure_pa: Option<f64>,
    pub max_tank_pressure_pa: Option<f64>,
    pub max_separator_change_pa: Option<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Outcome {
    /// All candidates resolved and at least one feasible.
    Optimal,
    Infeasible,
    /// A best known feasible candidate may still be available.
    Incomplete,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    Feasible,
    Infeasible,
    Failed,
}

#[derive(Debug, Serialize)]
pub struct OptimizeReport {
    pub outcome: Outcome,
    pub objective: Objective,
    pub feasible: usize,
    pub infeasible: usize,
    pub failed: usize,
    /// Zero-based index in candidates. First listed combination wins exact ties.
    pub best_index: Option<usize>,
    pub best_schedule: Option<Vec<Period>>,
    pub candidates: Vec<Candidate>,
}

#[derive(Debug, Serialize)]
pub struct Candidate {
    pub choices: BTreeMap<String, String>,
    pub status: Status,
    pub expected_npv: Option<f64>,
    pub worst_npv: Option<f64>,
    /// Only feasible candidates have a score.
    pub score: Option<f64>,
    pub scenarios: Vec<Forecast>,
}

#[derive(Debug, Serialize)]
pub struct Forecast {
    pub id: String,
    pub probability: f64,
    pub status: Status,
    pub failure: Option<String>,
    pub npv: Option<f64>,
    pub exported_sm3: Components,
    pub injected_sm3: Components,
    pub steps: Vec<CashFlow>,
}

#[derive(Debug, Serialize)]
pub struct CashFlow {
    pub time_s: f64,
    pub dt_s: f64,
    pub export_sm3_s: Components,
    pub injection_sm3_s: Components,
    pub net_cash: f64,
    pub discounted_cash: f64,
    pub violations: Vec<Violation>,
}

#[derive(Debug, Serialize)]
pub struct Violation {
    pub constraint: &'static str,
    pub location: String,
    pub value: f64,
    pub limit: f64,
}

fn nonnegative(name: &str, value: f64) -> Result<(), String> {
    if !value.is_finite() || value < 0.0 {
        return Err(format!("{name} must be finite and nonnegative"));
    }
    Ok(())
}

fn netbacks(values: Components) -> Result<(), String> {
    if values.values().iter().any(|v| !v.is_finite()) {
        return Err("component netbacks must be finite".into());
    }
    Ok(())
}

impl Limits {
    fn validate(&self) -> Result<(), String> {
        for x in [
            self.min_oil_sm3_s,
            self.max_liquid_sm3_s,
            self.max_water_sm3_s,
            self.max_gas_sm3_s,
            self.max_separator_gas_m3_s,
            self.max_separator_change_pa,
        ]
        .into_iter()
        .flatten()
        {
            nonnegative("rate or change limit", x)?;
        }
        for p in [
            self.min_flowing_bhp_pa,
            self.min_tank_pressure_pa,
            self.max_tank_pressure_pa,
        ]
        .into_iter()
        .flatten()
        {
            positive("pressure limit", p)?;
        }
        if self
            .min_tank_pressure_pa
            .zip(self.max_tank_pressure_pa)
            .is_some_and(|(a, b)| a > b)
        {
            return Err("minimum tank pressure exceeds maximum".into());
        }
        if self
            .max_water_cut
            .is_some_and(|x| !(0.0..=1.0).contains(&x))
        {
            return Err("max_water_cut must be a fraction in [0,1]".into());
        }
        if let Some(q) = self.max_injection_sm3_s {
            q.check("max_injection_sm3_s")?;
        }
        Ok(())
    }

    fn violations(
        &self,
        step: &Step,
        q: Components,
        injection: Components,
        previous: Option<f64>,
    ) -> Vec<Violation> {
        let mut violations = Vec::new();
        let mut check = |constraint, location: &str, value, limit: Option<f64>, min: bool| {
            if let Some(limit) = limit {
                let violated = if min { value < limit } else { value > limit };
                if violated {
                    violations.push(Violation {
                        constraint,
                        location: location.into(),
                        value,
                        limit,
                    });
                }
            }
        };
        let separator = &step.gathering.separator;
        let liquid = q.oil + q.water;
        check("min_oil_sm3_s", "field", q.oil, self.min_oil_sm3_s, true);
        check(
            "max_liquid_sm3_s",
            "field",
            liquid,
            self.max_liquid_sm3_s,
            false,
        );
        check(
            "max_water_sm3_s",
            "field",
            q.water,
            self.max_water_sm3_s,
            false,
        );
        check("max_gas_sm3_s", "field", q.gas, self.max_gas_sm3_s, false);
        check(
            "max_separator_gas_m3_s",
            "separator",
            separator.local_phase_rates_m3_s.gas,
            self.max_separator_gas_m3_s,
            false,
        );
        if liquid > 0.0 {
            check(
                "max_water_cut",
                "field",
                q.water / liquid,
                self.max_water_cut,
                false,
            );
        }
        if let Some(prior) = previous {
            check(
                "max_separator_change_pa",
                "separator",
                (separator.pressure_pa - prior).abs(),
                self.max_separator_change_pa,
                false,
            );
        }
        if let Some(cap) = self.max_injection_sm3_s {
            for ((name, value), limit) in ["oil", "water", "gas"]
                .into_iter()
                .zip(injection.values())
                .zip(cap.values())
            {
                check("max_injection_sm3_s", name, value, Some(limit), false);
            }
        }
        for tank in &step.reservoir.tanks {
            if !tank.aquifer {
                check(
                    "min_tank_pressure_pa",
                    &tank.id,
                    tank.state.pressure_pa,
                    self.min_tank_pressure_pa,
                    true,
                );
                check(
                    "max_tank_pressure_pa",
                    &tank.id,
                    tank.state.pressure_pa,
                    self.max_tank_pressure_pa,
                    false,
                );
            }
        }
        for (well, mode) in &step.modes {
            if matches!(mode, Mode::Flowing | Mode::BhpLimit) {
                check(
                    "min_flowing_bhp_pa",
                    well,
                    step.bhp_pa[well],
                    self.min_flowing_bhp_pa,
                    true,
                );
            }
        }
        violations
    }
}

/// Neumaier compensated sum. A small revenue between large, opposing
/// entries can decide the best schedule even when both large entries cancel.
#[derive(Default)]
struct CashSum {
    sum: f64,
    correction: f64,
}

impl CashSum {
    fn add(&mut self, value: f64) {
        let next = self.sum + value;
        self.correction += if self.sum.abs() >= value.abs() {
            (self.sum - next) + value
        } else {
            (value - next) + self.sum
        };
        self.sum = next;
    }

    fn total(&self) -> f64 {
        self.sum + self.correction
    }
}

fn cash_rate(q: Components, netback: Components, injection: Components, costs: Components) -> f64 {
    let mut sum = CashSum::default();
    for (rate, price) in q.values().into_iter().zip(netback.values()) {
        sum.add(rate * price);
    }
    for (rate, cost) in injection.values().into_iter().zip(costs.values()) {
        sum.add(-rate * cost);
    }
    sum.total()
}

impl Optimize {
    pub fn validate(&self) -> Result<(), String> {
        self.search_size().map(drop)
    }

    fn search_size(&self) -> Result<usize, String> {
        check_version(self.schema_version)?;
        self.production.validate()?;
        self.limits.validate()?;
        self.economics
            .injection_cost_per_sm3
            .check("injection_cost_per_sm3")?;
        nonnegative(
            "discount_rate_year_inv",
            self.economics.discount_rate_year_inv,
        )?;
        netbacks(self.economics.netback_per_sm3)?;
        if self.production.schedule.is_empty()
            || self.decisions.is_empty()
            || self.scenarios.is_empty()
        {
            return Err("optimization requires a schedule, decisions and scenarios".into());
        }
        if self.decisions.len() > MAX_DECISIONS {
            return Err("search exceeds 64 decision groups".into());
        }
        let mut ids = BTreeSet::new();
        let mut weight = 0.0;
        for s in &self.scenarios {
            if s.id.trim().is_empty() || !ids.insert(&s.id) {
                return Err("scenario ids must be nonempty and unique".into());
            }
            positive("scenario weight", s.weight)?;
            weight += s.weight;
            if let Some(values) = s.netback_per_sm3 {
                netbacks(values)?;
            }
            for (id, factor) in &s.well_connection_factors {
                let well = self
                    .production
                    .wells
                    .iter()
                    .find(|w| w.id == *id)
                    .ok_or_else(|| format!("scenario '{}' names unknown well '{id}'", s.id))?;
                positive("scaled connection_m3", well.connection_m3 * factor)?;
            }
        }
        positive("sum of scenario weights", weight)?;
        for s in &self.scenarios {
            positive("normalized probability", s.weight / weight)?;
        }

        let mut size = 1_usize;
        let mut ids = BTreeSet::new();
        let mut assigned = BTreeSet::new();
        for d in &self.decisions {
            if d.id.trim().is_empty()
                || !ids.insert(&d.id)
                || d.periods.is_empty()
                || d.choices.is_empty()
            {
                return Err("decisions need unique, nonempty ids, periods and choices".into());
            }
            size = size
                .checked_mul(d.choices.len())
                .filter(|&n| n <= MAX_CANDIDATES)
                .ok_or("search exceeds 4096 candidates")?;
            let mut alternatives = BTreeSet::new();
            let mut fields = BTreeSet::new();
            for c in &d.choices {
                if c.id.trim().is_empty() || !alternatives.insert(&c.id) {
                    return Err(format!(
                        "decision '{}' needs unique, nonempty choice ids",
                        d.id
                    ));
                }
                if c.separator_pressure_pa.is_some() {
                    fields.insert("separator_pressure_pa");
                }
                if c.shut_wells.is_some() {
                    fields.insert("shut_wells");
                }
                if c.controls.is_some() {
                    fields.insert("controls");
                }
            }
            if fields.is_empty() {
                return Err(format!("decision '{}' changes no operating field", d.id));
            }
            for &n in &d.periods {
                if n == 0 || n > self.production.schedule.len() {
                    return Err(format!("invalid one-based period {n}"));
                }
                for &field in &fields {
                    if !assigned.insert((n, field)) {
                        return Err(format!("overlapping decision for {field} in period {n}"));
                    }
                }
            }
        }
        let runs = size
            .checked_mul(self.scenarios.len())
            .filter(|&n| n <= MAX_SCENARIO_RUNS)
            .ok_or("search exceeds 8192 scenario runs")?;
        let steps: usize = self
            .production
            .schedule
            .iter()
            .map(|p| p.steps as usize)
            .sum();
        if steps > MAX_TOTAL_STEPS / runs {
            return Err("search exceeds 100000 total simulation steps".into());
        }
        // Operating fields have independent declaration checks and no shared
        // owners. Invalid alternatives are input errors, not failed forecasts.
        for d in &self.decisions {
            for choice in &d.choices {
                let mut trial = self.production.clone();
                choice.apply(&mut trial.schedule, &d.periods);
                trial
                    .validate()
                    .map_err(|e| format!("decision '{}', choice '{}': {e}", d.id, choice.id))?;
            }
        }
        Ok(size)
    }

    fn forecast(&self, schedule: &[Period], s: &Scenario, probability: f64) -> Forecast {
        let mut result = Forecast {
            id: s.id.clone(),
            probability,
            status: Status::Feasible,
            failure: None,
            npv: None,
            exported_sm3: Components::default(),
            injected_sm3: Components::default(),
            steps: vec![],
        };
        let mut model = self.production.clone();
        model.schedule.clone_from_slice(schedule);
        for well in &mut model.wells {
            if let Some(factor) = s.well_connection_factors.get(&well.id) {
                well.connection_m3 *= factor;
            }
        }
        let netback = s.netback_per_sm3.unwrap_or(self.economics.netback_per_sm3);
        let mut npv = CashSum::default();
        let mut previous = None;
        let mut previous_time = 0.0;
        let mut sim = match model.start() {
            Ok(sim) => sim,
            Err(error) => return result.failed(error),
        };
        for (i, period) in model.schedule.iter().enumerate() {
            for k in 1..=period.steps {
                let step = match sim.advance(period) {
                    Ok(step) => step,
                    Err(e) => return result.failed(format!("period {}, step {k}: {e}", i + 1)),
                };
                if !step.time_s.is_finite() || step.time_s <= previous_time {
                    return result.failed(format!("period {}, step {k}: invalid end time", i + 1));
                }
                previous_time = step.time_s;
                let sep = &step.gathering.separator;
                let q = sep.oil_sm3_s + sep.water_sm3_s + sep.gas_sm3_s;
                let injection = step
                    .reservoir
                    .tanks
                    .iter()
                    .fold(Components::default(), |sum, t| {
                        sum + t.state.injection_sm3_s
                    });
                let net_cash = step.dt_s
                    * cash_rate(q, netback, injection, self.economics.injection_cost_per_sm3);
                let discount =
                    (-self.economics.discount_rate_year_inv * (step.time_s / YEAR_S)).exp();
                if discount == 0.0 {
                    return result.failed(format!(
                        "period {}, step {k}: discount factor underflow",
                        i + 1
                    ));
                }
                let discounted_cash = net_cash * discount;
                npv.add(discounted_cash);
                if !npv.total().is_finite() || !(q.oil + q.water).is_finite() {
                    return result.failed(format!(
                        "period {}, step {k}: nonfinite economics or rate",
                        i + 1
                    ));
                }
                let violations = self.limits.violations(&step, q, injection, previous);
                if !violations.is_empty() {
                    result.status = Status::Infeasible;
                }
                previous = Some(sep.pressure_pa);
                result.exported_sm3 = step.exported_sm3;
                result.injected_sm3 = step.reservoir.injected_sm3;
                result.steps.push(CashFlow {
                    time_s: step.time_s,
                    dt_s: step.dt_s,
                    export_sm3_s: q,
                    injection_sm3_s: injection,
                    net_cash,
                    discounted_cash,
                    violations,
                });
            }
        }
        result.npv = Some(npv.total());
        result
    }

    pub fn run(&self) -> Result<OptimizeReport, String> {
        let size = self.search_size()?;
        let total_weight: f64 = self.scenarios.iter().map(|s| s.weight).sum();
        let mut result = OptimizeReport {
            objective: self.objective,
            outcome: Outcome::Infeasible,
            best_index: None,
            best_schedule: None,
            candidates: Vec::with_capacity(size),
            feasible: 0,
            infeasible: 0,
            failed: 0,
        };
        let mut best = f64::NEG_INFINITY;
        for index in 0..size {
            let mut schedule = self.production.schedule.clone();
            let mut choices = BTreeMap::new();
            let mut cursor = index;
            for d in self.decisions.iter().rev() {
                let c = &d.choices[cursor % d.choices.len()];
                cursor /= d.choices.len();
                c.apply(&mut schedule, &d.periods);
                choices.insert(d.id.clone(), c.id.clone());
            }
            let scenarios: Vec<_> = self
                .scenarios
                .iter()
                .map(|s| self.forecast(&schedule, s, s.weight / total_weight))
                .collect();
            let status = if scenarios.iter().any(|s| s.status == Status::Failed) {
                result.failed += 1;
                Status::Failed
            } else if scenarios.iter().any(|s| s.status == Status::Infeasible) {
                result.infeasible += 1;
                Status::Infeasible
            } else {
                result.feasible += 1;
                Status::Feasible
            };
            let expected_npv = scenarios
                .iter()
                .try_fold(CashSum::default(), |mut sum, s| {
                    sum.add(s.npv? * s.probability);
                    Some(sum)
                })
                .map(|sum| sum.total());
            if expected_npv.is_some_and(|v| !v.is_finite()) {
                return Err("nonfinite weighted objective".into());
            }
            let worst_npv = expected_npv.map(|_| {
                scenarios
                    .iter()
                    .filter_map(|s| s.npv)
                    .fold(f64::INFINITY, f64::min)
            });
            let score = if status == Status::Feasible {
                match self.objective {
                    Objective::ExpectedNpv => expected_npv,
                    Objective::WorstNpv => worst_npv,
                }
            } else {
                None
            };
            if let Some(value) = score {
                if value > best {
                    best = value;
                    result.best_index = Some(index);
                    result.best_schedule = Some(schedule);
                }
            }
            result.candidates.push(Candidate {
                choices,
                status,
                expected_npv,
                worst_npv,
                score,
                scenarios,
            });
        }
        result.outcome = if result.failed > 0 {
            Outcome::Incomplete
        } else if result.feasible > 0 {
            Outcome::Optimal
        } else {
            Outcome::Infeasible
        };
        Ok(result)
    }
}

impl Forecast {
    fn failed(mut self, message: String) -> Self {
        self.failure = Some(message);
        self.status = Status::Failed;
        self
    }
}
