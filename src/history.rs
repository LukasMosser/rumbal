//! Bounded nonlinear history matching in dimensionless coordinates.
//! Observation and prior standard deviations are known and independent.
use crate::{check_version, positive, Case};
use serde::{Deserialize, Serialize};
use serde_json::Value;

type Matrix = Vec<Vec<f64>>;

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HistoryMatch {
    pub schema_version: u32,
    #[serde(deserialize_with = "crate::strict_json::unique_value")]
    pub model: Value,
    pub parameters: Vec<Parameter>,
    pub observations: Vec<Observation>,
    #[serde(default)]
    pub forecasts: Vec<String>,
    #[serde(default = "iterations")]
    pub max_iterations: usize,
}
fn iterations() -> usize {
    80
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Parameter {
    pub path: String,
    pub lower: f64,
    pub upper: f64,
    #[serde(default)]
    pub prior: Option<Prior>,
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Prior {
    pub mean: f64,
    pub sigma: f64,
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Observation {
    pub path: String,
    pub measured: f64,
    pub sigma: f64,
    #[serde(default)]
    pub holdout: bool,
}

#[derive(Debug, Serialize)]
pub struct Prediction {
    pub path: String,
    pub predicted: f64,
    pub standardized_residual: f64,
    pub holdout: bool,
}

#[derive(Debug, Serialize)]
pub struct Forecast {
    pub path: String,
    pub predicted: f64,
    pub standard_error: Option<f64>,
}

#[derive(Debug, Serialize)]
pub struct MatchReport {
    pub fitted_model: Value,
    pub parameters: Vec<String>,
    pub active_bounds: Vec<String>,
    pub observations: Vec<Prediction>,
    pub forecasts: Vec<Forecast>,
    pub iterations: usize,
    pub converged: bool,
    pub evaluations: usize,
    pub invalid_evaluations: usize,
    pub initial_chi_square: f64,
    pub data_chi_square: f64,
    pub prior_chi_square: f64,
    pub holdout_chi_square: f64,
    pub data_rank: usize,
    pub covariance: Option<Matrix>,
}

fn number(model: &Value, path: &str) -> Result<f64, String> {
    model
        .pointer(path)
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite())
        .ok_or_else(|| format!("expected finite numeric JSON pointer {path}"))
}

fn norm2(x: &[f64]) -> f64 {
    x.iter().map(|v| v * v).sum()
}
fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn gram(columns: &Matrix) -> Matrix {
    columns
        .iter()
        .map(|x| columns.iter().map(|y| dot(x, y)).collect())
        .collect()
}

// Pivoted elimination on the normalized information matrix. Small pivots
// deliberately suppress uncertainty estimates for ill-conditioned matches.
fn inverse(mut a: Matrix) -> (usize, Option<Matrix>) {
    let n = a.len();
    // Equilibrate each parameter separately so that differences in
    // measurement precision cannot suppress independently observable columns.
    let scales: Vec<_> = a
        .iter()
        .enumerate()
        .map(|(i, r)| if r[i] > 0. { r[i].sqrt() } else { 1. })
        .collect();
    for (i, row) in a.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            *v = (*v / scales[i]) / scales[j];
        }
    }
    let mut inv = vec![vec![0.; n]; n];
    for (i, row) in inv.iter_mut().enumerate() {
        row[i] = 1.;
    }
    let scale = a
        .iter()
        .enumerate()
        .map(|(i, row)| row[i].abs())
        .fold(0., f64::max);
    let mut rank = 0;
    for j in 0..n {
        let pivot = (rank..n)
            .max_by(|i, k| a[*i][j].abs().total_cmp(&a[*k][j].abs()))
            .unwrap();
        if a[pivot][j].abs() <= scale * 1e-12 {
            continue;
        }
        a.swap(rank, pivot);
        inv.swap(rank, pivot);
        let d = a[rank][j];
        for k in 0..n {
            a[rank][k] /= d;
            inv[rank][k] /= d;
        }
        for i in 0..n {
            if i == rank {
                continue;
            }
            let v = a[i][j];
            for k in 0..n {
                a[i][k] -= v * a[rank][k];
                inv[i][k] -= v * inv[rank][k];
            }
        }
        rank += 1;
    }
    for (i, row) in inv.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            *v = (*v / scales[i]) / scales[j];
        }
    }
    (
        rank,
        (rank == n && inv.iter().flatten().all(|x| x.is_finite())).then_some(inv),
    )
}

struct Sample {
    residuals: Vec<f64>,
    forecasts: Vec<f64>,
    observations: Vec<Prediction>,
    data_len: usize,
    model: Value,
}

#[derive(Default)]
struct Counter {
    calls: usize,
    invalid: usize,
}

impl Parameter {
    fn span(&self) -> f64 {
        self.upper - self.lower
    }
    fn at(&self, x: f64) -> f64 {
        if x == 1. {
            self.upper
        } else {
            self.lower + x * self.span()
        }
    }
}

impl HistoryMatch {
    fn initialize(&self) -> Result<Vec<f64>, String> {
        check_version(self.schema_version)?;
        let kind = self.model["kind"].as_str().ok_or("missing model kind")?;
        if matches!(kind, "history_match" | "optimize") {
            return Err("history matching requires a forward model".into());
        }
        if !(1..=32).contains(&self.parameters.len()) || !(1..=300).contains(&self.max_iterations) {
            return Err("require 1 to 32 parameters and 1 to 300 iterations".into());
        }
        if !self.observations.iter().any(|o| !o.holdout) {
            return Err("need at least one fitted observation".into());
        }
        for o in &self.observations {
            positive("measurement sigma", o.sigma)?;
            if !o.measured.is_finite() {
                return Err("nonfinite measurement".into());
            }
        }
        let mut x = Vec::new();
        for (i, p) in self.parameters.iter().enumerate() {
            positive("parameter span", p.span())?;
            if self.parameters[..i].iter().any(|q| q.path == p.path)
                || p.path.ends_with("/schema_version")
            {
                return Err(format!("duplicate or reserved parameter {}", p.path));
            }
            let value = number(&self.model, &p.path)?;
            if !(p.lower..=p.upper).contains(&value) {
                return Err(format!("initial {} outside bounds", p.path));
            }
            if let Some(q) = &p.prior {
                positive("prior sigma", q.sigma)?;
                if !q.mean.is_finite() {
                    return Err("nonfinite prior mean".into());
                }
            }
            x.push((value - p.lower) / p.span());
        }
        Ok(x)
    }
    fn sample(&self, x: &[f64], counter: &mut Counter) -> Result<Sample, String> {
        counter.calls += 1;
        let mut model = self.model.clone();
        let mut priors = vec![];
        for (p, &v) in self.parameters.iter().zip(x) {
            let y = p.at(v);
            *model.pointer_mut(&p.path).ok_or("bad parameter path")? = Value::from(y);
            if let Some(q) = &p.prior {
                priors.push((y - q.mean) / q.sigma);
            }
        }
        let case: Case = serde_json::from_value(model.clone()).map_err(|e| e.to_string())?;
        let report = serde_json::to_value(case.run()?).map_err(|e| e.to_string())?;
        let mut observations = Vec::new();
        let mut residuals = Vec::new();
        for o in &self.observations {
            let predicted = number(&report, &o.path)?;
            let standardized_residual = (predicted - o.measured) / o.sigma;
            if !standardized_residual.powi(2).is_finite() {
                return Err("measurement residual overflow".into());
            }
            if !o.holdout {
                residuals.push(standardized_residual);
            }
            observations.push(Prediction {
                path: o.path.clone(),
                predicted,
                standardized_residual,
                holdout: o.holdout,
            });
        }
        let data_len = residuals.len();
        residuals.extend(priors);
        if !norm2(&residuals).is_finite() {
            return Err("weighted objective overflow".into());
        }
        let forecasts = self
            .forecasts
            .iter()
            .map(|path| number(&report, path))
            .collect::<Result<_, _>>()?;
        Ok(Sample {
            residuals,
            forecasts,
            observations,
            data_len,
            model,
        })
    }
    pub fn validate(&self) -> Result<(), String> {
        self.sample(&self.initialize()?, &mut Counter::default())
            .map(drop)
    }

    fn derivative(
        &self,
        x: &[f64],
        base: &Sample,
        counter: &mut Counter,
    ) -> Result<(Matrix, Matrix), String> {
        let mut jac = vec![];
        let mut sensitivity = vec![];
        for i in 0..x.len() {
            let mut perturb = |h: f64| {
                let mut t = x.to_vec();
                t[i] = (t[i] + h).clamp(0., 1.);
                if t[i] == x[i] {
                    return None;
                }
                match self.sample(&t, counter) {
                    Ok(s) => Some((t[i], s)),
                    Err(_) => {
                        counter.invalid += 1;
                        None
                    }
                }
            };
            let (mut a, mut b) = (None, None);
            for h in [1e-5, 1e-6, 1e-7] {
                a = perturb(-h);
                b = perturb(h);
                if a.is_some() || b.is_some() {
                    break;
                }
            }
            let (lo, l) = a.as_ref().map_or((x[i], base), |(v, s)| (*v, s));
            let (hi, r) = b.as_ref().map_or((x[i], base), |(v, s)| (*v, s));
            if hi <= lo {
                return Err(format!(
                    "no feasible derivative for {}",
                    self.parameters[i].path
                ));
            }
            let slope = |p: &[f64], q: &[f64]| {
                p.iter()
                    .zip(q)
                    .map(|(x, y)| (y - x) / (hi - lo))
                    .collect::<Vec<_>>()
            };
            jac.push(slope(&l.residuals, &r.residuals));
            sensitivity.push(slope(&l.forecasts, &r.forecasts));
        }
        if jac
            .iter()
            .chain(&sensitivity)
            .flatten()
            .any(|q| !q.powi(2).is_finite())
        {
            return Err("nonfinite sensitivity".into());
        }
        Ok((jac, sensitivity))
    }
    /// Minimize the sum of weighted squared errors. A non-converged
    /// best iterate is retained but never given uncertainty intervals.
    pub fn run(&self) -> Result<MatchReport, String> {
        let mut x = self.initialize()?;
        let mut count = Counter::default();
        let mut state = self.sample(&x, &mut count)?;
        let initial_chi_square = norm2(&state.residuals);
        let mut converged = false;
        let mut lambda = 1e-3;
        let mut steps = 0;
        let (jac, sensitivity) = loop {
            let (j, f) = self.derivative(&x, &state, &mut count)?;
            let mut g: Vec<_> = j.iter().map(|v| dot(v, &state.residuals)).collect();
            let mut h = gram(&j);
            if g.iter().chain(h.iter().flatten()).any(|v| !v.is_finite()) {
                return Err("weighted normal equations overflow".into());
            }
            let objective = norm2(&state.residuals);
            let mut gradient: f64 = 0.;
            for i in 0..x.len() {
                if (x[i] == 0. && g[i] > 0.) || (x[i] == 1. && g[i] < 0.) {
                    g[i] = 0.;
                    h[i].fill(0.);
                    for row in &mut h {
                        row[i] = 0.;
                    }
                    h[i][i] = 1.;
                }
                gradient = gradient.max(g[i].abs() / h[i][i].sqrt().max(1.));
            }
            if gradient <= 1e-7 * (1. + objective.sqrt()) {
                converged = true;
                break (j, f);
            }
            if steps >= self.max_iterations {
                break (j, f);
            }
            steps += 1;
            let mut improved = false;
            for _ in 0..18 {
                let mut damped = h.clone();
                for (i, row) in damped.iter_mut().enumerate() {
                    row[i] += lambda * row[i].max(1.);
                }
                if damped.iter().flatten().any(|v| !v.is_finite()) {
                    return Err("damped system overflow".into());
                }
                if let (_, Some(solver)) = inverse(damped) {
                    let trial: Vec<_> = solver
                        .iter()
                        .zip(&x)
                        .map(|(row, u)| (u - dot(row, &g)).clamp(0., 1.))
                        .collect();
                    if trial != x && trial.iter().all(|v| v.is_finite()) {
                        match self.sample(&trial, &mut count) {
                            Ok(next) if norm2(&next.residuals) < objective => {
                                state = next;
                                x = trial;
                                lambda = (lambda / 3.).max(1e-12);
                                improved = true;
                                break;
                            }
                            Err(_) => count.invalid += 1,
                            _ => {}
                        }
                    }
                }
                lambda *= 10.;
            }
            if !improved {
                break (j, f);
            }
        };
        let active_bounds: Vec<_> = self
            .parameters
            .iter()
            .zip(&x)
            .filter(|(_, u)| **u <= 1e-8 || **u >= 1. - 1e-8)
            .map(|(p, _)| p.path.clone())
            .collect();
        let data = jac.iter().map(|c| c[..state.data_len].to_vec()).collect();
        let (data_rank, _) = inverse(gram(&data));
        let mut normalized = None;
        if converged && active_bounds.is_empty() {
            normalized = inverse(gram(&jac)).1;
        }
        let mut covariance = normalized.clone();
        if let Some(c) = &mut covariance {
            for (i, row) in c.iter_mut().enumerate() {
                for (k, s) in row.iter_mut().enumerate() {
                    *s *= self.parameters[i].span() * self.parameters[k].span();
                    if !s.is_finite() {
                        return Err("covariance overflow".into());
                    }
                }
            }
        }
        let mut forecasts = vec![];
        for (i, path) in self.forecasts.iter().enumerate() {
            let df: Vec<_> = sensitivity.iter().map(|v| v[i]).collect();
            let standard_error = normalized
                .as_ref()
                .map(|c| {
                    let v: Vec<_> = c.iter().map(|row| dot(row, &df)).collect();
                    dot(&df, &v).sqrt()
                })
                .filter(|x| x.is_finite());
            forecasts.push(Forecast {
                path: path.clone(),
                predicted: state.forecasts[i],
                standard_error,
            });
        }
        let holdout_chi_square: f64 = state
            .observations
            .iter()
            .filter(|o| o.holdout)
            .map(|o| o.standardized_residual.powi(2))
            .sum();
        if !holdout_chi_square.is_finite() {
            return Err("holdout residual overflow".into());
        }
        Ok(MatchReport {
            fitted_model: state.model,
            parameters: self.parameters.iter().map(|p| p.path.clone()).collect(),
            active_bounds,
            observations: state.observations,
            forecasts,
            iterations: steps,
            converged,
            evaluations: count.calls,
            invalid_evaluations: count.invalid,
            initial_chi_square,
            data_chi_square: norm2(&state.residuals[..state.data_len]),
            prior_chi_square: norm2(&state.residuals[state.data_len..]),
            holdout_chi_square,
            data_rank,
            covariance,
        })
    }
}
