//! Fully implicit, constant-density tank and gathering network.
//! Node potentials eliminate link rates. See docs/network.md for derivation.
use crate::{
    check_version,
    liquid::{Liquid, Pipe, Resistance},
    positive,
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Network {
    pub schema_version: u32,
    pub liquid: Liquid,
    pub nodes: Vec<Node>,
    pub links: Vec<Link>,
    /// No periods means a steady solve with tanks at their initial pressure.
    #[serde(default)]
    pub schedule: Vec<Period>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Node {
    pub id: String,
    pub depth_m: f64,
    pub model: NodeModel,
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum NodeModel {
    Boundary {
        pressure_pa: f64,
    },
    Junction {},
    Tank {
        pressure_pa: f64,
        storage_m3_pa: f64,
    },
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Link {
    pub id: String,
    pub from: String,
    pub to: String,
    pub model: LinkModel,
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Geometry {
    pub length_m: f64,
    pub diameter_m: f64,
    pub roughness_m: f64,
}

impl Geometry {
    fn pipe(self, rise_m: f64) -> Pipe {
        Pipe {
            length_m: self.length_m,
            diameter_m: self.diameter_m,
            roughness_m: self.roughness_m,
            rise_m,
        }
    }
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum LinkModel {
    Connection {
        conductance_m3_s_pa: f64,
    },
    Pipe(Geometry),
    Producer {
        productivity_m3_s_pa: f64,
        tubing: Geometry,
    },
}

/// Controls apply to this period only. Unspecified boundaries revert to base values.
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Period {
    pub duration_s: f64,
    pub steps: u32,
    #[serde(default, deserialize_with = "read_controls")]
    pub boundary_pressure_pa: BTreeMap<String, f64>,
    /// Positive for injection, negative for offtake at tanks or junctions.
    #[serde(default, deserialize_with = "read_controls")]
    pub source_m3_s: BTreeMap<String, f64>,
}

// Serde's default map reader silently replaces a previous value for the same key.
fn read_controls<'de, D: serde::Deserializer<'de>>(
    d: D,
) -> Result<BTreeMap<String, f64>, D::Error> {
    struct Controls;
    impl<'de> serde::de::Visitor<'de> for Controls {
        type Value = BTreeMap<String, f64>;

        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            f.write_str("one numeric setting per node ID")
        }

        fn visit_map<M: serde::de::MapAccess<'de>>(
            self,
            mut pairs: M,
        ) -> Result<Self::Value, M::Error> {
            let mut settings = BTreeMap::new();
            while let Some((id, value)) = pairs.next_entry::<String, f64>()? {
                if settings.insert(id.clone(), value).is_some() {
                    return Err(serde::de::Error::custom(format!(
                        "duplicate control for '{id}'"
                    )));
                }
            }
            Ok(settings)
        }
    }
    d.deserialize_map(Controls)
}

#[derive(Debug, Serialize)]
pub struct NetworkReport {
    pub states: Vec<State>,
}

#[derive(Debug, Serialize)]
pub struct State {
    pub time_s: f64,
    pub pressures_pa: BTreeMap<String, f64>,
    pub rates_m3_s: BTreeMap<String, f64>,
    pub producer_bhp_pa: BTreeMap<String, f64>,
    pub newton_iterations: usize,
    pub max_abs_residual_m3_s: f64,
    pub inventory_change_m3: f64,
    pub cumulative_source_m3: f64,
    pub cumulative_export_m3: f64,
    pub balance_error_m3: f64,
}

#[derive(Clone, Copy)]
enum Law {
    Linear(f64),
    Pipe(Resistance),
    Producer(Resistance, f64),
}

impl Law {
    fn flow(self, dp: f64) -> Result<(f64, f64), String> {
        match self {
            Self::Linear(j) => Ok((j * dp, j)),
            Self::Pipe(r) => r.flow(dp, 0.0),
            Self::Producer(_, _) if dp <= 0.0 => Ok((0.0, 0.0)),
            Self::Producer(r, j) => r.flow(dp, j.recip()),
        }
    }
}

struct Edge {
    u: usize,
    v: usize,
    law: Law,
}

struct Graph<'a> {
    case: &'a Network,
    edges: Vec<Edge>,
    // For positive-down depth d, potential is pressure minus this hydrostatic head.
    head: Vec<f64>,
}

impl Network {
    fn compile(&self) -> Result<Graph<'_>, String> {
        check_version(self.schema_version)?;
        self.liquid.validate()?;
        if self.nodes.is_empty() || self.nodes.len() > 512 {
            return Err("the dense reference solver accepts 1 to 512 nodes".into());
        }
        let mut index = BTreeMap::new();
        let mut head = Vec::new();
        let mut anchored = Vec::new();
        for (i, node) in self.nodes.iter().enumerate() {
            if node.id.trim().is_empty() || index.insert(&node.id, i).is_some() {
                return Err(format!("empty or duplicate node id '{}'", node.id));
            }
            let h = self.liquid.head(node.depth_m);
            if !h.is_finite() {
                return Err(format!("invalid depth at {}", node.id));
            }
            head.push(h);
            let reference = match node.model {
                NodeModel::Junction {} => false,
                NodeModel::Boundary { pressure_pa } => {
                    positive("boundary pressure_pa", pressure_pa)?;
                    true
                }
                NodeModel::Tank {
                    pressure_pa,
                    storage_m3_pa,
                } => {
                    positive("tank pressure_pa", pressure_pa)?;
                    positive("storage_m3_pa", storage_m3_pa)?;
                    true
                }
            };
            anchored.push(reference);
        }
        let find = |name: &String| {
            index
                .get(name)
                .copied()
                .ok_or_else(|| format!("unknown node '{name}'"))
        };
        let mut ids = BTreeSet::new();
        let mut edges = Vec::new();
        for link in &self.links {
            if link.id.trim().is_empty() || !ids.insert(&link.id) {
                return Err(format!("empty or duplicate link id '{}'", link.id));
            }
            let u = find(&link.from)?;
            let v = find(&link.to)?;
            if u == v {
                return Err(format!("self-link '{}'", link.id));
            }
            let rise = self.nodes[u].depth_m - self.nodes[v].depth_m;
            let pipe = |g: Geometry| {
                g.pipe(rise)
                    .resistance(self.liquid)
                    .map_err(|e| format!("{}: {e}", link.id))
            };
            let law = match link.model {
                LinkModel::Pipe(g) => Law::Pipe(pipe(g)?),
                LinkModel::Connection {
                    conductance_m3_s_pa: j,
                } => {
                    positive("conductance_m3_s_pa", j)?;
                    Law::Linear(j)
                }
                LinkModel::Producer {
                    productivity_m3_s_pa: j,
                    tubing,
                } => {
                    positive("productivity_m3_s_pa", j)?;
                    Law::Producer(pipe(tubing)?, j)
                }
            };
            edges.push(Edge { u, v, law });
        }
        // Even if all non-return valves close, each free pressure must have a reference.
        loop {
            let mut changed = false;
            for e in &edges {
                if !matches!(e.law, Law::Producer(..)) && anchored[e.u] != anchored[e.v] {
                    anchored[e.u] = true;
                    anchored[e.v] = true;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        if let Some(i) = anchored.iter().position(|&ok| !ok) {
            return Err(format!(
                "junction '{}' lacks a bidirectional path to a tank or boundary",
                self.nodes[i].id
            ));
        }
        // The reference implementation retains a complete report in memory.
        let mut reports = 1_u64;
        let max_reports = 1_000_000 / (self.nodes.len() + self.links.len()) as u64;
        for period in &self.schedule {
            if period.steps == 0 {
                return Err("steps must be positive".into());
            }
            reports += u64::from(period.steps);
            if reports > max_reports {
                return Err("schedule exceeds 1,000,000 node and link records".into());
            }
            positive("timestep", period.duration_s / f64::from(period.steps))?;
            for (id, &p) in &period.boundary_pressure_pa {
                if !matches!(self.nodes[find(id)?].model, NodeModel::Boundary { .. }) {
                    return Err(format!("'{id}' is not a pressure boundary"));
                }
                positive("boundary_pressure_pa", p)?;
            }
            for (id, rate) in &period.source_m3_s {
                if !rate.is_finite()
                    || matches!(self.nodes[find(id)?].model, NodeModel::Boundary { .. })
                {
                    return Err(format!("invalid source at '{id}'"));
                }
            }
        }
        Ok(Graph {
            case: self,
            edges,
            head,
        })
    }

    pub fn validate(&self) -> Result<(), String> {
        self.compile().map(|_| ())
    }

    pub fn run(&self) -> Result<NetworkReport, String> {
        let graph = self.compile()?;
        let mut ledger = Ledger::default();
        let (mut previous, initial) = graph.step(&graph.initial(), None, &mut ledger)?;
        let mut states = vec![initial];
        for (i, period) in self.schedule.iter().enumerate() {
            for step in 1..=period.steps {
                let (next, report) = graph
                    .step(&previous, Some(period), &mut ledger)
                    .map_err(|e| format!("period {}, step {step}: {e}", i + 1))?;
                states.push(report);
                previous = next;
            }
        }
        Ok(NetworkReport { states })
    }
}

#[derive(Default)]
struct Ledger {
    time: f64,
    source: f64,
    export: f64,
}

/// One implicit interval. Fixed nodes have no residual row.
struct Interval<'a> {
    previous: &'a [f64],
    unknown: Vec<usize>,
    storage_rate: Vec<f64>,
    source: Vec<f64>,
}

struct Evaluation {
    flows: Vec<f64>,
    residual: Vec<f64>,
    jacobian: Vec<Vec<f64>>,
    norm: f64,
    converged: bool,
}

impl Graph<'_> {
    fn initial(&self) -> Vec<f64> {
        let nodes = &self.case.nodes;
        let mut refs = nodes
            .iter()
            .zip(&self.head)
            .filter_map(|(node, h)| match node.model {
                NodeModel::Boundary { pressure_pa } | NodeModel::Tank { pressure_pa, .. } => {
                    Some(pressure_pa - h)
                }
                NodeModel::Junction {} => None,
            });
        let first = refs.next().expect("validated reference");
        let (sum, count) = refs.fold((first, 1.0), |(s, n), v| (s + v, n + 1.0));
        nodes
            .iter()
            .zip(&self.head)
            .map(|(node, h)| match node.model {
                NodeModel::Boundary { pressure_pa } | NodeModel::Tank { pressure_pa, .. } => {
                    pressure_pa
                }
                NodeModel::Junction {} => sum / count + h,
            })
            .collect()
    }

    fn evaluate(
        &self,
        p: &[f64],
        interval: &Interval,
        derivatives: bool,
    ) -> Result<Evaluation, String> {
        let mut residual = Vec::new();
        let mut scale = Vec::new();
        let mut jacobian = Vec::new();
        for (i, &pi) in p.iter().enumerate() {
            let c = interval.storage_rate[i];
            let change = c * (pi - interval.previous[i]);
            residual.push(change - interval.source[i]);
            scale.push(change.abs() + interval.source[i].abs());
            if derivatives {
                let mut row = vec![0.0; p.len()];
                row[i] = c;
                jacobian.push(row);
            }
        }
        let mut flows = Vec::new();
        for (idx, e) in self.edges.iter().enumerate() {
            let (i, j) = (e.u, e.v);
            let dp = (p[i] - p[j]) - (self.head[i] - self.head[j]);
            let (q, slope) = e
                .law
                .flow(dp)
                .map_err(|err| format!("link '{}': {err}", self.case.links[idx].id))?;
            if !q.is_finite() || !slope.is_finite() {
                return Err("non-finite link rate or slope".into());
            }
            flows.push(q);
            residual[i] += q;
            residual[j] -= q;
            scale[i] += q.abs();
            scale[j] += q.abs();
            if derivatives {
                jacobian[i][i] += slope;
                jacobian[j][j] += slope;
                jacobian[i][j] -= slope;
                jacobian[j][i] -= slope;
            }
        }
        let mut norm: f64 = 0.0;
        let mut converged = true;
        for &i in &interval.unknown {
            if !residual[i].is_finite() || !scale[i].is_finite() {
                return Err("non-finite node balance".into());
            }
            norm = norm.max(residual[i].abs());
            converged &= residual[i].abs() <= 1e-12 + 1e-10 * scale[i];
        }
        Ok(Evaluation {
            flows,
            residual,
            jacobian,
            norm,
            converged,
        })
    }

    fn solve(&self, p: &mut Vec<f64>, interval: &Interval) -> Result<(Evaluation, usize), String> {
        let free = &interval.unknown;
        for k in 0..=60 {
            let mut ev = self.evaluate(p, interval, true)?;
            if ev.norm == 0.0 {
                return Ok((ev, k));
            }
            let direction = cholesky(&mut ev.jacobian, &ev.residual, free)?;
            // An apparently small rate can drain a low-storage tank over a long dt.
            if ev.converged
                && free
                    .iter()
                    .all(|&i| direction[i].abs() <= 1e-7 + 1e-12 * p[i].abs())
            {
                return Ok((ev, k));
            }
            if k == 60 {
                return Err(format!("Newton limit, residual {} m3/s", ev.norm));
            }
            let mut fraction = 1.0;
            loop {
                let mut trial = p.clone();
                for &i in free {
                    trial[i] += fraction * direction[i];
                }
                let next = self.evaluate(&trial, interval, false)?;
                if next.norm < ev.norm * (1.0 - 1e-4 * fraction) {
                    *p = trial;
                    break;
                }
                fraction *= 0.5;
                if fraction < 1e-10 {
                    return Err(format!(
                        "Newton backtracking stalled, residual {} m3/s",
                        ev.norm
                    ));
                }
            }
        }
        unreachable!()
    }

    fn step(
        &self,
        previous: &[f64],
        period: Option<&Period>,
        ledger: &mut Ledger,
    ) -> Result<(Vec<f64>, State), String> {
        let dt = period.map_or(0.0, |s| s.duration_s / f64::from(s.steps));
        let mut p = previous.to_vec();
        let mut interval = Interval {
            previous,
            unknown: vec![],
            storage_rate: vec![0.0; p.len()],
            source: vec![0.0; p.len()],
        };
        for (i, node) in self.case.nodes.iter().enumerate() {
            match node.model {
                NodeModel::Boundary { pressure_pa } => {
                    p[i] = period
                        .and_then(|s| s.boundary_pressure_pa.get(&node.id))
                        .copied()
                        .unwrap_or(pressure_pa);
                }
                NodeModel::Tank { storage_m3_pa, .. } if period.is_some() => {
                    interval.unknown.push(i);
                    interval.storage_rate[i] = storage_m3_pa / dt;
                    positive("storage / timestep", interval.storage_rate[i])?;
                }
                NodeModel::Junction {} => interval.unknown.push(i),
                NodeModel::Tank { .. } => {}
            }
            if let Some(rate) = period.and_then(|s| s.source_m3_s.get(&node.id)) {
                interval.source[i] = *rate;
            }
        }
        let (ev, newton_iterations) = self.solve(&mut p, &interval)?;
        let mut pressures_pa = BTreeMap::new();
        let mut inventory_change_m3 = 0.0;
        let mut export = 0.0;
        for (i, node) in self.case.nodes.iter().enumerate() {
            positive(&format!("pressure at '{}'", node.id), p[i])?;
            pressures_pa.insert(node.id.clone(), p[i]);
            match node.model {
                NodeModel::Boundary { .. } => export -= ev.residual[i],
                NodeModel::Tank {
                    storage_m3_pa,
                    pressure_pa,
                } => inventory_change_m3 += storage_m3_pa * (p[i] - pressure_pa),
                _ => {}
            }
        }
        let mut rates_m3_s = BTreeMap::new();
        let mut producer_bhp_pa = BTreeMap::new();
        for ((link, e), q) in self.case.links.iter().zip(&self.edges).zip(ev.flows) {
            rates_m3_s.insert(link.id.clone(), q);
            if let Law::Producer(_, j) = e.law {
                let bhp = p[e.u] - q / j;
                positive(&format!("BHP at '{}'", link.id), bhp)?;
                producer_bhp_pa.insert(link.id.clone(), bhp);
            }
        }
        if period.is_some() && ledger.time + dt <= ledger.time {
            return Err("timestep cannot advance the elapsed time".into());
        }
        ledger.time += dt;
        ledger.source += dt * interval.source.iter().sum::<f64>();
        ledger.export += dt * export;
        let balance_error_m3 = inventory_change_m3 + ledger.export - ledger.source;
        if !ledger.time.is_finite() || !balance_error_m3.is_finite() {
            return Err("non-finite time or volume ledger".into());
        }
        Ok((
            p,
            State {
                time_s: ledger.time,
                pressures_pa,
                rates_m3_s,
                producer_bhp_pa,
                newton_iterations,
                max_abs_residual_m3_s: ev.norm,
                inventory_change_m3,
                cumulative_source_m3: ledger.source,
                cumulative_export_m3: ledger.export,
                balance_error_m3,
            },
        ))
    }
}

/// Solve J x = -r over the free principal submatrix, in-place lower factor.
fn cholesky(a: &mut [Vec<f64>], r: &[f64], free: &[usize]) -> Result<Vec<f64>, String> {
    let mut x = vec![0.0; r.len()];
    for (row, &i) in free.iter().enumerate() {
        for (col, &j) in free[..=row].iter().enumerate() {
            let mut value = a[i][j];
            for &k in &free[..col] {
                value -= a[i][k] * a[j][k];
            }
            if i == j {
                positive(
                    "Cholesky pivot (check connectivity and conductance ratios)",
                    value,
                )?;
                a[i][j] = value.sqrt();
            } else {
                a[i][j] = value / a[j][j];
            }
        }
        x[i] = -r[i];
        for &j in &free[..row] {
            x[i] -= a[i][j] * x[j];
        }
        x[i] /= a[i][i];
    }
    for (row, &i) in free.iter().enumerate().rev() {
        for &j in &free[row + 1..] {
            x[i] -= a[j][i] * x[j];
        }
        x[i] /= a[i][i];
    }
    Ok(x)
}
