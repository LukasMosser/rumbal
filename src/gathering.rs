//! Steady, isothermal gathering tree. Component flows add downstream,
//! pressure requirements propagate upstream from one ideal separator.
use crate::{
    check_version,
    multiphase::{Fluid, PhaseValues, Pipe, Traverse},
    tank::{Components, Partition},
};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::PI,
};

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Gathering {
    pub schema_version: u32,
    pub fluid: Fluid,
    pub network: Network,
    #[serde(deserialize_with = "read_rates")]
    pub rates_sm3_s: BTreeMap<String, Components>,
    pub separator_pressure_pa: f64,
}

// Two definitions of the same well must never silently discard production.
pub(crate) fn read_rates<'de, D: serde::Deserializer<'de>>(
    d: D,
) -> Result<BTreeMap<String, Components>, D::Error> {
    struct Rates;
    impl<'de> serde::de::Visitor<'de> for Rates {
        type Value = BTreeMap<String, Components>;

        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            f.write_str("one component rate vector per well")
        }

        fn visit_map<M: serde::de::MapAccess<'de>>(
            self,
            mut pairs: M,
        ) -> Result<Self::Value, M::Error> {
            let mut rates = BTreeMap::new();
            while let Some((name, rate)) = pairs.next_entry::<String, Components>()? {
                if rates.insert(name.clone(), rate).is_some() {
                    return Err(serde::de::Error::custom(format!("duplicate feed '{name}'")));
                }
            }
            Ok(rates)
        }
    }
    d.deserialize_map(Rates)
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Network {
    pub wells: Vec<String>,
    pub separator: String,
    pub links: Vec<Link>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Link {
    pub from: String,
    pub to: String,
    pub pipe: Pipe,
    /// Optional outlet fitting, using homogeneous velocity and density at the receiving pressure.
    #[serde(default)]
    pub loss_coefficient: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct GatheringReport {
    pub pressures_pa: BTreeMap<String, f64>,
    /// Outgoing standard component rates at each well and mixer, and separator feed.
    pub rates_sm3_s: BTreeMap<String, Components>,
    /// Same order as the input links.
    pub links: Vec<LinkReport>,
    pub separator: SeparatorReport,
    /// Sum of all separator products minus the original well streams.
    pub balance_error_sm3_s: Components,
    pub mass_error_kg_s: f64,
    pub max_abs_pressure_error_pa: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct LinkReport {
    pub from: String,
    pub to: String,
    pub rate_sm3_s: Components,
    pub mass_kg_s: f64,
    pub fitting_loss_pa: f64,
    /// The traverse ends immediately before the outlet fitting.
    pub traverse: Traverse,
    pub pressure_error_pa: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct SeparatorReport {
    pub pressure_pa: f64,
    pub feed_sm3_s: Components,
    pub rs: f64,
    pub rv: f64,
    /// Standard components transported in each outlet phase.
    pub oil_sm3_s: Components,
    pub water_sm3_s: Components,
    pub gas_sm3_s: Components,
    /// Actual volumes at separator conditions in oil, water, gas phase order.
    pub local_phase_rates_m3_s: PhaseValues,
    pub mass_kg_s: f64,
    pub balance_error_sm3_s: Components,
    pub mass_error_kg_s: f64,
}

pub(crate) fn mass(rho: Components, q: Components) -> Result<f64, String> {
    let m = rho.oil * q.oil + rho.water * q.water + rho.gas * q.gas;
    if !m.is_finite() || m < 0.0 {
        return Err("invalid mass flow".into());
    }
    Ok(m)
}

pub(crate) fn local_rates(split: &Partition) -> Result<[f64; 3], String> {
    let principal = split.principal.values();
    let local = std::array::from_fn(|i| principal[i] / split.props.inv_b[i]);
    if local.iter().any(|x| !x.is_finite() || *x < 0.0) {
        return Err("invalid phase volume rate".into());
    }
    Ok(local)
}

pub(crate) fn audit(input: Components, output: Components) -> Result<Components, String> {
    let error = output - input;
    for (delta, q) in error.values().into_iter().zip(input.values()) {
        if !delta.is_finite() || delta.abs() > 1e-11 * q {
            return Err(format!(
                "gathering imbalance {delta} standard m3/s for inlet {q}"
            ));
        }
    }
    Ok(error)
}

impl SeparatorReport {
    pub(crate) fn flash(fluid: &Fluid, feed: Components, pressure: f64) -> Result<Self, String> {
        let split = fluid.pvt.partition(pressure, feed)?;
        let q = split.principal;
        let oil = Components {
            oil: q.oil,
            water: 0.0,
            gas: q.oil * split.rs,
        };
        let water = Components {
            water: q.water,
            ..Components::default()
        };
        let gas = Components {
            gas: q.gas,
            water: 0.0,
            oil: q.gas * split.rv,
        };
        let rho = fluid.density_kg_m3;
        let mass_kg_s = mass(rho, feed)?;
        let products = mass(rho, oil)? + mass(rho, water)? + mass(rho, gas)?;
        let err = products - mass_kg_s;
        if !err.is_finite() || err.abs() > 1e-11 * mass_kg_s {
            return Err("separator mass balance failed".into());
        }
        Ok(Self {
            pressure_pa: pressure,
            feed_sm3_s: feed,
            rs: split.rs,
            rv: split.rv,
            oil_sm3_s: oil,
            water_sm3_s: water,
            gas_sm3_s: gas,
            local_phase_rates_m3_s: local_rates(&split)?.into(),
            mass_kg_s,
            balance_error_sm3_s: audit(feed, oil + water + gas)?,
            mass_error_kg_s: err,
        })
    }
}

impl Link {
    fn solve(&self, fluid: &Fluid, q: Components, downstream: f64) -> Result<LinkReport, String> {
        let mass_kg_s = mass(fluid.density_kg_m3, q)?;
        let fitting_loss_pa = if self.loss_coefficient == 0.0 || q == Components::default() {
            0.0
        } else {
            let split = fluid.pvt.partition(downstream, q)?;
            let q_local = local_rates(&split)?.iter().sum::<f64>();
            let area = PI * self.pipe.diameter_m.powi(2) / 4.0;
            // K rho v² / 2, with rho = mass / q_local.
            0.5 * self.loss_coefficient * (mass_kg_s / area) * (q_local / area)
        };
        let outlet = downstream + fitting_loss_pa;
        if !(fluid.min_pressure_pa..=fluid.max_pressure_pa).contains(&outlet) {
            return Err("pressure before outlet fitting outside fluid range".into());
        }
        let traverse = self.pipe.traverse(fluid, q, outlet)?;
        let pressure_error_pa = traverse.inlet_pressure_pa
            - downstream
            - fitting_loss_pa
            - traverse.gravity_pa
            - traverse.friction_pa
            - traverse.acceleration_pa;
        if !pressure_error_pa.is_finite() {
            return Err("nonfinite network pressure residual".into());
        }
        Ok(LinkReport {
            from: self.from.clone(),
            to: self.to.clone(),
            rate_sm3_s: q,
            mass_kg_s,
            fitting_loss_pa,
            traverse,
            pressure_error_pa,
        })
    }
}

struct Order {
    /// Every downstream link precedes all its upstream branches.
    indices: Vec<usize>,
    rises: BTreeMap<String, f64>,
}

impl Network {
    /// Build a deterministic traversal without recursion or dependency on input order.
    fn order(&self) -> Result<Order, String> {
        let sink = self.separator.as_str();
        if sink.trim().is_empty() || self.wells.is_empty() {
            return Err("expected a named separator and at least one well".into());
        }
        let mut wells = BTreeSet::new();
        for well in &self.wells {
            if well.trim().is_empty() || well == sink || !wells.insert(well.as_str()) {
                return Err(format!("invalid or duplicate gathering well '{well}'"));
            }
        }
        let mut outlet = BTreeMap::new();
        for (i, link) in self.links.iter().enumerate() {
            let (u, v) = (link.from.as_str(), link.to.as_str());
            if u.trim().is_empty()
                || v.trim().is_empty()
                || u == v
                || u == sink
                || wells.contains(v)
            {
                return Err(format!("invalid gathering link '{u}' to '{v}'"));
            }
            if outlet.insert(u, i).is_some() {
                return Err(format!("multiple outgoing links at '{u}'"));
            }
            if !link.loss_coefficient.is_finite() || link.loss_coefficient < 0.0 {
                return Err(format!("negative or invalid loss_coefficient at '{u}'"));
            }
            link.pipe
                .validate()
                .map_err(|e| format!("pipe '{u}' to '{v}': {e}"))?;
        }
        for &well in &wells {
            if !outlet.contains_key(well) {
                return Err(format!("unconnected gathering well '{well}'"));
            }
        }
        let mut inward = BTreeMap::<&str, Vec<usize>>::new();
        for &i in outlet.values() {
            let end = self.links[i].to.as_str();
            if end != sink && !outlet.contains_key(end) {
                return Err(format!("missing outgoing link at '{end}'"));
            }
            inward.entry(end).or_default().push(i);
        }
        for &node in outlet.keys() {
            if !inward.contains_key(node) && !wells.contains(node) {
                return Err(format!("undeclared gathering source '{node}'"));
            }
        }

        let mut indices = inward.remove(sink).unwrap_or_default();
        let mut rises = BTreeMap::from([(self.separator.clone(), 0.0)]);
        let mut j = 0;
        while j < indices.len() {
            let link = &self.links[indices[j]];
            let rise = rises[&link.to] + link.pipe.rise_m;
            if !rise.is_finite() {
                return Err(format!("nonfinite total rise from '{}'", link.from));
            }
            rises.insert(link.from.clone(), rise);
            if let Some(parents) = inward.remove(link.from.as_str()) {
                indices.extend(parents);
            }
            j += 1;
        }
        if indices.len() != self.links.len() {
            return Err("gathering cycle, every path must reach the separator".into());
        }
        Ok(Order { indices, rises })
    }

    pub fn validate(&self) -> Result<(), String> {
        self.order().map(drop)
    }

    /// Node depths relative to the separator, positive downward.
    pub fn rises_m(&self) -> Result<BTreeMap<String, f64>, String> {
        Ok(self.order()?.rises)
    }

    fn check_inputs(
        &self,
        fluid: &Fluid,
        rates: &BTreeMap<String, Components>,
        pressure: f64,
    ) -> Result<Order, String> {
        let order = self.order()?;
        fluid.validate()?;
        if !(fluid.min_pressure_pa..=fluid.max_pressure_pa).contains(&pressure) {
            return Err("separator pressure outside fluid range".into());
        }
        if rates.len() != self.wells.len() {
            return Err("supply one component rate vector per well".into());
        }
        for well in &self.wells {
            rates
                .get(well)
                .ok_or_else(|| format!("missing component rates for '{well}'"))?
                .check(well)?;
        }
        Ok(order)
    }

    /// Given all well component streams and separator pressure, calculate
    /// required flowing BHPs and every intermediate pressure in two passes.
    pub fn solve(
        &self,
        fluid: &Fluid,
        rates: &BTreeMap<String, Components>,
        separator_pressure_pa: f64,
    ) -> Result<GatheringReport, String> {
        let order = self.check_inputs(fluid, rates, separator_pressure_pa)?;
        let mut mixed = rates.clone();
        for &i in order.indices.iter().rev() {
            let e = &self.links[i];
            let q = mixed[&e.from];
            let total = mixed.entry(e.to.clone()).or_default();
            *total = *total + q;
            total.check(&e.to)?;
        }
        let separator =
            SeparatorReport::flash(fluid, mixed[&self.separator], separator_pressure_pa)?;
        let mut pressures = BTreeMap::from([(self.separator.clone(), separator_pressure_pa)]);
        let mut links = vec![None; self.links.len()];
        let mut max_error: f64 = 0.0;
        for i in order.indices {
            let e = &self.links[i];
            let link = e
                .solve(fluid, mixed[&e.from], pressures[&e.to])
                .map_err(|err| format!("gathering pipe '{}' to '{}': {err}", e.from, e.to))?;
            max_error = max_error
                .max(link.pressure_error_pa.abs())
                .max(link.traverse.max_segment_residual_pa);
            pressures.insert(e.from.clone(), link.traverse.inlet_pressure_pa);
            links[i] = Some(link);
        }
        let feeds = rates
            .values()
            .copied()
            .fold(Components::default(), |a, b| a + b);
        let products = separator.oil_sm3_s + separator.water_sm3_s + separator.gas_sm3_s;
        let balance_error_sm3_s = audit(feeds, products)?;
        let rho = fluid.density_kg_m3;
        let input_mass = mass(rho, feeds)?;
        let mass_error_kg_s = mass(rho, products)? - input_mass;
        if !mass_error_kg_s.is_finite() || mass_error_kg_s.abs() > 1e-11 * input_mass {
            return Err("gathering mass balance failed".into());
        }
        Ok(GatheringReport {
            pressures_pa: pressures,
            rates_sm3_s: mixed,
            links: links.into_iter().map(Option::unwrap).collect(),
            separator,
            balance_error_sm3_s,
            mass_error_kg_s,
            max_abs_pressure_error_pa: max_error,
        })
    }
}

impl Gathering {
    pub fn validate(&self) -> Result<(), String> {
        check_version(self.schema_version)?;
        self.network
            .check_inputs(&self.fluid, &self.rates_sm3_s, self.separator_pressure_pa)
            .map(drop)
    }

    pub fn run(&self) -> Result<GatheringReport, String> {
        check_version(self.schema_version)?;
        self.network
            .solve(&self.fluid, &self.rates_sm3_s, self.separator_pressure_pa)
    }
}
