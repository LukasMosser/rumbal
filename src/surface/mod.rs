//! Isothermal steady network with forward splits, mixing, artificial lift
//! and a common pressure boundary. See docs/surface.md for admissible flows.
mod equipment;
mod solve;
mod steady;
pub use steady::MultiphaseSurface;

use crate::{
    check_version,
    gathering::SeparatorReport,
    multiphase::{Fluid, Pipe, Traverse},
    positive,
    tank::Components,
};
pub use equipment::{Choke, Compression, GasLift, GasLiftReport, Machine, MachineReport};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Surface {
    pub schema_version: u32,
    pub fluid: Fluid,
    pub network: SurfaceNetwork,
    #[serde(deserialize_with = "crate::gathering::read_rates")]
    pub rates_sm3_s: BTreeMap<String, Components>,
    pub separator_pressure_pa: f64,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SurfaceNetwork {
    pub wells: Vec<String>,
    pub separator: String,
    pub links: Vec<SurfaceLink>,
    #[serde(default)]
    pub gas_lift: Vec<GasLift>,
    pub max_shaft_power_w: Option<f64>,
    pub max_separator_mass_kg_s: Option<f64>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct SurfaceLink {
    pub id: String,
    pub from: String,
    pub to: String,
    pub pipe: Pipe,
    pub machine: Option<Machine>,
    pub choke: Option<Choke>,
    /// A pressure-dissipating flow regulator at the branch entrance.
    pub max_mass_rate_kg_s: Option<f64>,
    /// Relative starting weight at a splitter, defaults to one.
    pub initial_weight: Option<f64>,
}

#[derive(Clone, Debug, Serialize)]
pub struct SurfaceReport {
    pub pressures_pa: BTreeMap<String, f64>,
    /// Total through each junction including any metered gas lift.
    pub rates_sm3_s: BTreeMap<String, Components>,
    pub links: BTreeMap<String, SurfaceLinkReport>,
    pub gas_lift: BTreeMap<String, GasLiftReport>,
    pub shaft_power_w: f64,
    pub well_feed_sm3_s: Components,
    pub lift_gas_sm3_s: f64,
    pub separator: SeparatorReport,
    pub balance_error_sm3_s: Components,
    pub mass_error_kg_s: f64,
    pub max_abs_pressure_error_pa: f64,
    pub iterations: usize,
    pub active_set_changes: usize,
}

#[derive(Clone, Debug, Serialize)]
pub struct SurfaceLinkReport {
    pub from: String,
    pub to: String,
    pub fraction: f64,
    pub rate_sm3_s: Components,
    pub mass_kg_s: f64,
    pub capacity_active: bool,
    pub regulator_drop_pa: f64,
    pub machine: Option<MachineReport>,
    pub traverse: Traverse,
    pub choke_drop_pa: f64,
    pub sonic: bool,
    pub pressure_error_pa: f64,
}

struct Junction<'a> {
    id: &'a str,
    outlets: Vec<usize>,
}

impl SurfaceNetwork {
    // Topological order in prescribed flow direction. Ordering by name and
    // link id makes the equations invariant to input vector permutations.
    fn order(&self) -> Result<Vec<Junction<'_>>, String> {
        let sink = self.separator.as_str();
        let wells: BTreeSet<_> = self.wells.iter().map(String::as_str).collect();
        if sink.trim().is_empty()
            || wells.is_empty()
            || wells.len() != self.wells.len()
            || wells.contains(sink)
            || wells.iter().any(|w| w.trim().is_empty())
        {
            return Err("expected unique named wells and a distinct separator".into());
        }
        for (name, value) in [
            ("max_shaft_power_w", self.max_shaft_power_w),
            ("max_separator_mass_kg_s", self.max_separator_mass_kg_s),
        ] {
            if let Some(v) = value {
                positive(name, v)?;
            }
        }

        let mut ids = BTreeSet::new();
        let mut outlets = BTreeMap::<&str, Vec<usize>>::new();
        let mut pending = BTreeMap::<&str, usize>::new();
        for (i, link) in self.links.iter().enumerate() {
            let (u, v) = (link.from.as_str(), link.to.as_str());
            if link.id.trim().is_empty() || !ids.insert(&link.id) {
                return Err(format!("invalid or duplicate link id '{}'", link.id));
            }
            if u.trim().is_empty()
                || v.trim().is_empty()
                || u == v
                || u == sink
                || wells.contains(v)
            {
                return Err(format!("invalid connection on link '{}'", link.id));
            }
            link.pipe.validate()?;
            if let Some(c) = &link.choke {
                c.validate()?;
            }
            if let Some(m) = &link.machine {
                m.validate()?;
            }
            if let Some(cap) = link.max_mass_rate_kg_s {
                positive("max_mass_rate_kg_s", cap)?;
            }
            if let Some(w) = link.initial_weight {
                positive("initial_weight", w)?;
            }
            outlets.entry(u).or_default().push(i);
            *pending.entry(v).or_default() += 1;
        }
        let mut injection = BTreeSet::new();
        for gas in &self.gas_lift {
            gas.validate()?;
            if !outlets.contains_key(gas.node.as_str()) || !injection.insert(&gas.node) {
                return Err(format!("unknown or duplicate gas lift node '{}'", gas.node));
            }
        }
        let mut ready = wells;
        let mut nodes = Vec::new();
        while let Some(id) = ready.pop_first() {
            let mut edges = outlets
                .remove(id)
                .ok_or_else(|| format!("missing outlet at '{id}'"))?;
            edges.sort_by_key(|&i| &self.links[i].id);
            for &i in &edges {
                let v = self.links[i].to.as_str();
                let count = pending.get_mut(v).unwrap();
                *count -= 1;
                if *count == 0 && v != sink {
                    ready.insert(v);
                }
            }
            nodes.push(Junction { id, outlets: edges });
        }
        if !outlets.is_empty() {
            return Err("directed cycle or unconnected source in surface network".into());
        }
        // Depth is a node property. Inconsistent path rises would provide
        // spurious circulation even in an otherwise hydrostatic loop.
        let mut depth = BTreeMap::from([(sink, 0.0)]);
        for node in nodes.iter().rev() {
            for &i in &node.outlets {
                let edge = &self.links[i];
                let z = depth[edge.to.as_str()] + edge.pipe.rise_m;
                if !z.is_finite()
                    || depth
                        .insert(node.id, z)
                        .is_some_and(|other| (other - z).abs() > 1e-7)
                {
                    return Err(format!("inconsistent path rises at '{}'", node.id));
                }
            }
        }
        Ok(nodes)
    }

    pub fn validate(&self) -> Result<(), String> {
        self.order().map(drop)
    }

    fn check_inputs(
        &self,
        fluid: &Fluid,
        rates: &BTreeMap<String, Components>,
        outlet: f64,
    ) -> Result<Vec<Junction<'_>>, String> {
        let nodes = self.order()?;
        fluid.validate()?;
        if !(fluid.min_pressure_pa..=fluid.max_pressure_pa).contains(&outlet) {
            return Err("separator pressure outside fluid range".into());
        }
        if rates.len() != self.wells.len() {
            return Err("supply one component rate vector per well".into());
        }
        for well in &self.wells {
            rates
                .get(well)
                .ok_or_else(|| format!("missing rates for '{well}'"))?
                .check(well)?;
        }
        for lift in &self.gas_lift {
            // Verify pressure and compressor domain. Valve feasibility
            // depends on the solution and is checked again at that node.
            let ratio = lift.compressor.as_ref().map_or(1.0, |c| c.pressure_ratio);
            if lift.supply_pressure_pa < fluid.min_pressure_pa
                || lift.supply_pressure_pa * ratio > fluid.max_pressure_pa
            {
                return Err(format!("gas lift at '{}' outside fluid range", lift.node));
            }
        }
        Ok(nodes)
    }
}

impl Surface {
    pub fn validate(&self) -> Result<(), String> {
        check_version(self.schema_version)?;
        self.network
            .check_inputs(&self.fluid, &self.rates_sm3_s, self.separator_pressure_pa)
            .map(drop)
    }

    pub fn run(&self) -> Result<SurfaceReport, String> {
        check_version(self.schema_version)?;
        self.network
            .solve(&self.fluid, &self.rates_sm3_s, self.separator_pressure_pa)
    }
}

/// Match reservoir BHPs to the common network from one unchanged accepted
/// reservoir state. The returned reservoir trial is uncommitted. Rate maps
/// contain produced components only, with lift gas added by the network.
pub fn match_surface_pressures<T>(
    fluid: &Fluid,
    network: &SurfaceNetwork,
    outlet: f64,
    wells: &[(&str, f64)],
    guesses: &[f64],
    reservoir_trial: impl FnMut(&[f64]) -> Result<(T, BTreeMap<String, Components>), String>,
) -> Result<crate::production::PressureMatch<T, SurfaceReport>, String> {
    crate::production::pressure_iteration(
        fluid,
        &network.wells,
        wells,
        guesses,
        reservoir_trial,
        |rates| network.solve(fluid, rates, outlet),
        |report, id| report.pressures_pa[id],
    )
}
