//! Independent pressure, component and shaft work checks for surface networks.
use rumbal::{
    surface::{match_surface_pressures, Choke, Compression, Machine, Surface, SurfaceLink},
    tank::Components,
    Case,
};
use std::{collections::BTreeMap, f64::consts::PI};

fn example() -> Surface {
    let Case::Surface(c) = serde_json::from_str(include_str!("../examples/surface.json")).unwrap()
    else {
        panic!("expected surface");
    };
    c
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} vs {b}, tolerance {tol}");
}

fn water(q: f64) -> Components {
    Components {
        water: q,
        ..Components::default()
    }
}

fn gas(q: f64) -> Components {
    Components {
        gas: q,
        ..Components::default()
    }
}

// A horizontal branch with prescribed Darcy friction. Select length to
// manufacture an exact drop dp for pure water at an independent target rate.
fn line(id: &str, u: &str, v: &str, dp: f64, target: f64) -> SurfaceLink {
    let mut edge = example().network.links.remove(1);
    edge.id = id.into();
    edge.from = u.into();
    edge.to = v.into();
    edge.pipe.rise_m = 0.0;
    edge.pipe.diameter_m = 0.1;
    edge.pipe.darcy_friction_factor = Some(0.02);
    edge.pipe.segments = 1;
    let velocity = target / (PI * 0.1f64.powi(2) / 4.0);
    edge.pipe.length_m = dp * 2.0 * 0.1 / (0.02 * 1000.0 * velocity.powi(2));
    edge
}

fn simple(q: Components) -> Surface {
    let mut case = example();
    let n = &mut case.network;
    n.wells = vec!["W".into()];
    n.separator = "S".into();
    n.gas_lift.clear();
    n.links = vec![line("a", "W", "S", 10000.0, 0.004)];
    n.max_separator_mass_kg_s = None;
    n.max_shaft_power_w = None;
    case.rates_sm3_s = BTreeMap::from([("W".to_string(), q)]);
    case
}

#[test]
fn integrated_lift_power_flow_limit_and_wet_gas_partition_close() {
    let c = example();
    c.validate().unwrap();
    let r = c.run().unwrap();
    let cap = &r.links["short"];
    assert!(cap.capacity_active);
    near(cap.mass_kg_s, 2.0, 1e-12);
    assert!(cap.regulator_drop_pa > 0.0);
    assert_eq!(r.active_set_changes, 1);
    near(r.well_feed_sm3_s.gas, 0.7, 1e-14);
    near(r.lift_gas_sm3_s, 0.18, 1e-14);
    near(r.links["pump"].rate_sm3_s.gas, 0.2, 1e-14);
    near(r.links["riser"].rate_sm3_s.gas, 0.38, 1e-14);
    // At 5 MPa, X + .002Y = .0046 and 100X + Y = .88.
    near(r.separator.oil_sm3_s.oil, 0.00355, 1e-14);
    near(r.separator.gas_sm3_s.gas, 0.525, 1e-14);
    near(r.separator.mass_kg_s, 6.52, 1e-13);
    for q in r.balance_error_sm3_s.values() {
        near(q, 0.0, 1e-14);
    }
    near(r.mass_error_kg_s, 0.0, 1e-13);
    assert!(r.max_abs_pressure_error_pa < 1e-5);
    let pump = r.links["pump"].machine.as_ref().unwrap();
    let injection = &r.gas_lift["injection"];
    let lift = injection.compressor.as_ref().unwrap();
    near(
        injection.valve_drop_pa,
        8e6 - r.pressures_pa["injection"],
        1e-7,
    );
    near(
        r.shaft_power_w,
        pump.shaft_power_w + lift.shaft_power_w,
        1e-9,
    );
    let mut no_lift = c.clone();
    no_lift.network.gas_lift.clear();
    let no_lift = no_lift.run().unwrap();
    assert!(no_lift.pressures_pa["W1"] > r.pressures_pa["W1"]);
    near(no_lift.separator.feed_sm3_s.gas, 0.7, 1e-14);
}

#[test]
fn two_independent_loops_with_a_bridge_and_permuted_declarations() {
    let mut c = simple(water(0.01));
    c.network.links = vec![
        line("wa", "W", "A", 18000.0, 0.006),
        line("wb", "W", "B", 26000.0, 0.004),
        line("ab", "A", "B", 8000.0, 0.001),
        line("as", "A", "S", 22000.0, 0.005),
        line("bs", "B", "S", 14000.0, 0.005),
    ];
    let r = c.run().unwrap();
    for (id, m) in [
        ("wa", 6.0),
        ("wb", 4.0),
        ("ab", 1.0),
        ("as", 5.0),
        ("bs", 5.0),
    ] {
        near(r.links[id].mass_kg_s, m, 1e-9);
    }
    for (node, p) in [("W", 5.04e6), ("A", 5.022e6), ("B", 5.014e6)] {
        near(r.pressures_pa[node], p, 1e-6);
    }
    c.network.links.reverse();
    assert_eq!(
        serde_json::to_value(r).unwrap(),
        serde_json::to_value(c.run().unwrap()).unwrap()
    );
}

#[test]
fn capacity_redistributes_flow_and_the_regulator_dissipates_excess_head() {
    let mut c = simple(water(0.006));
    // Same flow gives 4 times the loss on b. Natural split is 2:1.
    c.network.links.push(line("b", "W", "S", 40000.0, 0.004));
    let natural = c.run().unwrap();
    near(natural.links["a"].mass_kg_s, 4.0, 1e-10);
    near(natural.pressures_pa["W"], 5.01e6, 1e-6);
    c.network.links[0].max_mass_rate_kg_s = Some(3.0);
    let limited = c.run().unwrap();
    near(limited.links["a"].mass_kg_s, 3.0, 1e-13);
    near(limited.pressures_pa["W"], 5e6 + 22500.0, 1e-6);
    near(limited.links["a"].regulator_drop_pa, 22500.0 - 5625.0, 1e-6);
    c.network.links[1].max_mass_rate_kg_s = Some(3.0);
    assert!(c.run().is_ok());
    c.network.links[1].max_mass_rate_kg_s = Some(2.99);
    assert!(c.run().unwrap_err().contains("insufficient capacity"));
}

#[test]
fn zero_flow_loops_require_matching_static_heads() {
    let mut c = simple(Components::default());
    c.network.links.push(line("b", "W", "S", 40000.0, 0.004));
    for e in &mut c.network.links {
        e.pipe.rise_m = 10.0;
    }
    let r = c.run().unwrap();
    near(r.pressures_pa["W"], 5e6 + 700.0 * 9.80665 * 10.0, 1e-6);
    c.network.links[1].pipe.static_density_kg_m3 = 1000.0;
    assert!(c.run().unwrap_err().contains("static heads"));
}

#[test]
fn esp_affinity_laws_and_orifice_loss_have_closed_form_water_limit() {
    let mut c = simple(water(0.004));
    let link = &mut c.network.links[0];
    link.machine = Some(Machine::Esp {
        shutoff_head_m: 200.0,
        runout_m3_s: 0.01,
        speed_ratio: 0.8,
        efficiency: 0.75,
    });
    link.choke = Some(Choke {
        area_m2: 0.001,
        discharge_coefficient: 0.8,
        opening_fraction: 0.5,
        heat_capacity_ratio: None,
    });
    let r = c.run().unwrap();
    let a = &r.links["a"];
    let m = a.machine.as_ref().unwrap();
    // H=200*(.8²-.4²)=96 m and effective orifice velocity 10 m/s.
    let gain = 96.0 * 1000.0 * 9.80665;
    near(m.pump_head_m.unwrap(), 96.0, 1e-10);
    near(m.pressure_gain_pa, gain, 1e-6);
    near(a.choke_drop_pa, 50000.0, 1e-6);
    near(r.pressures_pa["W"], 5e6 + 10000.0 + 50000.0 - gain, 1e-6);
    near(r.shaft_power_w, gain * 0.004 / 0.75, 1e-8);
    c.rates_sm3_s.insert("W".into(), water(0.009));
    assert!(c.run().unwrap_err().contains("runout"));
    c.rates_sm3_s.insert("W".into(), gas(0.01));
    assert!(c.run().unwrap_err().contains("nonflashing"));
    c.network.links[0].choke = None;
    assert!(c.run().unwrap_err().contains("free gas"));
}

#[test]
fn dry_gas_compressor_work_matches_isentropic_formula() {
    let mut c = simple(gas(0.1));
    c.network.links[0].machine = Some(Machine::Compressor(Compression {
        pressure_ratio: 2.0,
        heat_capacity_ratio: 1.4,
        efficiency: 0.8,
    }));
    let r = c.run().unwrap();
    let m = r.links["a"].machine.as_ref().unwrap();
    near(m.discharge_pressure_pa, m.suction_pressure_pa * 2.0, 1e-6);
    let work =
        3.5 * m.suction_pressure_pa * m.inlet_volume_m3_s * (2f64.powf(1.0 / 3.5) - 1.0) / 0.8;
    near(r.shaft_power_w, work, 1e-8);
    c.rates_sm3_s.insert("W".into(), water(0.001));
    assert!(c.run().unwrap_err().contains("dry gas"));
}

#[test]
fn gas_choke_passes_subcritical_and_both_sonic_backpressures() {
    let mut c = simple(gas(0.1));
    let k: f64 = 1.4;
    let target = 5e6;
    let density = 0.85 / 0.0098; // dry gas Bg at 5 MPa
    for (ratio, sonic) in [(0.8, false), (0.4, true), (0.3, true)] {
        c.separator_pressure_pa = target * ratio;
        // Obtain throat mass flux independently from Mach, a and density.
        let mach2 = ((ratio.powf((1.0 - k) / k) - 1.0) * 2.0 / (k - 1.0)).min(1.0);
        let t = 1.0 / (1.0 + 0.5 * (k - 1.0) * mach2);
        let flux = density * t.powf(1.0 / (k - 1.0)) * (mach2 * k * target / density * t).sqrt();
        c.network.links[0].choke = Some(Choke {
            area_m2: 0.085 / flux,
            discharge_coefficient: 1.0,
            opening_fraction: 1.0,
            heat_capacity_ratio: Some(k),
        });
        let r = c.run().unwrap();
        let e = &r.links["a"];
        near(e.traverse.outlet_pressure_pa, target, 1e-6);
        assert_eq!(e.sonic, sonic);
    }
}

#[test]
fn infeasible_lift_capacity_and_power_are_rejected() {
    let mut c = example();
    c.network.gas_lift[0].min_valve_drop_pa = 2e6;
    assert!(c
        .run()
        .unwrap_err()
        .contains("insufficient gas lift pressure"));
    let mut c = example();
    c.network.max_shaft_power_w = Some(17000.0);
    assert!(c.run().unwrap_err().contains("shaft power"));
    c.network.max_shaft_power_w = None;
    c.network.max_separator_mass_kg_s = Some(6.5);
    assert!(c.run().unwrap_err().contains("separator mass"));
}

#[test]
fn invalid_topology_controls_and_duplicate_injection_fail_validation() {
    let mut c = example();
    c.network.links[4].pipe.rise_m = 11.0;
    assert!(c
        .validate()
        .unwrap_err()
        .contains("inconsistent path rises"));
    let mut c = example();
    c.network
        .links
        .push(line("back", "junction", "injection", 10000.0, 0.004));
    assert!(c.validate().unwrap_err().contains("cycle"));
    let mut c = example();
    c.network.links[3].id = "long".into();
    assert!(c.validate().unwrap_err().contains("duplicate link"));
    let mut c = example();
    c.network.gas_lift.push(c.network.gas_lift[0].clone());
    assert!(c.validate().unwrap_err().contains("duplicate gas lift"));
    let mut c = example();
    c.network.links[0].choke.as_mut().unwrap().opening_fraction = 0.0;
    assert!(c.validate().unwrap_err().contains("opening_fraction"));
}

#[test]
fn reduced_bhp_match_couples_parallel_lines_to_a_reservoir_callback() {
    let mut c = simple(water(0.006));
    c.network.links.push(line("b", "W", "S", 40000.0, 0.004));
    // Linear inflow is exactly 6 L/s at the analytical network BHP 5.01 MPa.
    let inflow = |bhp: &[f64]| {
        let q = (11.01e6 - bhp[0]).max(0.0) * 1e-9;
        Ok((q, BTreeMap::from([("W".into(), water(q))])))
    };
    for (floor, reference) in [(0.0, 5.01e6), (6e6, 6e6)] {
        let (accepted, bhp, count) =
            match_surface_pressures(&c.fluid, &c.network, 5e6, &[("W", floor)], &[6.5e6], inflow)
                .unwrap();
        assert!(count > 1);
        near(bhp[0], reference, 1e-4);
        near(accepted.reservoir, (11.01e6 - reference) * 1e-9, 1e-12);
        near(
            accepted.gathering.separator.feed_sm3_s.water,
            accepted.reservoir,
            1e-14,
        );
        near(
            accepted.gathering.pressures_pa["W"] + accepted.restriction[0],
            reference,
            1e-4,
        );
    }
}

#[test]
fn pressure_advantage_requires_a_regulator_even_without_an_open_valve_solution() {
    // At every positive split this pump gives a larger pressure gain than
    // the entire possible pipe friction. The open-valve equations have no
    // solution, while a throttled pump branch can carry exactly 2 kg/s.
    let mut c = simple(water(0.006));
    let mut pumped = line("a", "W", "S", 10000.0, 0.004);
    pumped.machine = Some(Machine::Esp {
        shutoff_head_m: 100.0,
        runout_m3_s: 0.01,
        speed_ratio: 1.0,
        efficiency: 0.8,
    });
    c.network.links = vec![pumped, line("b", "W", "S", 10000.0, 0.004)];
    assert!(c.run().is_err());
    c.network.links[0].max_mass_rate_kg_s = Some(2.0);
    let gain = 1000.0 * 9.80665 * 100.0 * (1.0 - 0.2 * 0.2);
    for id in ["a", "z"] {
        // Exercise both the independent and dependent route ordering.
        c.network.links[0].id = id.into();
        let report = c.run().unwrap();
        let a = &report.links[id];
        assert!(a.capacity_active);
        near(a.mass_kg_s, 2.0, 1e-12);
        near(report.links["b"].mass_kg_s, 4.0, 1e-12);
        near(report.pressures_pa["W"], 5.01e6, 1e-6);
        near(a.regulator_drop_pa, gain + 10000.0 - 2500.0, 1e-6);
        near(a.pressure_error_pa, 0.0, 1e-6);
        near(report.mass_error_kg_s, 0.0, 1e-12);
    }
    // A valve on the higher-pressure route cannot supply the missing head.
    c.network.links[0].max_mass_rate_kg_s = None;
    c.network.links[1].max_mass_rate_kg_s = Some(2.0);
    assert!(c.run().is_err());
}

#[test]
fn lossless_parallel_routes_cannot_infer_a_split_from_starting_weights() {
    let mut c = simple(water(0.006));
    c.network.links.push(line("b", "W", "S", 10000.0, 0.004));
    for e in &mut c.network.links {
        e.pipe.darcy_friction_factor = Some(0.0);
    }
    for weight in [1.0, 9.0] {
        c.network.links[0].initial_weight = Some(weight);
        assert!(c.run().unwrap_err().contains("indeterminate surface split"));
    }
}
