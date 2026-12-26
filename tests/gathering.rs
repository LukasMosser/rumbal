//! Network tests use independent hydraulic and black-oil limits.
use rumbal::{
    gathering::{Gathering, Link},
    tank::{Components, Phase},
    Case,
};
use std::f64::consts::PI;

const EXAMPLE: &str = include_str!("../examples/gathering.json");
const G: f64 = 9.80665;

fn example() -> Gathering {
    let Case::Gathering(c) = serde_json::from_str(EXAMPLE).unwrap() else {
        panic!("expected gathering")
    };
    c
}

fn q(oil: f64, water: f64, gas: f64) -> Components {
    Components { oil, water, gas }
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} vs {b}, tolerance {tol}");
}

fn components(a: Components, b: Components) {
    for (x, y) in a.values().into_iter().zip(b.values()) {
        near(x, y, 1e-14);
    }
}

#[test]
fn separator_ports_keep_both_dissolved_gas_and_vaporized_oil() {
    let case = example();
    case.validate().unwrap();
    let report = case.run().unwrap();
    let s = &report.separator;
    let feed = q(0.0046, 0.002, 0.7);
    components(report.rates_sm3_s["manifold"], feed);
    components(report.rates_sm3_s["separator"], feed);
    components(s.feed_sm3_s, feed);
    // At 5 MPa, X + 0.002 Y = 0.0046 and 100 X + Y = 0.7.
    near(s.rs, 100.0, 1e-12);
    near(s.rv, 0.002, 1e-15);
    components(s.oil_sm3_s, q(0.004, 0.0, 0.4));
    components(s.water_sm3_s, q(0.0, 0.002, 0.0));
    components(s.gas_sm3_s, q(0.0006, 0.0, 0.3));
    near(s.local_phase_rates_m3_s.oil, 0.0048, 1e-15);
    near(s.local_phase_rates_m3_s.water, 0.002, 1e-15);
    near(s.local_phase_rates_m3_s.gas, 0.003, 1e-15);
    near(s.mass_kg_s, 6.367, 1e-13);
    components(s.balance_error_sm3_s, Components::default());
    components(report.balance_error_sm3_s, Components::default());
    near(s.mass_error_kg_s, 0.0, 1e-13);
    near(report.mass_error_kg_s, 0.0, 1e-13);
    assert!(report.max_abs_pressure_error_pa < 1e-5);
    for (edge, link) in case.network.links.iter().zip(&report.links) {
        assert_eq!(edge.from, link.from);
        assert_eq!(edge.to, link.to);
        assert_eq!(link.rate_sm3_s, report.rates_sm3_s[&edge.from]);
        let t = &link.traverse;
        assert_eq!(t.profile.len(), edge.pipe.segments as usize + 1);
        near(link.mass_kg_s, t.mass_rate_kg_s, 1e-13);
        near(t.inlet_pressure_pa, report.pressures_pa[&edge.from], 1e-7);
        near(
            t.outlet_pressure_pa,
            report.pressures_pa[&edge.to] + link.fitting_loss_pa,
            1e-7,
        );
        near(
            report.pressures_pa[&edge.from] - report.pressures_pa[&edge.to],
            t.gravity_pa + t.friction_pa + t.acceleration_pa + link.fitting_loss_pa,
            1e-5,
        );
    }
}

#[test]
fn homogeneous_outlet_loss_uses_actual_volume_at_receiving_pressure() {
    let mut case = example();
    let free = case.run().unwrap();
    case.network.links[2].loss_coefficient = 4.0;
    let report = case.run().unwrap();
    let area = PI * 0.15_f64.powi(2) / 4.0;
    let expected = 4.0 * 6.367 * 0.0098 / (2.0 * area.powi(2));
    near(report.links[2].fitting_loss_pa, expected, 1e-10);
    near(
        report.links[2].traverse.outlet_pressure_pa,
        5e6 + expected,
        1e-7,
    );
    for node in ["W1", "W2", "manifold"] {
        assert!(report.pressures_pa[node] > free.pressures_pa[node]);
    }
    assert_eq!(report.separator.feed_sm3_s, free.separator.feed_sm3_s);
}

// Integrate the circular laminar velocity profile for constant-density water.
fn water_drop(link: &Link, rate: f64) -> f64 {
    let p = &link.pipe;
    let u = 4.0 * rate / (PI * p.diameter_m.powi(2));
    assert!(1000.0 * u * p.diameter_m / 0.001 < 2000.0);
    1000.0 * G * p.rise_m
        + 128.0 * 0.001 * p.length_m * rate / (PI * p.diameter_m.powi(4))
        + 0.5 * 1000.0 * u.powi(2) * link.loss_coefficient
}

#[test]
fn water_pressure_matches_poiseuille_in_branches_and_shared_trunk() {
    let mut case = example();
    let (qa, qb) = (1e-5, 2e-5);
    case.rates_sm3_s.insert("W1".into(), q(0.0, qa, 0.0));
    case.rates_sm3_s.insert("W2".into(), q(0.0, qb, 0.0));
    let links = &case.network.links;
    let report = case.run().unwrap();
    let p = &report.pressures_pa;
    let manifold = 5e6 + water_drop(&links[2], qa + qb);
    near(p["manifold"], manifold, 1e-6);
    near(p["W1"], manifold + water_drop(&links[0], qa), 1e-6);
    near(p["W2"], manifold + water_drop(&links[1], qb), 1e-6);
    components(report.separator.water_sm3_s, q(0.0, qa + qb, 0.0));
    // Well 2 adds backpressure at well 1 only through the common trunk.
    case.rates_sm3_s.insert("W2".into(), Components::default());
    let alone = case.run().unwrap();
    near(
        p["W1"] - alone.pressures_pa["W1"],
        water_drop(&links[2], qa + qb) - water_drop(&links[2], qa),
        1e-6,
    );
}

#[test]
fn gas_dissolves_when_mixed_with_undersaturated_oil() {
    let mut case = example();
    case.rates_sm3_s.insert("W1".into(), q(0.003, 0.0, 0.0));
    case.rates_sm3_s.insert("W2".into(), q(0.0, 0.0, 0.12));
    let report = case.run().unwrap();
    for (i, phase) in [Phase::Oil, Phase::Gas, Phase::Oil].into_iter().enumerate() {
        let stations = &report.links[i].traverse.profile;
        assert!(stations.iter().all(|s| s.phase == phase));
    }
    near(report.separator.rs, 40.0, 1e-12);
    assert_eq!(report.separator.gas_sm3_s, Components::default());
    components(report.separator.oil_sm3_s, q(0.003, 0.0, 0.12));
}

#[test]
fn wet_gas_carries_all_oil_while_one_well_is_shut_in() {
    let mut case = example();
    case.rates_sm3_s.insert("W1".into(), Components::default());
    let wet = q(0.0004, 0.0, 0.3);
    case.rates_sm3_s.insert("W2".into(), wet);
    let report = case.run().unwrap();
    assert_eq!(report.separator.oil_sm3_s, Components::default());
    components(report.separator.gas_sm3_s, wet);
    near(report.separator.rv, 0.0004 / 0.3, 1e-15);
    let shut = &report.links[0];
    assert!(shut.traverse.profile.is_empty());
    assert_eq!(shut.fitting_loss_pa, 0.0);
    near(
        report.pressures_pa["W1"] - report.pressures_pa["manifold"],
        820.0 * G * 1200.0,
        1e-7,
    );
}

#[test]
fn all_shut_uses_separate_static_density_for_every_column() {
    let mut case = example();
    case.rates_sm3_s
        .values_mut()
        .for_each(|r| *r = Components::default());
    case.network.links[2].pipe.rise_m = -10.0;
    let report = case.run().unwrap();
    let manifold = 5e6 - 700.0 * G * 10.0;
    near(report.pressures_pa["manifold"], manifold, 1e-7);
    near(
        report.pressures_pa["W1"],
        manifold + 820.0 * G * 1200.0,
        1e-7,
    );
    near(
        report.pressures_pa["W2"],
        manifold + 550.0 * G * 900.0,
        1e-7,
    );
    for link in report.links {
        assert_eq!(link.mass_kg_s, 0.0);
        assert_eq!(link.fitting_loss_pa, 0.0);
        assert_eq!(link.traverse.friction_pa, 0.0);
        assert_eq!(link.traverse.acceleration_pa, 0.0);
        assert!(link.traverse.profile.is_empty());
    }
    let s = report.separator;
    for rate in [s.feed_sm3_s, s.oil_sm3_s, s.water_sm3_s, s.gas_sm3_s] {
        assert_eq!(rate, Components::default());
    }
}

#[test]
fn routing_is_independent_of_order_and_equivalent_pipe_subdivision() {
    let mut case = example();
    let original = case.run().unwrap();
    let depths = case.network.rises_m().unwrap();
    assert_eq!(depths["W1"], 1210.0);
    assert_eq!(depths["W2"], 910.0);
    assert_eq!(depths["manifold"], 10.0);
    assert_eq!(depths["separator"], 0.0);
    let half = &mut case.network.links[2];
    half.pipe.length_m /= 2.0;
    half.pipe.rise_m /= 2.0;
    half.pipe.segments /= 2;
    let mut other = half.clone();
    half.to = "mid".into();
    other.from = "mid".into();
    case.network.links.push(other);
    case.network.links.rotate_right(2);
    case.network.wells.reverse();
    let report = case.run().unwrap();
    assert_eq!(case.network.rises_m().unwrap()["mid"], 5.0);
    assert_eq!(report.rates_sm3_s["mid"], original.rates_sm3_s["manifold"]);
    for (node, p) in original.pressures_pa {
        near(report.pressures_pa[&node], p, 1e-6);
    }
    case.network.links.reverse();
    let reversed = case.run().unwrap();
    assert_eq!(reversed.pressures_pa, report.pressures_pa);
    assert_eq!(reversed.rates_sm3_s, report.rates_sm3_s);
}

#[test]
fn nested_mixers_sum_all_wells_exactly_once() {
    let mut case = example();
    let mut w3 = case.network.links[0].clone();
    w3.from = "W3".into();
    w3.to = "tee".into();
    let mut export = case.network.links[2].clone();
    export.from = "tee".into();
    case.network.links[2].to = "tee".into();
    case.network.links.extend([w3, export]);
    case.network.wells.push("W3".into());
    case.rates_sm3_s.insert("W3".into(), q(0.0, 0.0001, 0.0));
    let report = case.run().unwrap();
    components(report.rates_sm3_s["manifold"], q(0.0046, 0.002, 0.7));
    components(report.rates_sm3_s["tee"], q(0.0046, 0.0021, 0.7));
    components(report.separator.water_sm3_s, q(0.0, 0.0021, 0.0));
    near(report.separator.mass_kg_s, 6.467, 1e-13);
    near(
        report.pressures_pa["W3"],
        report.pressures_pa["tee"] + water_drop(&case.network.links[3], 0.0001),
        1e-5,
    );
}

#[test]
fn invalid_topology_is_rejected_before_any_traverse() {
    let valid = example().network;
    let mut n = valid.clone();
    n.wells.push("W1".into());
    assert!(n.validate().unwrap_err().contains("duplicate"));
    let mut n = valid.clone();
    n.wells.pop();
    assert!(n.validate().unwrap_err().contains("undeclared"));
    let mut n = valid.clone();
    n.links.pop();
    assert!(n.validate().unwrap_err().contains("missing outgoing"));
    let mut n = valid.clone();
    n.links.push(n.links[0].clone());
    assert!(n.validate().unwrap_err().contains("multiple outgoing"));
    let mut n = valid.clone();
    n.links[0].to = "W2".into();
    assert!(n.validate().is_err());
    let mut n = valid.clone();
    n.links[0].to = " ".into();
    assert!(n.validate().is_err());
    let mut n = valid;
    for (from, to) in [("a", "b"), ("b", "a")] {
        n.links.push(Link {
            from: from.into(),
            to: to.into(),
            ..n.links[2].clone()
        });
    }
    assert!(n.validate().unwrap_err().contains("cycle"));
}

#[test]
fn reject_duplicate_missing_negative_and_nonfinite_feeds() {
    let duplicate = EXAMPLE.replace(
        "\"rates_sm3_s\": {",
        "\"rates_sm3_s\": {\"W1\":{\"oil\":0,\"water\":0,\"gas\":0},",
    );
    let error = serde_json::from_str::<Case>(&duplicate).unwrap_err();
    assert!(error.to_string().contains("duplicate feed"));
    let mut case = example();
    case.rates_sm3_s.remove("W2");
    assert!(case.validate().is_err());
    case.rates_sm3_s
        .insert("unknown".into(), Components::default());
    assert!(case.run().is_err());
    case.rates_sm3_s.remove("unknown");
    for x in [-0.1, f64::NAN, f64::INFINITY] {
        case.rates_sm3_s.insert("W2".into(), q(x, 0.0, 0.0));
        assert!(case.run().is_err());
    }
}

#[test]
fn reject_invalid_geometry_loss_and_pressures_without_partial_results() {
    let mut case = example();
    case.network.links[0].pipe.static_density_kg_m3 = 0.0;
    assert!(case.validate().is_err());
    let mut case = example();
    for k in [-1.0, f64::INFINITY] {
        case.network.links[0].loss_coefficient = k;
        assert!(case.validate().is_err());
    }
    case.network.links[0].loss_coefficient = 1e9;
    let error = case.run().unwrap_err();
    assert!(error.contains("W1") && error.contains("fitting"));
    let mut case = example();
    case.separator_pressure_pa = 0.0;
    assert!(case.validate().is_err());
    case.separator_pressure_pa = case.fluid.max_pressure_pa;
    case.rates_sm3_s
        .values_mut()
        .for_each(|r| *r = Components::default());
    assert!(case.run().unwrap_err().contains("manifold"));
}
