//! Independent solutions, conservation, limiting cases and covariance checks.
use rumbal::network::{Link, LinkModel, Network, NodeModel, Period};
use rumbal::Case;
use serde_json::json;

fn near(actual: f64, expected: f64, tol: f64) {
    assert!(
        (actual - expected).abs() <= tol,
        "{actual} vs {expected}, atol={tol}"
    );
}

fn example() -> Network {
    let Case::Network(n) = serde_json::from_str(include_str!("../examples/network.json")).unwrap()
    else {
        panic!()
    };
    n
}

fn tanks(steps: u32) -> Network {
    serde_json::from_value(json!({
        "schema_version":1, "liquid":{"density_kg_m3":1000,"viscosity_pa_s":0.001},
        "nodes":[
            {"id":"a","depth_m":0,"model":{"type":"tank","pressure_pa":3e6,"storage_m3_pa":0.001}},
            {"id":"b","depth_m":0,"model":{"type":"tank","pressure_pa":1e6,"storage_m3_pa":0.002}}
        ],
        "links":[{"id":"ab","from":"a","to":"b","model":{"type":"connection","conductance_m3_s_pa":1e-8}}],
        "schedule":[{"duration_s":100000,"steps":steps}]
    })).unwrap()
}

#[test]
fn closed_tanks_preserve_inventory_and_obey_discrete_decay() {
    for n in [1, 2, 8, 100] {
        let report = tanks(n).run().unwrap();
        for (k, state) in report.states.iter().enumerate() {
            let a = state.pressures_pa["a"];
            let b = state.pressures_pa["b"];
            let exact = 2e6 / (1.0 + 1.5 / f64::from(n)).powi(k as i32);
            near(a - b, exact, 1e-6);
            near(a + 2.0 * b, 5e6, 1e-6);
            near(state.rates_m3_s["ab"], 1e-8 * exact, 1e-14);
            near(state.balance_error_m3, 0.0, 1e-9);
        }
    }
}

#[test]
fn first_order_in_time_against_continuous_solution() {
    let mut last = 0.0;
    for n in [20, 40, 80, 160] {
        let state = tanks(n).run().unwrap().states.pop().unwrap();
        let dp = state.pressures_pa["a"] - state.pressures_pa["b"];
        let error = (dp - 2e6 * (-1.5_f64).exp()).abs();
        if last > 0.0 {
            assert!(
                (1.95..2.05).contains(&(last / error)),
                "error ratio {}",
                last / error
            );
        }
        last = error;
    }
}

#[test]
fn finite_aquifer_one_step() {
    let mut n = tanks(1);
    n.nodes[0].model = NodeModel::Tank {
        pressure_pa: 2e6,
        storage_m3_pa: 0.001,
    };
    n.nodes[1].model = NodeModel::Boundary { pressure_pa: 1e6 };
    let state = n.run().unwrap().states.pop().unwrap();
    near(state.cumulative_export_m3, 500.0, 1e-9);
    near(state.inventory_change_m3, -500.0, 1e-9);
}

#[test]
fn small_rates_still_require_pressure_convergence() {
    let mut n = tanks(1);
    n.nodes.truncate(1);
    n.nodes[0].model = NodeModel::Tank {
        pressure_pa: 1e6,
        storage_m3_pa: 1e-12,
    };
    n.links.clear();
    n.schedule[0].duration_s = 1e7;
    n.schedule[0].source_m3_s.insert("a".into(), -9e-14);
    let last = n.run().unwrap().states.pop().unwrap();
    near(last.pressures_pa["a"], 1e5, 1e-7);
    near(last.balance_error_m3, 0.0, 1e-18);
    n.schedule[0].source_m3_s.insert("a".into(), -9e-13);
    assert!(n.run().unwrap_err().contains("pressure at 'a'"));
}

#[test]
fn hydrostatic_equilibrium_and_reversed_connection() {
    let mut n = tanks(1);
    n.nodes[0].depth_m = 100.0;
    n.nodes[0].model = NodeModel::Boundary {
        pressure_pa: 1_980_665.0,
    };
    let s = n.run().unwrap().states;
    near(s[0].rates_m3_s["ab"], 0.0, 1e-16);
    near(s[1].pressures_pa["b"], 1e6, 1e-9);
    n.nodes[0].depth_m = 150.0;
    let s = n.run().unwrap().states;
    assert!(s[1].rates_m3_s["ab"] < 0.0);
    assert!(s[1].cumulative_export_m3 > 0.0);
    near(s[1].balance_error_m3, 0.0, 1e-10);
}

#[test]
fn nonlinear_wells_share_backpressure_and_close() {
    let mut n = example();
    n.schedule.clear();
    let two = n.run().unwrap().states.pop().unwrap();
    let mut one = n.clone();
    one.links.remove(2);
    let solo = one.run().unwrap().states.pop().unwrap();
    assert!(two.pressures_pa["manifold"] > solo.pressures_pa["manifold"]);
    assert!(two.rates_m3_s["W1"] < solo.rates_m3_s["W1"]);
    n.nodes[3].model = NodeModel::Boundary { pressure_pa: 8e6 };
    let partial = n.run().unwrap().states.pop().unwrap();
    assert!(partial.rates_m3_s["W1"] > 0.0);
    assert_eq!(partial.rates_m3_s["E1"], 0.0);
    n.nodes[3].model = NodeModel::Boundary { pressure_pa: 1e7 };
    let off = n.run().unwrap().states.pop().unwrap();
    assert_eq!(off.rates_m3_s["W1"], 0.0);
    assert_eq!(off.rates_m3_s["E1"], 0.0);
    near(off.pressures_pa["manifold"], 1e7, 1e-5);
}

#[test]
fn independent_local_and_global_balances_through_control_changes() {
    let states = example().run().unwrap().states;
    assert_eq!(states.len(), 8);
    let mut exported = 0.0;
    for (day, s) in states.iter().enumerate() {
        let p = &s.pressures_pa;
        let q = &s.rates_m3_s;
        let injection = if day >= 6 { 0.005 } else { 0.0 };
        near(s.time_s, day as f64 * 86400.0, 1e-8);
        near(
            p["separator"],
            if (4..=5).contains(&day) { 4e6 } else { 2e6 },
            0.0,
        );
        near(q["E1"] + q["W1"], q["trunk"], 1e-11);
        near(q["fault"], (p["west"] - p["east"]) * 5e-10, 1e-15);
        near(s.producer_bhp_pa["W1"], p["west"] - q["W1"] / 2e-9, 1e-8);
        if day > 0 {
            let old = &states[day - 1].pressures_pa;
            near(
                0.002 * (old["west"] - p["west"]),
                86400.0 * (q["W1"] + q["fault"]),
                1e-6,
            );
            near(
                0.001 * (old["east"] - p["east"]),
                86400.0 * (q["E1"] - q["fault"] - injection),
                1e-6,
            );
            exported += 86400.0 * q["trunk"];
        }
        near(s.cumulative_export_m3, exported, 1e-8);
        near(s.balance_error_m3, 0.0, 1e-6);
    }
    near(states[7].cumulative_source_m3, 864.0, 1e-10);
}

#[test]
fn reversing_pipe_and_order_and_shifting_depth_datum_preserves_solution() {
    let mut n = example();
    let original = n.run().unwrap();
    let trunk = n.links.last_mut().unwrap();
    std::mem::swap(&mut trunk.from, &mut trunk.to);
    n.links.reverse();
    n.nodes.reverse();
    for node in &mut n.nodes {
        node.depth_m -= 300.0;
    }
    let changed = n.run().unwrap();
    for (a, b) in original.states.iter().zip(changed.states) {
        for (id, &p) in &a.pressures_pa {
            near(p, b.pressures_pa[id], 1e-5);
        }
        near(a.rates_m3_s["trunk"], -b.rates_m3_s["trunk"], 1e-12);
    }
}

#[test]
fn loop_with_pressure_boundary_and_rate_source() {
    // Linear triangle in parallel with a direct branch. The equal-conductance
    // side links each carry one third of the rate, the direct one two thirds.
    let mut n = tanks(1);
    n.nodes[0].model = NodeModel::Junction {};
    n.nodes[1].model = NodeModel::Boundary { pressure_pa: 1e6 };
    let mut c = n.nodes[0].clone();
    c.id = "c".into();
    n.nodes.push(c);
    for (from, to) in [("a", "c"), ("c", "b")] {
        n.links.push(Link {
            id: format!("{from}{to}"),
            from: from.into(),
            to: to.into(),
            model: LinkModel::Connection {
                conductance_m3_s_pa: 1e-8,
            },
        });
    }
    n.schedule[0].source_m3_s.insert("a".into(), 0.03);
    let end = n.run().unwrap().states.pop().unwrap();
    near(end.pressures_pa["a"], 3e6, 1e-7);
    near(end.pressures_pa["c"], 2e6, 1e-7);
    near(end.rates_m3_s["ab"], 0.02, 1e-15);
    near(end.rates_m3_s["ac"], 0.01, 1e-15);
    near(end.rates_m3_s["cb"], 0.01, 1e-15);
    near(end.balance_error_m3, 0.0, 1e-9);
}

#[test]
fn invalid_topologies_controls_and_timesteps_fail_before_solve() {
    let mut n = example();
    n.links.pop(); // junction isolated if all producers close
    assert!(n.validate().unwrap_err().contains("bidirectional"));
    let mut n = example();
    n.links[0].to = "unknown".into();
    assert!(n.validate().is_err());
    let mut n = example();
    n.nodes[1].id = "west".into();
    assert!(n.validate().is_err());
    let mut n = example();
    n.links[0].id = "W1".into();
    assert!(n.validate().is_err());
    let mut n = example();
    n.schedule[0].source_m3_s.insert("separator".into(), 0.1);
    assert!(n.validate().is_err());
    let mut n = example();
    n.schedule[0]
        .boundary_pressure_pa
        .insert("west".into(), 20e6);
    assert!(n.validate().is_err());
    for steps in [0, u32::MAX] {
        let mut n = example();
        n.schedule.push(Period {
            duration_s: 1.0,
            steps,
            source_m3_s: Default::default(),
            boundary_pressure_pa: Default::default(),
        });
        assert!(n.run().is_err());
    }
}

#[test]
fn duplicate_controls_are_ambiguous() {
    let payload = include_str!("../examples/network.json")
        .replace(r#""east": 0.005"#, r#""east": 0.005, "east": 0.01"#);
    let err = serde_json::from_str::<Case>(&payload).unwrap_err();
    assert!(err.to_string().contains("duplicate control"), "{err}");
}

#[test]
fn restart_at_control_boundary_reproduces_pressures_and_integrals() {
    let full = example().run().unwrap().states.pop().unwrap();
    let mut n = example();
    let tail = n.schedule.split_off(1);
    let before = n.run().unwrap().states.pop().unwrap();
    for node in &mut n.nodes {
        if let NodeModel::Tank { pressure_pa, .. } = &mut node.model {
            *pressure_pa = before.pressures_pa[&node.id];
        }
    }
    n.schedule = tail;
    let after = n.run().unwrap().states.pop().unwrap();
    for (id, p) in &full.pressures_pa {
        near(after.pressures_pa[id], *p, 1e-5);
    }
    near(
        before.cumulative_export_m3 + after.cumulative_export_m3,
        full.cumulative_export_m3,
        1e-6,
    );
    near(
        before.cumulative_source_m3 + after.cumulative_source_m3,
        full.cumulative_source_m3,
        1e-6,
    );
}
