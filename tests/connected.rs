//! Exact limits for the coupled equations, plus independence of graph
//! representation, agreement with the scalar solver, and transaction checks.
use rumbal::{
    tank::{
        connected::{ConnectedBlackOil, Integration, Period, Tank, TankControl},
        pvt::{Oil, Point},
        Components, Initial,
    },
    Case,
};

fn model(input: &str) -> ConnectedBlackOil {
    let Case::ConnectedBlackOil(c) = serde_json::from_str(input).unwrap() else {
        panic!("expected connected_black_oil")
    };
    c
}

fn example() -> ConnectedBlackOil {
    model(include_str!("../examples/connected_black_oil.json"))
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "got {a}, expected {b} within {tol}");
}

fn water_cell(cell: &mut Tank, p: f64) {
    cell.initial = Initial {
        pressure_pa: p,
        sw: 1.0,
        sg: 0.0,
        rs: 0.0,
        rv: 0.0,
    };
    cell.rock.reference_pressure_pa = 10e6;
    cell.rock.pore_volume_m3 = 1000.0;
    cell.rock.compressibility_pa_inv = 1e-7;
    cell.aquifer = true;
}

fn still_water() -> ConnectedBlackOil {
    let mut c = example();
    c.pvt.water.compressibility_pa_inv = 0.0;
    c.pvt.water.viscosibility_pa_inv = 0.0;
    for t in &mut c.tanks {
        water_cell(t, 10e6);
    }
    c.schedule = vec![Period {
        duration_s: 1e5,
        steps: 1,
        controls: vec![],
    }];
    c
}

#[test]
fn finite_aquifer_uses_implicit_boundary_and_conserves_total_water() {
    // End reservoir pressure of 11 MPa means 1105 m³ of water. Choose the
    // aquifer pressure independently to supply exactly the missing 105 m³.
    let mut c = still_water();
    c.connections.clear();
    c.tanks.remove(0);
    for (integration, fraction) in [
        (Integration::BackwardEuler, 0.5),
        (Integration::Exponential, -(-1f64).exp_m1()),
    ] {
        let a = &mut c.aquifers[0];
        a.storage_sm3_pa = 1.05e-4;
        a.productivity_sm3_s_pa = a.storage_sm3_pa / 1e5;
        a.initial_pressure_pa = 11e6 + 1e6 / fraction;
        a.integration = integration;
        let expected = a.initial_pressure_pa - 1e6;
        let end = c.run().unwrap().states.pop().unwrap();
        near(end.tanks[0].state.pressure_pa, 11e6, 1e-5);
        near(end.aquifers[0].pressure_pa, expected, 1e-5);
        near(end.aquifers[0].influx_sm3, 105.0, 1e-9);
        near(end.aquifers[0].water_sm3, 49895.0, 1e-9);
        near(end.tanks[0].net_inflow_sm3.water, 105.0, 1e-9);
        near(end.inventory_sm3.water, 51000.0, 1e-9);
        near(end.step_error_sm3.water, 0.0, 1e-9);
        assert_eq!(end.injected_sm3.water, 0.0);
    }
}

#[test]
fn one_way_backflow_recharge_and_disconnection() {
    let mut c = still_water();
    c.tanks.remove(0);
    c.connections.clear();
    c.aquifers[0].initial_pressure_pa = 7e6;
    c.aquifers[0].storage_sm3_pa = 9.5e-5;
    c.aquifers[0].productivity_sm3_s_pa = 9.5e-10;
    let end = c.run().unwrap().states.pop().unwrap();
    assert_eq!(end.aquifers[0].influx_sm3, 0.0);
    c.aquifers[0].allow_backflow = true;
    let end = c.run().unwrap().states.pop().unwrap();
    near(end.tanks[0].state.pressure_pa, 9e6, 1e-5);
    near(end.aquifers[0].pressure_pa, 8e6, 1e-5);
    near(end.aquifers[0].influx_sm3, -95.0, 1e-9);
    c.aquifers[0].productivity_sm3_s_pa = 0.0;
    let end = c.run().unwrap().states.pop().unwrap();
    assert_eq!(end.aquifers[0].influx_sm3, 0.0);
}

#[test]
fn hydrostatic_water_column_and_reversed_face() {
    let mut c = still_water();
    c.aquifers.clear();
    c.tanks[1].depth_m += 100.0;
    c.tanks[1].initial.pressure_pa += 100.0 * 9.80665 * 1000.0;
    let end = c.run().unwrap().states.pop().unwrap();
    near(end.connections[0].transfer_sm3.water, 0.0, 1e-10);
    c.tanks[1].initial.pressure_pa += 1e6;
    let direct = c.run().unwrap().states.pop().unwrap();
    assert!(direct.connections[0].transfer_sm3.water > 0.0);
    c.tanks.reverse();
    let link = &mut c.connections[0];
    std::mem::swap(&mut link.from, &mut link.to);
    let reversed = c.run().unwrap().states.pop().unwrap();
    near(
        direct.connections[0].transfer_sm3.water,
        -reversed.connections[0].transfer_sm3.water,
        1e-9,
    );
    near(
        direct.tanks[0].state.pressure_pa,
        reversed.tanks[1].state.pressure_pa,
        1e-5,
    );
    c.connections[0].transmissibility_m3 = 0.0;
    let isolated = c.run().unwrap().states.pop().unwrap();
    assert_eq!(isolated.connections[0].transfer_sm3, Components::default());
    assert_eq!(
        isolated.tanks[0].state.pressure_pa,
        c.tanks[0].initial.pressure_pa
    );
}

#[test]
fn two_linear_oil_tanks_follow_exact_backward_euler_and_converge() {
    let mut c = example();
    c.aquifers.clear();
    let inv_b = |p| 0.5 + p / 40e6;
    c.pvt.oil = Oil::Dead {
        points: [5e6, 25e6]
            .map(|p| Point {
                pressure_pa: p,
                b: 1.0 / inv_b(p),
                viscosity_pa_s: inv_b(p) * 1e-3,
            })
            .to_vec(),
    };
    for (i, t) in c.tanks.iter_mut().enumerate() {
        t.rock.compressibility_pa_inv = 0.0;
        t.initial = Initial {
            pressure_pa: [21e6, 19e6][i],
            sw: 0.0,
            sg: 0.0,
            rs: 0.0,
            rv: 0.0,
        };
    }
    // b/mu = 1000, C = V / 40 MPa. The weighted mean pressure is 19.8 MPa.
    c.connections[0].transmissibility_m3 = 1e-13;
    let decay = 1e-10 * (40e6 / 2000.0 + 40e6 / 3000.0);
    let time = 3e5;
    let mut previous = None;
    for n in [16, 32, 64] {
        c.schedule = vec![Period {
            duration_s: time,
            steps: n,
            controls: vec![],
        }];
        let factor = 1.0 + decay * time / f64::from(n);
        let states = c.run().unwrap().states;
        for (i, s) in states.iter().enumerate() {
            let [a, b] = [0, 1].map(|j| s.tanks[j].state.pressure_pa);
            near(a - b, 2e6 / factor.powi(i as i32), 1e-4);
            near(0.4 * a + 0.6 * b, 19.8e6, 1e-4);
            near(s.balance_error_sm3.oil, 0.0, 1e-8);
        }
        let end = states.last().unwrap();
        let err = end.tanks[0].state.pressure_pa - 19.8e6 - 1.2e6 * (-decay * time).exp();
        assert!(err > 0.0);
        if let Some(coarse) = previous {
            near(coarse / err, 2.0, 0.05);
        }
        previous = Some(err);
    }
}

#[test]
fn independent_single_tank_elimination_agrees_across_phase_changes() {
    for fixture in [
        include_str!("../bench/tank/cases/redissolution.json"),
        include_str!("../bench/tank/cases/wet_revap.json"),
        include_str!("../bench/tank/cases/rate_limit.json"),
        include_str!("../bench/tank/cases/three_phase.json"),
    ] {
        let Case::BlackOil(c) = serde_json::from_str(fixture).unwrap() else {
            panic!()
        };
        let scalar = c.run().unwrap();
        let graph = ConnectedBlackOil {
            schema_version: 1,
            min_pressure_pa: c.min_pressure_pa,
            max_pressure_pa: c.max_pressure_pa,
            pvt: c.pvt,
            relperm: c.relperm.unwrap(),
            density_kg_m3: example().density_kg_m3,
            tanks: vec![Tank {
                id: "T".into(),
                rock: c.rock,
                initial: c.initial,
                depth_m: 0.0,
                aquifer: false,
            }],
            connections: vec![],
            aquifers: vec![],
            schedule: c
                .schedule
                .into_iter()
                .map(|p| Period {
                    duration_s: p.duration_s,
                    steps: p.steps,
                    controls: vec![TankControl {
                        tank: "T".into(),
                        producer: p.producer,
                        injection_sm3_s: p.injection_sm3_s,
                        withdrawal_sm3_s: p.withdrawal_sm3_s,
                    }],
                })
                .collect(),
        };
        let report = graph.run().unwrap();
        for (row, b) in report.states.iter().zip(scalar.states) {
            let a = &row.tanks[0].state;
            near(a.pressure_pa, b.pressure_pa, 1e-3);
            near(a.sw, b.sw, 1e-10);
            near(a.sg, b.sg, 1e-10);
            assert_eq!(a.phase, b.phase);
            assert_eq!(a.active_control, b.active_control);
        }
    }
}

#[test]
fn aquifer_memory_and_face_ledger_survive_rejection() {
    let c = example();
    let mut sim = c.start().unwrap();
    let period = &c.schedule[0];
    sim.advance(period).unwrap();
    let mut reference = sim.clone();
    let before = serde_json::to_vec(sim.state()).unwrap();
    let mut bad = period.clone();
    bad.controls[0].injection_sm3_s.water = 1000.0;
    assert!(sim.advance(&bad).is_err());
    assert_eq!(before, serde_json::to_vec(sim.state()).unwrap());
    assert_eq!(
        serde_json::to_vec(sim.advance(period).unwrap()).unwrap(),
        serde_json::to_vec(reference.advance(period).unwrap()).unwrap()
    );
    let mut dry = c.clone();
    dry.aquifers[0].initial_water_sm3 = 0.1;
    let mut dry_sim = dry.start().unwrap();
    assert!(dry_sim
        .advance(period)
        .unwrap_err()
        .contains("remaining aquifer water"));
    assert_eq!(dry_sim.state().time_s, 0.0);
    assert_eq!(dry_sim.state().aquifers[0].influx_sm3, 0.0);
}

#[test]
fn shut_in_preserves_aquifer_support_and_refines_at_fixed_event_time() {
    let mut c = example();
    let mut increments = Vec::new();
    let mut previous = 0.0;
    for steps in [5, 10, 20, 40, 80] {
        for p in &mut c.schedule {
            p.steps = steps;
        }
        let states = c.run().unwrap().states;
        let shut = &states[steps as usize];
        let end = states.last().unwrap();
        near(shut.time_s, 432000.0, 1e-9);
        near(end.time_s, 864000.0, 1e-9);
        near(end.produced_sm3.oil, 21.6, 1e-8);
        assert_eq!(shut.produced_sm3, end.produced_sm3);
        assert!(end.tanks[0].state.pressure_pa > shut.tanks[0].state.pressure_pa);
        let water = end.aquifers[0].influx_sm3;
        assert!(water > shut.aquifers[0].influx_sm3);
        near(
            end.tanks.iter().map(|t| t.net_inflow_sm3.water).sum(),
            water,
            1e-8,
        );
        for s in &states {
            near(s.aquifers[0].step_error_sm3, 0.0, 1e-8);
            near(s.balance_error_sm3.water, 0.0, 1e-7);
        }
        if steps > 5 {
            increments.push(water - previous);
        }
        previous = water;
    }
    for pair in increments.windows(2) {
        assert!(pair[1] > 0.0 && pair[1] < pair[0]);
    }
}

#[test]
fn invalid_graphs_and_controls_fail_before_simulation() {
    let mut c = example();
    c.connections[0].to = "missing".into();
    assert!(c.validate().unwrap_err().contains("unknown tank"));
    let mut c = example();
    c.tanks[1].id = c.tanks[0].id.clone();
    assert!(c.validate().unwrap_err().contains("duplicate"));
    let mut c = example();
    c.connections.push(c.connections[0].clone());
    assert!(c.validate().unwrap_err().contains("duplicate"));
    let mut c = example();
    c.aquifers[0].storage_sm3_pa = 0.0;
    assert!(c.validate().is_err());
    let mut c = example();
    let second = c.schedule[0].controls[0].clone();
    c.schedule[0].controls.push(second);
    assert!(c.validate().unwrap_err().contains("duplicate control"));
    let mut c = example();
    c.tanks[0].aquifer = true;
    assert!(c.validate().unwrap_err().contains("only water"));
    let mut c = still_water();
    c.aquifers.clear();
    c.connections.clear();
    c.tanks[0].rock.compressibility_pa_inv = 0.0;
    assert!(c.run().unwrap_err().contains("singular"));
}
