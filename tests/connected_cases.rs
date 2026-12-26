//! Physical events in the paired fixtures, independent of Darcy output.
//! Day zero is the accepted initial state in every connected report.
use rumbal::{
    tank::{connected::ConnectedBlackOil, ActiveControl, Phase},
    Case,
};

fn read(input: &str) -> ConnectedBlackOil {
    let Case::ConnectedBlackOil(model) = serde_json::from_str(input).unwrap() else {
        panic!("expected connected_black_oil")
    };
    model
}

#[test]
fn closed_tanks_approach_equilibrium_without_overshooting() {
    let model = read(include_str!("../bench/connected/cases/equilibration.json"));
    let states = model.run().unwrap().states;
    assert_eq!(states.len(), 9);
    for pair in states.windows(2) {
        let [left, right] = [0, 1].map(|i| pair[1].tanks[i].state.pressure_pa);
        assert!(left < pair[0].tanks[0].state.pressure_pa);
        assert!(right > pair[0].tanks[1].state.pressure_pa);
        assert!(left > right);
        assert!(pair[1].connections[0].rate_sm3_s.oil > 0.0);
    }
}

#[test]
fn bubble_and_dew_crossings_are_local_to_each_tank() {
    let live = read(include_str!("../bench/connected/cases/bubblepoint.json"));
    for (day, s) in live.run().unwrap().states.iter().enumerate() {
        let a = &s.tanks[0].state;
        let b = &s.tanks[1].state;
        assert_eq!(a.sg > 0.0, day >= 3);
        assert_eq!(b.phase, Phase::Oil);
        if day >= 3 {
            assert_eq!(a.phase, Phase::Both);
            // T2 stays undersaturated. Gas entering T1 travels in oil only.
            let q = s.connections[0].rate_sm3_s;
            assert!(q.oil < 0.0);
            assert!((q.gas - b.rs * q.oil).abs() < 1e-12 * q.gas.abs());
        }
    }
    let wet = read(include_str!("../bench/connected/cases/wet_gas.json"));
    for (day, s) in wet.run().unwrap().states.iter().enumerate() {
        for cell in &s.tanks {
            assert_eq!(cell.state.so > 0.0, day > 0);
            assert!(cell.state.rv > 0.0);
        }
    }
}

#[test]
fn horizontal_flow_reverses_after_injection_begins() {
    let model = read(include_str!("../bench/connected/cases/flow_reversal.json"));
    let states = model.run().unwrap().states;
    assert_eq!(states.len(), 10);
    for (day, s) in states.iter().enumerate().skip(1) {
        assert_eq!(s.tanks[1].state.injection_sm3_s.water > 0.0, day >= 4);
        let sign = if day < 5 { 1.0 } else { -1.0 };
        let q = s.connections[0].rate_sm3_s;
        assert!(sign * q.water > 0.0 && sign * q.oil > 0.0);
        assert!(sign * (s.tanks[0].state.pressure_pa - s.tanks[1].state.pressure_pa) > 0.0);
    }
}

#[test]
fn vertical_face_has_opposite_phase_directions() {
    let model = read(include_str!("../bench/connected/cases/countercurrent.json"));
    for s in model.run().unwrap().states.iter().skip(1) {
        let top = &s.tanks[0].state;
        let base = &s.tanks[1].state;
        assert!(base.pressure_pa > top.pressure_pa);
        let q = s.connections[0].rate_sm3_s;
        // The liquids move down despite higher pressure below. Remove the
        // downward dissolved-gas stream to obtain the free gas flux.
        assert!(q.oil > 0.0 && q.water > 0.0);
        assert!(q.gas - top.rs * q.oil < 0.0);
    }
}

#[test]
fn finite_water_support_declines_and_responds_to_production_cut() {
    let model = read(include_str!("../bench/connected/cases/finite_aquifer.json"));
    let states = model.run().unwrap().states;
    for pair in states.windows(2) {
        let aq = &pair[1].tanks[1];
        assert!(aq.aquifer);
        assert_eq!(aq.state.sw, 1.0);
        assert!(aq.state.pressure_pa < pair[0].tanks[1].state.pressure_pa);
        assert!(aq.state.pressure_pa > pair[1].tanks[0].state.pressure_pa);
        let transfer = pair[1].connections[0].transfer_sm3;
        assert_eq!((transfer.oil, transfer.gas), (0.0, 0.0));
        assert!(transfer.water < pair[0].connections[0].transfer_sm3.water);
        assert!(
            (aq.state.inventory_sm3.water
                - states[0].tanks[1].state.inventory_sm3.water
                - transfer.water)
                .abs()
                < 1e-5
        );
    }
    // The reservoir briefly repressurizes when production falls on day 6.
    assert!(states[6].tanks[0].state.pressure_pa > states[5].tanks[0].state.pressure_pa);
    assert!(states[6].connections[0].rate_sm3_s.water > states[5].connections[0].rate_sm3_s.water);
}

#[test]
fn distributed_aquifer_drawdown_decreases_with_distance() {
    let model = read(include_str!("../bench/connected/cases/aquifer_chain.json"));
    let states = model.run().unwrap().states;
    for s in states.iter().skip(1) {
        assert_eq!(s.tanks.len(), 4);
        for pair in s.tanks.windows(2) {
            assert!(pair[1].aquifer);
            assert!(pair[0].state.pressure_pa < pair[1].state.pressure_pa);
            assert!(pair[1].state.pressure_pa < states[0].tanks[1].state.pressure_pa);
            assert!(pair[1].net_inflow_sm3.water < 0.0);
        }
        for link in &s.connections {
            let q = link.rate_sm3_s;
            assert!(q.water < 0.0 && q.oil == 0.0 && q.gas == 0.0);
        }
    }
}

#[test]
fn water_support_reaches_a_producer_through_an_intervening_tank() {
    let mut model = read(include_str!(
        "../bench/connected/cases/aquifer_support.json"
    ));
    let supported = model.run().unwrap().states;
    // Remove the water cell and its face but keep the production schedule.
    model.tanks.pop();
    model.connections.pop();
    let isolated = model.run().unwrap().states;
    assert_eq!(supported.len(), isolated.len());
    for (a, b) in supported.iter().zip(&isolated).skip(1) {
        for i in 0..2 {
            assert!(a.tanks[i].state.pressure_pa > b.tanks[i].state.pressure_pa);
            assert_eq!(a.tanks[i].state.phase, Phase::Both);
        }
        let inner = a.connections[0].rate_sm3_s;
        assert!(inner.oil < 0.0 && inner.gas < 0.0 && inner.water < 0.0);
        let outer = a.connections[1].rate_sm3_s;
        assert!(outer.water < 0.0 && outer.oil == 0.0 && outer.gas == 0.0);
    }
}

#[test]
fn operating_constraints_switch_on_the_expected_days() {
    for (input, change, before, after) in [
        (
            include_str!("../bench/connected/cases/rate_limit.json"),
            3,
            ActiveControl::OilRate,
            ActiveControl::BhpLimit,
        ),
        (
            include_str!("../bench/connected/cases/three_phase.json"),
            5,
            ActiveControl::OilRate,
            ActiveControl::GasRate,
        ),
        (
            include_str!("../bench/connected/cases/waterflood.json"),
            6,
            ActiveControl::OilRate,
            ActiveControl::Bhp,
        ),
    ] {
        let model = read(input);
        for (day, s) in model.run().unwrap().states.iter().enumerate().skip(1) {
            assert_eq!(
                s.tanks[0].state.active_control,
                if day < change { before } else { after }
            );
        }
    }
}

#[test]
fn waterflood_uses_both_arms_of_the_loop() {
    let model = read(include_str!("../bench/connected/cases/waterflood.json"));
    for s in model.run().unwrap().states.iter().skip(1) {
        // The generator orders faces 1→2, 1→3, 2→4 and 3→4. Water flows
        // from the injector at 4 through both paths to the producer at 1.
        assert_eq!(s.connections.len(), 4);
        assert!(s.connections.iter().all(|c| c.rate_sm3_s.water < 0.0));
        let [a, b, c, d] = [0, 1, 2, 3].map(|i| s.connections[i].transfer_sm3.water);
        for (cell, net) in s.tanks.iter().zip([-a - b, a - c, b - d, c + d]) {
            assert!((cell.net_inflow_sm3.water - net).abs() < 1e-9);
        }
    }
}
