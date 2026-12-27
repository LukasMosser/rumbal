//! A stock-tank liquid target combines oil and water, including the oil in wet gas.
use rumbal::{
    tank::{
        connected::{ConnectedBlackOil, Period, Tank, TankControl},
        ActiveControl, BlackOil, Components, Control, State,
    },
    Case,
};

fn load(input: &str) -> BlackOil {
    let Case::BlackOil(mut case) = serde_json::from_str(input).unwrap() else {
        panic!()
    };
    case.schedule.truncate(1);
    case.schedule[0].duration_s = 86400.;
    case.schedule[0].steps = 1;
    case
}

fn solutions(case: &BlackOil) -> [State; 2] {
    let period = &case.schedule[0];
    let connected = ConnectedBlackOil {
        schema_version: 1,
        pvt: case.pvt.clone(),
        relperm: case.relperm.clone().unwrap(),
        density_kg_m3: Components {
            oil: 850.,
            water: 1000.,
            gas: 1.,
        },
        max_pressure_pa: case.max_pressure_pa,
        min_pressure_pa: case.min_pressure_pa,
        tanks: vec![Tank {
            id: "one".into(),
            depth_m: 1800.,
            rock: case.rock.clone(),
            initial: case.initial,
            aquifer: false,
        }],
        connections: vec![],
        aquifers: vec![],
        schedule: vec![Period {
            steps: 1,
            duration_s: period.duration_s,
            controls: vec![TankControl {
                tank: "one".into(),
                producer: period.producer,
                injection_sm3_s: period.injection_sm3_s,
                withdrawal_sm3_s: Components::default(),
            }],
        }],
    };
    [
        case.run().unwrap().states.pop().unwrap(),
        connected
            .run()
            .unwrap()
            .states
            .pop()
            .unwrap()
            .tanks
            .pop()
            .unwrap()
            .state,
    ]
}

fn target(rate_sm3_s: f64) -> Control {
    serde_json::from_value(serde_json::json!({
        "type": "liquid_rate", "rate_sm3_s": rate_sm3_s, "min_bhp_pa": 15e6
    }))
    .unwrap()
}

#[test]
fn recovers_drawdown_of_pressure_controlled_mixed_producer() {
    let mut case = load(include_str!("../bench/tank/cases/three_phase.json"));
    case.schedule[0].producer.as_mut().unwrap().control = Control::Bhp { pressure_pa: 17e6 };
    let reference = case.run().unwrap().states.pop().unwrap();
    let rate = reference.production_sm3_s;
    assert!(rate.oil > 0. && rate.water > 0. && rate.gas > 0.);
    let requested = rate.oil + rate.water;
    case.schedule[0].producer.as_mut().unwrap().control = target(requested);
    for result in solutions(&case) {
        assert_eq!(result.active_control, ActiveControl::LiquidRate);
        assert!((result.bhp_pa.unwrap() - 17e6).abs() < 1e-5);
        assert!((result.pressure_pa - reference.pressure_pa).abs() < 1e-5);
        let q = result.production_sm3_s;
        assert!((q.oil + q.water - requested).abs() < 1e-12 * requested);
        assert!((q.oil - rate.oil).abs() < 1e-12 * requested);
        assert!(result
            .balance_error_sm3
            .values()
            .iter()
            .all(|v| v.abs() < 1e-6));
    }
}

#[test]
fn liquid_counts_vaporized_oil() {
    let mut case = load(include_str!("../bench/tank/cases/wet_gas.json"));
    case.initial.rv = 0.00015;
    case.schedule[0].producer.as_mut().unwrap().control = target(1e-5);
    for result in solutions(&case) {
        assert_eq!(result.active_control, ActiveControl::LiquidRate);
        let q = result.production_sm3_s;
        assert_eq!(result.so, 0.);
        assert!(q.oil > 0.);
        assert!((q.oil - q.gas * result.rv).abs() < 1e-15);
        assert!((q.oil + q.water - 1e-5).abs() < 1e-16);
    }
}

#[test]
fn zero_target_closes_and_positive_target_respects_pressure_floor() {
    let mut case = load(include_str!("../bench/tank/cases/three_phase.json"));
    case.schedule[0].producer.as_mut().unwrap().control = target(0.);
    for state in solutions(&case) {
        assert_eq!(state.active_control, ActiveControl::Closed);
        assert_eq!(state.production_sm3_s, Components::default());
    }
    case.schedule[0].producer.as_mut().unwrap().control = target(10.);
    for state in solutions(&case) {
        assert_eq!(state.active_control, ActiveControl::BhpLimit);
        assert_eq!(state.bhp_pa, Some(15e6));
        let liquid = state.production_sm3_s.oil + state.production_sm3_s.water;
        assert!(liquid > 0. && liquid < 10.);
    }
    case.schedule[0].producer.as_mut().unwrap().control = target(-1.);
    assert!(case.validate().unwrap_err().contains("rate_sm3_s"));
}

#[test]
fn first_oil_in_large_water_cell_requires_component_ledger_refinement() {
    let Case::ConnectedBlackOil(mut case) =
        serde_json::from_str(include_str!("../examples/connected_black_oil.json")).unwrap()
    else {
        panic!()
    };
    // The volume-scaled residual used to pass while local oil closure failed
    // by 1.09e-7 Sm³. Only 772 Sm³ of oil enters 50 million m³ of pore space.
    case.aquifers.clear();
    case.connections[0].transmissibility_m3 = 1.093e-10;
    case.pvt.water.compressibility_pa_inv = 4e-10;
    for (t, (pv, sw, rs)) in case
        .tanks
        .iter_mut()
        .zip([(15e6, 0.5, 100.), (50e6, 1., 0.)])
    {
        t.rock.compressibility_pa_inv = 2e-10;
        t.rock.pore_volume_m3 = pv;
        t.initial.pressure_pa = 20.4e6;
        t.initial.sw = sw;
        t.initial.sg = 0.;
        t.initial.rs = rs;
    }
    case.schedule.truncate(1);
    let step = &mut case.schedule[0];
    step.steps = 1;
    step.duration_s = 864000.;
    let well = &mut step.controls[0];
    well.injection_sm3_s.water = 0.013;
    let producer = well.producer.as_mut().unwrap();
    producer.connection_m3 = 2e-11;
    producer.control = Control::LiquidRate {
        rate_sm3_s: 0.008,
        min_bhp_pa: 10e6,
    };
    let end = case.run().unwrap().states.pop().unwrap();
    let east = &end.tanks[1];
    let oil = east.state.inventory_sm3.oil;
    assert!((770.0..775.0).contains(&oil));
    assert!((oil + end.connections[0].transfer_sm3.oil).abs() <= 1e-10 * oil);
    assert!((east.state.inventory_sm3.gas / oil - 100.).abs() < 1e-8);
}
