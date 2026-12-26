//! Analytical limits, independent manufactured inventories and phase/control
//! events. The live Darcy comparison is a separate test in test_tank_compare.py.
use rumbal::{
    tank::{
        pvt::{Gas, Oil, Point},
        ActiveControl, BlackOil, Components, Control, Initial, Period, Phase,
    },
    Case,
};

fn read(input: &str) -> BlackOil {
    let Case::BlackOil(tank) = serde_json::from_str(input).unwrap() else {
        panic!("expected black_oil")
    };
    tank
}
fn audit_example() -> BlackOil {
    read(include_str!("../examples/black_oil.json"))
}
fn near(x: f64, y: f64, tol: f64) {
    assert!((x - y).abs() <= tol, "{x} vs {y}, absolute tolerance {tol}");
}
fn transfer(days: u32) -> Period {
    Period {
        duration_s: f64::from(days) * 86400.0,
        steps: days,
        producer: None,
        injection_sm3_s: Components::default(),
        withdrawal_sm3_s: Components::default(),
    }
}

#[test]
fn prescribed_transfers_recover_classical_oil_survey() {
    let case = audit_example();
    let states = case.run().unwrap().states;
    assert_eq!(states.len(), 11);
    // Known independent totals from cumulative surface transfers.
    for (k, s) in states.iter().enumerate() {
        let d = k as f64;
        near(s.time_s, 86400.0 * d, 0.0);
        near(s.inventory_sm3.oil, 1000.0 - 20.0 * d, 1e-9);
        near(s.inventory_sm3.water, 500.0 + 10.0 * d, 1e-9);
        near(s.inventory_sm3.gas, 130000.0 - 2950.0 * d, 1e-8);
        near(s.so + s.sg + s.sw, 1.0, 5e-16);
        assert!(s.so > 0.0 && s.sg > 0.0 && s.sw > 0.0);
        assert_eq!(s.phase, Phase::Both);
    }
    let end = &states[10];
    near(end.pressure_pa, 15e6, 1e-6);
    near(end.pore_volume_m3, 1980.0, 1e-9);
    near(end.rs, 80.0, 1e-10);
    let Case::OilBalance(survey) =
        serde_json::from_str(include_str!("../examples/oil_balance.json")).unwrap()
    else {
        panic!()
    };
    let row = survey.run().unwrap().rows.remove(0);
    near(end.so * end.pore_volume_m3, row.oil_volume_m3, 1e-9);
    near(end.sw * end.pore_volume_m3, row.water_volume_m3, 1e-9);
    near(end.sg * end.pore_volume_m3, row.gas_volume_m3, 1e-9);
}

#[test]
fn prescribed_inventory_is_independent_of_subdivision() {
    let mut case = audit_example();
    for steps in [1, 3, 11, 57] {
        case.schedule[0].steps = steps;
        let end = case.run().unwrap().states.pop().unwrap();
        near(end.pressure_pa, 15e6, 1e-5);
        near(end.inventory_sm3.gas, 100500.0, 1e-8);
    }
}

fn point(pressure_pa: f64, b: f64) -> Point {
    Point {
        pressure_pa,
        b,
        viscosity_pa_s: 0.001,
    }
}

#[test]
fn ideal_dry_gas_reproduces_p_over_z_exactly() {
    let mut c = audit_example();
    c.initial = Initial {
        pressure_pa: 20e6,
        sw: 0.0,
        sg: 1.0,
        rs: 0.0,
        rv: 0.0,
    };
    c.rock.compressibility_pa_inv = 0.0;
    // 1/B_g = p / (0.1 MPa), so initial G = 400,000 standard m3.
    c.pvt.gas = Gas::Dry {
        points: vec![point(5e6, 0.02), point(25e6, 0.004)],
    };
    c.schedule = vec![transfer(6)];
    c.schedule[0].withdrawal_sm3_s.gas = 40000.0 / 86400.0;
    for (i, s) in c.run().unwrap().states.iter().enumerate() {
        near(s.pressure_pa, 20e6 - i as f64 * 2e6, 1e-6);
        assert_eq!((s.sg, s.sw, s.so, s.phase), (1.0, 0.0, 0.0, Phase::Gas));
    }
}

#[test]
fn pure_water_matches_quadratic_rock_root() {
    let mut c = audit_example();
    c.initial = Initial {
        pressure_pa: 20e6,
        sw: 1.0,
        sg: 0.0,
        rs: 0.0,
        rv: 0.0,
    };
    c.pvt.water.compressibility_pa_inv = 0.0;
    c.schedule = vec![transfer(1)];
    c.schedule[0].withdrawal_sm3_s.water = 20.0 / 86400.0;
    let s = c.run().unwrap().states.pop().unwrap();
    assert_eq!(s.phase, Phase::Water);
    assert_eq!((s.so, s.sg, s.sw, s.rs, s.rv), (0.0, 0.0, 1.0, 0.0, 0.0));
    near(s.pressure_pa, 15e6, 1e-5);
}

#[test]
fn two_way_phase_partition_round_trip() {
    let mut c = read(include_str!("../bench/tank/cases/wet_gas.json"));
    // Manufacture a two-phase fixture from the hand example in black-oil.md.
    c.initial = Initial {
        pressure_pa: 20e6,
        sw: 0.2,
        sg: 0.3,
        rs: 100.0,
        rv: 0.002,
    };
    c.rock.reference_pressure_pa = 20e6;
    c.rock.pore_volume_m3 = 1000.0;
    c.rock.compressibility_pa_inv = 1e-8;
    c.pvt.water.reference_pressure_pa = 20e6;
    c.pvt.water.b = 1.0;
    c.min_pressure_pa = 15e6;
    c.max_pressure_pa = 25e6;
    if let Oil::Live { branches } = &mut c.pvt.oil {
        branches.truncate(2);
        for (i, branch) in branches.iter_mut().enumerate() {
            branch.rs = i as f64 * 200.0;
            let pb = 10e6 + i as f64 * 20e6;
            branch.points = vec![point(pb, 1.25), point(pb + 30e6, 1.20)];
        }
    }
    if let Gas::Wet { branches } = &mut c.pvt.gas {
        branches.truncate(2);
        for (i, branch) in branches.iter_mut().enumerate() {
            branch.pressure_pa = 10e6 + i as f64 * 20e6;
            branch.points[0].rv = 0.002;
            branch.points[0].b = 0.01;
        }
    }
    c.schedule = vec![transfer(1), transfer(1)];
    c.schedule[0].withdrawal_sm3_s.oil = 5.0 / 86400.0;
    c.schedule[1].injection_sm3_s.oil = 5.0 / 86400.0;
    let states = c.run().unwrap().states;
    for i in [0, 2] {
        let s = &states[i];
        near(s.inventory_sm3.oil, 460.0, 1e-9);
        near(s.inventory_sm3.water, 200.0, 1e-9);
        near(s.inventory_sm3.gas, 70000.0, 1e-8);
        near(s.so, 0.5, 1e-12);
        near(s.sg, 0.3, 1e-12);
        near(s.pressure_pa, 20e6, 1e-6);
    }
    assert!(states[1].pressure_pa < states[0].pressure_pa);
}

fn linear_bhp_case() -> BlackOil {
    let mut c = read(include_str!("../bench/tank/cases/dead_oil.json"));
    c.initial = Initial {
        pressure_pa: 20e6,
        sw: 0.0,
        sg: 0.0,
        rs: 0.0,
        rv: 0.0,
    };
    c.rock.compressibility_pa_inv = 0.0;
    c.rock.pore_volume_m3 = 1000.0;
    // b=1/B=0.5+p/40e6, b/mu fixed at 1000. kro=1.
    c.max_pressure_pa = 30e6;
    let mut hi = point(30e6, 0.8);
    hi.viscosity_pa_s = 0.00125;
    let mut lo = point(10e6, 1.0 / 0.75);
    lo.viscosity_pa_s = 0.00075;
    c.min_pressure_pa = 10e6;
    c.pvt.oil = Oil::Dead {
        points: vec![lo, hi],
    };
    let producer = c.schedule[0].producer.as_mut().unwrap();
    producer.connection_m3 = 1e-13;
    producer.control = Control::Bhp { pressure_pa: 12e6 };
    c
}

#[test]
fn implicit_bhp_matches_linear_storage_solution() {
    let c = linear_bhp_case();
    let decay: f64 = 1.0 + 86400.0 * 1e-10 / (1000.0 / 40e6);
    for (i, s) in c.run().unwrap().states.iter().enumerate() {
        let expected = 12e6 + 8e6 / decay.powi(i as i32);
        near(s.pressure_pa, expected, 1e-5);
        if i > 0 {
            near(s.production_sm3_s.oil, 1e-10 * (expected - 12e6), 1e-15);
        }
    }
}

#[test]
fn implicit_bhp_converges_to_continuous_solution_at_first_order() {
    let mut c = linear_bhp_case();
    // C dp/dt = -J (p - p_bh). Compare at the same final time, not at
    // the same number of steps. Backward Euler overpredicts pressure.
    let t = c.schedule[0].duration_s;
    let exact = 12e6 + 8e6 * (-t * 1e-10 / (1000.0 / 40e6)).exp();
    let mut previous = None;
    for steps in [32, 64, 128] {
        c.schedule[0].steps = steps;
        let last = c.run().unwrap().states.pop().unwrap();
        near(last.time_s, t, 1e-8);
        let err = last.pressure_pa - exact;
        assert!(err > 0.0);
        if let Some(coarse) = previous {
            near(coarse / err, 2.0, 0.05);
        }
        previous = Some(err);
    }
}

#[test]
fn shut_in_at_bubble_or_dew_point_preserves_phase() {
    let mut bubble = read(include_str!("../bench/tank/cases/bubblepoint.json"));
    bubble.initial.pressure_pa = 2900.0 * 6894.75729316836;
    let dew = read(include_str!("../bench/tank/cases/wet_gas.json"));
    for (mut c, expected) in [(bubble, Phase::Oil), (dew, Phase::Gas)] {
        c.schedule = vec![transfer(4)];
        let states = c.run().unwrap().states;
        for s in states {
            assert_eq!(s.phase, expected);
            near(s.pressure_pa, c.initial.pressure_pa, 1e-6);
            if expected == Phase::Oil {
                assert_eq!(s.sg, 0.0);
            } else {
                assert_eq!(s.so, 0.0);
            }
        }
    }
}

#[test]
fn bubble_dew_and_control_transitions() {
    let live = read(include_str!("../bench/tank/cases/redissolution.json"))
        .run()
        .unwrap()
        .states;
    for (day, s) in live.iter().enumerate() {
        if (3..7).contains(&day) {
            assert!(s.sg > 0.0);
            assert_eq!(s.phase, Phase::Both);
        } else {
            assert_eq!(s.sg, 0.0);
            assert_eq!(s.phase, Phase::Oil);
        }
    }
    let wet = read(include_str!("../bench/tank/cases/wet_revap.json"))
        .run()
        .unwrap()
        .states;
    for (day, s) in wet.iter().enumerate() {
        if (1..5).contains(&day) {
            assert!(s.so > 0.0);
            assert_eq!(s.phase, Phase::Both);
        } else {
            assert_eq!(s.so, 0.0);
            assert_eq!(s.phase, Phase::Gas);
        }
    }
    let limit = read(include_str!("../bench/tank/cases/rate_limit.json"))
        .run()
        .unwrap()
        .states;
    for (day, s) in limit.iter().enumerate().skip(1) {
        assert_eq!(
            s.active_control,
            if day < 3 {
                ActiveControl::OilRate
            } else {
                ActiveControl::BhpLimit
            }
        );
    }
}

#[test]
fn rollback_keeps_accepted_history() {
    let c = audit_example();
    let mut sim = c.start().unwrap();
    let period = &c.schedule[0];
    sim.advance(period).unwrap();
    let mut control = sim.clone();
    let mut invalid = period.clone();
    invalid.withdrawal_sm3_s.oil = 1.0;
    assert!(sim.advance(&invalid).unwrap_err().contains("nonnegative"));
    let mut unbracketed = period.clone();
    unbracketed.injection_sm3_s.water = 0.1;
    assert!(sim
        .advance(&unbracketed)
        .unwrap_err()
        .contains("no volume balance root"));
    assert_eq!(sim.state().time_s, 86400.0);
    let retried = sim.advance(period).unwrap();
    let expected = control.advance(period).unwrap();
    assert_eq!(retried.inventory_sm3, expected.inventory_sm3);
    assert_eq!(retried.pressure_pa, expected.pressure_pa);
    assert_eq!(retried.balance_error_sm3, expected.balance_error_sm3);
}

#[test]
fn rejects_nonunique_unbracketed_and_invalid_cases() {
    let mut c = audit_example();
    c.min_pressure_pa = 16e6;
    assert!(c.run().unwrap_err().contains("no volume balance root"));
    let mut c = audit_example();
    c.initial.rs = 33.0;
    assert!(c.validate().is_err());
    c.initial.sg = 0.9;
    assert!(c.validate().is_err());
    let mut c = audit_example();
    c.initial = Initial {
        pressure_pa: 20e6,
        sw: 1.0,
        sg: 0.0,
        rs: 0.0,
        rv: 0.0,
    };
    c.rock.compressibility_pa_inv = 0.0;
    c.pvt.water.compressibility_pa_inv = 0.0;
    c.schedule = vec![transfer(1)];
    assert!(c.run().unwrap_err().contains("ambiguous"));
    let mut c = read(include_str!("../bench/tank/cases/bhp.json"));
    c.schedule[0].withdrawal_sm3_s.oil = 1.0;
    assert!(c.validate().is_err());
    c.schedule[0].withdrawal_sm3_s.oil = 0.0;
    c.relperm.as_mut().unwrap().water_oil[2].kr = 0.0;
    assert!(c.validate().is_err());
    c.relperm = None;
    assert!(c.validate().is_err());
}
