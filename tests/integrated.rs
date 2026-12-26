//! Independent limiting solutions and end-to-end checks of the BHP iteration.
use rumbal::{
    production::{Mode, Period, Production, PRESSURE_TOLERANCE_PA},
    tank::{
        connected::TankControl,
        pvt::{Oil, Point, Rock},
        Components, Initial,
    },
    Case,
};
use std::f64::consts::PI;

fn read(data: &str) -> Production {
    let Case::Production(m) = serde_json::from_str(data).unwrap() else {
        panic!()
    };
    m
}

fn shared() -> Production {
    read(include_str!("../examples/production.json"))
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} vs {b} (tol {tol})");
}

const MU: f64 = 0.1;
const WI: f64 = 1.8e-11;
const P0: f64 = 20e6;
const PV: f64 = 1000.;
const CR: f64 = 1e-8;

// Symmetry reduces the two completion equations and the common trunk to
// one linear resistance, in series with quadratic rock storage.
fn symmetric() -> Production {
    let mut m = shared();
    let r = &mut m.reservoir;
    r.connections.clear();
    r.tanks.remove(1);
    r.pvt.oil = Oil::Dead {
        points: [r.min_pressure_pa, r.max_pressure_pa]
            .map(|pressure_pa| Point {
                pressure_pa,
                b: 1.,
                viscosity_pa_s: MU,
            })
            .to_vec(),
    };
    for t in &mut r.tanks {
        t.depth_m = 0.;
        t.initial = Initial {
            pressure_pa: P0,
            sw: 0.,
            sg: 0.,
            rs: 0.,
            rv: 0.,
        };
        t.rock = Rock {
            reference_pressure_pa: P0,
            compressibility_pa_inv: CR,
            pore_volume_m3: PV,
        };
    }
    for w in &mut m.wells {
        w.connection_m3 = WI;
        w.initial_bhp_pa = 10e6;
    }
    for link in &mut m.network.links {
        link.pipe.rise_m = 0.;
        link.pipe.length_m = if link.from == "M" { 700. } else { 250. };
        link.pipe.diameter_m = 0.05;
        link.pipe.segments = 1;
        link.loss_coefficient = 0.;
    }
    m.schedule = vec![Period {
        duration_s: 30_000.,
        steps: 6,
        separator_pressure_pa: 8e6,
        shut_wells: vec![],
        controls: vec![],
    }];
    m
}

#[test]
fn quadratic_storage_and_poiseuille_shared_trunk_match_every_step() {
    let m = symmetric();
    let report = m.run().unwrap();
    let surface = 128. * MU * (500. + 2. * 700.) / (PI * 0.05_f64.powi(4));
    let resistance = MU / WI + surface;
    let mut prev = P0;
    let mut total = 0.;
    for step in report.states {
        // Solve for drawdown d = p_old - p_new. Select the small root of
        // a d^2 - b d + c = 0 by rationalization to avoid cancellation.
        let a = PV * CR * CR / 2.;
        let b = PV * CR * (1. + CR * (prev - P0)) + 5000. / resistance;
        let c = 5000. * (prev - 8e6) / resistance;
        let p = prev - 2. * c / (b + (b * b - 4. * a * c).sqrt());
        let q = (p - 8e6) / resistance;
        for (i, w) in ["P1", "P2"].iter().enumerate() {
            assert_eq!(step.modes[*w], Mode::Flowing);
            near(step.reservoir.tanks[i].state.pressure_pa, p, 0.001);
            near(step.bhp_pa[*w], 8e6 + q * surface, 0.001);
            near(step.rates_sm3_s[*w].oil, q, 2e-13);
        }
        total += 2. * 5000. * q;
        near(step.exported_sm3.oil, total, 2e-8);
        assert_eq!(step.exported_sm3.gas, 0.);
        assert!(step
            .gathering
            .links
            .iter()
            .all(|l| l.traverse.profile[0].reynolds < 2000.));
        prev = p;
    }
}

#[test]
fn opening_second_producer_interferes_through_trunk_only() {
    let m = symmetric();
    let p = &m.schedule[0];
    let mut single = m.start().unwrap();
    let mut both = single.clone();
    let mut shut = p.clone();
    shut.shut_wells.push("P2".into());
    let one = single.advance(&shut).unwrap();
    let two = both.advance(p).unwrap();
    assert_eq!(one.modes["P2"], Mode::Shut);
    assert_eq!(one.rates_sm3_s["P2"], Components::default());
    near(one.reservoir.tanks[1].state.pressure_pa, P0, 1e-5);
    assert!(one.rates_sm3_s["P1"].oil > two.rates_sm3_s["P1"].oil);
    assert!(one.bhp_pa["P1"] < two.bhp_pa["P1"]);
    assert!(one.exported_sm3.oil < two.exported_sm3.oil);
    let restarted = single.advance(p).unwrap();
    assert_eq!(restarted.modes["P2"], Mode::Flowing);
    assert!(restarted.rates_sm3_s["P2"].oil > restarted.rates_sm3_s["P1"].oil);
}

#[test]
fn restriction_dissipates_excess_and_backpressure_closes_the_well() {
    let mut m = symmetric();
    m.wells[0].min_bhp_pa = Some(15e6);
    let mut sim = m.start().unwrap();
    let mut p = m.schedule[0].clone();
    let s = sim.advance(&p).unwrap();
    assert_eq!(s.modes["P1"], Mode::BhpLimit);
    near(s.bhp_pa["P1"], 15e6, PRESSURE_TOLERANCE_PA);
    near(
        s.gathering.pressures_pa["P1"] + s.restriction_pa["P1"],
        15e6,
        1e-6,
    );
    assert!(s.restriction_pa["P1"] > 0.);
    assert_eq!(s.restriction_pa["P2"], 0.);
    p.separator_pressure_pa = 21e6;
    let stopped = sim.advance(&p).unwrap();
    assert!(stopped.modes.values().all(|&v| v == Mode::Closed));
    assert_eq!(s.exported_sm3, stopped.exported_sm3);
    assert_eq!(
        sim.advance(&m.schedule[0]).unwrap().modes["P1"],
        Mode::BhpLimit
    );
}

fn supported() -> Production {
    let mut m = read(include_str!("../bench/production/cases/single_oil.json"));
    let Case::ConnectedBlackOil(mut r) =
        serde_json::from_str(include_str!("../examples/connected_black_oil.json")).unwrap()
    else {
        panic!()
    };
    r.schedule.clear();
    m.reservoir = r;
    m.wells[0].tank = "west".into();
    m.wells[0].connection_m3 = 2e-13;
    m.network.links[0].pipe.rise_m = 1500.;
    m.schedule = vec![Period {
        duration_s: 3. * 86400.,
        steps: 3,
        separator_pressure_pa: 6e6,
        shut_wells: vec![],
        controls: vec![TankControl {
            tank: "east".into(),
            producer: None,
            injection_sm3_s: Components {
                water: 1e-5,
                ..Components::default()
            },
            withdrawal_sm3_s: Components::default(),
        }],
    }];
    m
}

#[test]
fn aquifer_and_injection_are_counted_once_and_failed_trial_rolls_back() {
    let m = supported();
    let p = &m.schedule[0];
    let mut sim = m.start().unwrap();
    let initial = sim.state().inventory_sm3;
    let s = sim.advance(p).unwrap();
    let a = &s.reservoir.aquifers[0];
    assert!(a.step_influx_sm3 > 0.0 && a.pressure_pa < P0);
    near(a.water_sm3 + a.influx_sm3, 50_000., 1e-9);
    near(s.reservoir.injected_sm3.water, 0.864, 1e-12);
    near(
        s.reservoir.inventory_sm3.water + s.exported_sm3.water,
        initial.water + 0.864,
        1e-8,
    );
    let mut control = sim.clone();
    let mut impossible = p.clone();
    impossible.separator_pressure_pa = m.reservoir.max_pressure_pa;
    assert!(sim.advance(&impossible).is_err());
    assert_eq!(sim.exported_sm3(), s.exported_sm3);
    assert_eq!(
        serde_json::to_value(sim.state()).unwrap(),
        serde_json::to_value(&s.reservoir).unwrap()
    );
    // A valid retry must also have identical BHP guesses and aquifer history.
    assert_eq!(
        serde_json::to_value(sim.advance(p).unwrap()).unwrap(),
        serde_json::to_value(control.advance(p).unwrap()).unwrap()
    );
}

#[test]
fn feedback_changes_drawdown_and_inventory_on_the_same_interval() {
    let m = shared();
    let mut low = m.start().unwrap();
    let mut high = low.clone();
    let a = low.advance(&m.schedule[0]).unwrap();
    let b = high.advance(&m.schedule[1]).unwrap();
    for well in ["P1", "P2"] {
        assert!(b.bhp_pa[well] > a.bhp_pa[well]);
        assert!(b.rates_sm3_s[well].oil < a.rates_sm3_s[well].oil);
    }
    assert!(a.reservoir.inventory_sm3.oil < b.reservoir.inventory_sm3.oil);
    for (x, y) in a.reservoir.tanks.iter().zip(&b.reservoir.tanks) {
        assert!(x.state.pressure_pa < y.state.pressure_pa);
    }
}

#[test]
fn wet_gas_and_solution_gas_follow_their_carrier_to_different_ports() {
    let m = read(include_str!(
        "../bench/production/cases/gas_condensate.json"
    ));
    let report = m.run().unwrap();
    let mut sold = Components::default();
    for s in report.states {
        let ports = &s.gathering.separator;
        assert!(ports.gas_sm3_s.oil > 0. && ports.oil_sm3_s.gas > 0.);
        near(ports.gas_sm3_s.oil, ports.rv * ports.gas_sm3_s.gas, 1e-16);
        near(ports.oil_sm3_s.gas, ports.rs * ports.oil_sm3_s.oil, 1e-14);
        for port in [ports.gas_sm3_s, ports.water_sm3_s, ports.oil_sm3_s] {
            sold = sold + port * s.dt_s;
        }
        for e in (sold - s.reservoir.produced_sm3).values() {
            near(e, 0., 1e-8);
        }
        let initial = report.initial.inventory_sm3;
        for (e, amount) in (sold + s.reservoir.inventory_sm3 - initial)
            .values()
            .into_iter()
            .zip(initial.values())
        {
            near(e / amount, 0., 1e-12);
        }
    }
}

#[test]
fn inconsistent_depth_duplicates_hidden_controls_and_bypass_are_rejected() {
    let mut m = shared();
    m.network.links[0].pipe.rise_m -= 1.;
    assert!(m.validate().unwrap_err().contains("rise"));
    let mut m = shared();
    m.wells[1].tank = m.wells[0].tank.clone();
    assert!(m.validate().is_err());
    let mut m = shared();
    m.reservoir
        .schedule
        .push(serde_json::from_str(r#"{"steps":1,"duration_s":1}"#).unwrap());
    assert!(m.validate().is_err());
    let mut m = supported();
    m.schedule[0].controls[0].withdrawal_sm3_s.oil = 1e-4;
    assert!(m.validate().is_err());
    let mut m = shared();
    m.schedule[0].shut_wells = vec!["P1".into(), "P1".into()];
    assert!(m.validate().is_err());
}

#[test]
fn time_and_space_refinement_have_distinct_orders() {
    // Same three-day boundary condition, refining a single axis at a time.
    fn run(steps: u32, segments: u32) -> (f64, f64) {
        let mut m = shared();
        m.schedule.truncate(1);
        m.schedule[0].steps *= steps;
        for link in &mut m.network.links {
            link.pipe.segments *= segments;
        }
        let report = m.run().unwrap();
        let end = report.states.last().unwrap();
        (end.exported_sm3.oil, end.bhp_pa["P1"])
    }
    let (v, p) = run(1, 1);
    let dv = (run(2, 1).0, run(4, 1).0);
    let dp = (run(1, 2).1, run(1, 4).1);
    near((v - dv.0) / (dv.0 - dv.1), 2., 0.10);
    near((p - dp.0) / (dp.0 - dp.1), 4., 0.05);
}

#[test]
fn reconstructed_completions_honor_drawdown_and_reject_inconsistent_equilibrium() {
    let Case::CompletionRates(mut m) =
        serde_json::from_str(include_str!("../examples/completion_rates.json")).unwrap()
    else {
        panic!()
    };
    let q = m.run().unwrap().rates_sm3_s["P1"];
    assert!(q.values().iter().all(|v| *v > 0.));
    let c = &mut m.completions[0];
    c.bhp_pa = (c.pressure_pa + c.bhp_pa) / 2.;
    let half = m.run().unwrap().rates_sm3_s["P1"];
    for (rate, original) in half.values().into_iter().zip(q.values()) {
        near(rate, original / 2., 1e-14);
    }
    m.completions[0].bhp_pa = 22e6;
    assert_eq!(m.run().unwrap().rates_sm3_s["P1"], Components::default());
    m.completions[0].rs = 0.;
    assert!(m.run().is_err());
}

#[test]
fn finite_static_head_can_support_two_distinct_roots_then_reopen() {
    let mut m = read(include_str!("../bench/production/cases/restart.json"));
    let report = m.run().unwrap();
    let stopped = &report.states[0];
    assert_eq!(stopped.modes["P1"], Mode::Closed);
    near(stopped.bhp_pa["P1"], 14e6 + 800. * 9.80665 * 1524., 1e-4);
    assert_eq!(stopped.exported_sm3, Components::default());
    assert_eq!(report.states[1].modes["P1"], Mode::Flowing);
    assert!(report.states[1].rates_sm3_s["P1"].gas > 0.9);
    // With a flowing seed even the initial high separator pressure admits
    // another solution. A steady calculation cannot infer startup history.
    m.wells[0].initial_bhp_pa = 6e6;
    let flowing = m.start().unwrap().advance(&m.schedule[0]).unwrap();
    assert_eq!(flowing.modes["P1"], Mode::Flowing);
    assert!(flowing.bhp_pa["P1"] < 17e6);
    assert!(flowing.rates_sm3_s["P1"].gas > 0.7);
}

#[test]
fn rounded_gas_water_endpoint_does_not_create_an_oil_phase() {
    use rumbal::{
        multiphase::Fluid,
        production::{Completion, CompletionRates},
    };
    let m = read(include_str!(
        "../bench/production/cases/gas_condensate.json"
    ));
    let r = m.reservoir;
    let a = r.tanks[0].initial;
    let mut model = CompletionRates {
        schema_version: 1,
        fluid: Fluid {
            pvt: r.pvt,
            density_kg_m3: r.density_kg_m3,
            min_pressure_pa: r.min_pressure_pa,
            max_pressure_pa: r.max_pressure_pa,
        },
        relperm: r.relperm,
        completions: vec![Completion {
            id: "P1".into(),
            pressure_pa: a.pressure_pa,
            sw: a.sw,
            sg: 1. - a.sw - 1e-10,
            rs: a.rs,
            rv: a.rv * 0.9, // undersaturated gas
            connection_m3: m.wells[0].connection_m3,
            bhp_pa: 10e6,
        }],
    };
    let q = model.run().unwrap().rates_sm3_s["P1"];
    near(q.oil / q.gas, a.rv * 0.9, 1e-15);
    // A resolved liquid fraction requires saturated gas.
    model.completions[0].sg -= 1e-5;
    assert!(model.run().is_err());
}
