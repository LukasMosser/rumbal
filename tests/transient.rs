use rumbal::{multiphase::MultiphaseLift, tank::Components, transient::Line, Case};
fn case() -> MultiphaseLift {
    let Case::MultiphaseLift(mut m) =
        serde_json::from_str(include_str!("../examples/multiphase_lift.json")).unwrap()
    else {
        panic!()
    };
    m.pipe.rise_m = 0.;
    m.pipe.length_m = 300.;
    m.pipe.segments = 6;
    m.pipe.drift = None;
    m
}
#[test]
fn fill_drain_conservation_and_steady_limit() {
    let m = case();
    let p = 6e6;
    let q = m.rate_sm3_s;
    let mut line = Line::filled(m.pipe, &m.fluid, p, q).unwrap();
    let initial = line.total_sm3();
    let mut produced = Components::default();
    let mut inlet = 0.;
    for i in 0..35 {
        let report = line.step(&m.fluid, 120., q, p).unwrap();
        if i == 0 {
            assert!(report.discharge_sm3_s.gas < q.gas)
        }
        assert!(report.pressure_residual_pa < 1e-4);
        assert!(report
            .balance_error_sm3
            .values()
            .iter()
            .all(|x| x.abs() < 1e-10));
        inlet = report.inlet_pressure_pa;
        produced = produced + report.discharge_sm3_s * 120.;
        line = report.next;
    }
    let expected = m.pipe.traverse(&m.fluid, q, p).unwrap().inlet_pressure_pa;
    assert!((expected - inlet).abs() < 0.01, "{inlet} {expected}");
    let bleed = line
        .step(&m.fluid, 120., Components::default(), 5e6)
        .unwrap();
    assert!(bleed.discharge_sm3_s.gas > 0.);
    produced = produced + bleed.discharge_sm3_s * 120.;
    let residual = bleed.next.total_sm3() + produced - initial - q * (120. * 35.);
    assert!(residual.values().iter().all(|x| x.abs() < 1e-9));
    assert!(line
        .step(&m.fluid, 120., Components::default(), 8e6)
        .is_err());
    assert_eq!(line.pressures_pa().len(), 6);
}
#[test]
fn composition_front_and_rollback() {
    let mut m = case();
    m.pipe.darcy_friction_factor = Some(0.);
    let water = Components {
        water: 1.,
        ..Default::default()
    };
    let line = Line::filled(m.pipe, &m.fluid, 6e6, water).unwrap();
    let old = line.total_sm3();
    let a = line.step(&m.fluid, 10., m.rate_sm3_s, 6e6).unwrap();
    assert!(a.discharge_sm3_s.oil < m.rate_sm3_s.oil * 0.1);
    assert!(a.next.cells_sm3()[0].oil > a.next.cells_sm3()[5].oil);
    assert_eq!(line.total_sm3(), old);
    assert!(line.step(&m.fluid, -1., water, 6e6).is_err());
    assert!(Line::filled(m.pipe, &m.fluid, 6e6, Components::default()).is_err());
}

#[test]
fn constant_pressure_mixed_cell_solution() {
    let mut m = case();
    m.pipe.segments = 1;
    m.pipe.darcy_friction_factor = Some(0.);
    let water = Components {
        water: 1.,
        ..Default::default()
    };
    let gas = Components {
        gas: 1.,
        ..Default::default()
    };
    let p = 6e6;
    let line = Line::filled(m.pipe, &m.fluid, p, water).unwrap();
    let v = m.pipe.length_m * std::f64::consts::PI * m.pipe.diameter_m.powi(2) / 4.;
    let gas_fill = gas * (v * m.fluid.pvt.partition(p, gas).unwrap().props.inv_b[2]);
    let result = line.step(&m.fluid, 100., gas_fill * 0.01, p).unwrap();
    let u = result.next.total_sm3();
    assert!((u.gas / gas_fill.gas - 0.5).abs() < 1e-8);
    assert!((u.water / line.total_sm3().water - 0.5).abs() < 1e-8);
}
