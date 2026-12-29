use rumbal::liquid::GRAVITY;
use rumbal::multiphase::{InclinedDrift, MultiphaseLift, Pattern};
fn case() -> MultiphaseLift {
    let mut c: MultiphaseLift =
        match serde_json::from_str(include_str!("../examples/thermal_lift.json")).unwrap() {
            rumbal::Case::MultiphaseLift(l) => l,
            _ => unreachable!(),
        };
    c.thermal = None;
    c.pipe.inclined_drift = Some(InclinedDrift::BeggsBrill {
        surface_tension_n_m: 0.035,
    });
    c.pipe.rise_m = 0.;
    c.pipe.length_m = 1.;
    c.pipe.segments = 2;
    c
}
#[test]
fn horizontal_map_and_holdup() {
    // x = 0.2 and outlet Bg = 0.1. L2 ≈ 0.049, L3 ≈ 1.03, L1 ≈ 194.
    let mut c = case();
    for (fr, pattern) in [
        (0.02, Pattern::Segregated),
        (0.2, Pattern::Transition),
        (2., Pattern::Intermittent),
        (230., Pattern::Distributed),
    ] {
        let q = (fr * GRAVITY * 0.1).sqrt() * std::f64::consts::PI * 0.0025;
        c.rate_sm3_s.oil = 0.1 * q;
        c.rate_sm3_s.water = 0.1 * q;
        c.rate_sm3_s.gas = 8. * q;
        let t = c.run().unwrap();
        let s = t.profile.last().unwrap();
        assert_eq!(s.pattern, Some(pattern));
        assert!((s.holdup.oil + s.holdup.water + s.holdup.gas - 1.).abs() < 1e-12);
        if pattern == Pattern::Intermittent {
            let expected = 0.845 * 0.2_f64.powf(0.5351) / 2_f64.powf(0.0173);
            assert!((s.holdup.gas - 1. + expected).abs() < 1e-12);
        }
    }
}
#[test]
fn limits_and_inclination() {
    let mut c = case();
    c.rate_sm3_s.gas = 0.;
    let pressure = c.run().unwrap().inlet_pressure_pa;
    let model = c.pipe.inclined_drift.take();
    assert_eq!(c.run().unwrap().inlet_pressure_pa, pressure);
    c.pipe.inclined_drift = model;
    c.rate_sm3_s.gas = 0.05;
    c.pipe.rise_m = 0.2;
    let up = c.run().unwrap();
    c.pipe.rise_m = -0.2;
    let down = c.run().unwrap();
    assert!(up.profile[2].holdup.gas < down.profile[2].holdup.gas);
    c.pipe.darcy_friction_factor = Some(0.01);
    assert!(c.validate().is_err());
}
