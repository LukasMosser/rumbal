use rumbal::liquid::{Liquid, Pipe, WaterPump, GRAVITY};
fn pump() -> WaterPump {
    WaterPump {
        shutoff_head_m: 600.,
        runout_m3_s: 0.001,
        efficiency: 0.8,
        max_discharge_pa: 8e6,
        max_bhp_pa: 15e6,
    }
}
const WATER: Liquid = Liquid {
    density_kg_m3: 1000.,
    viscosity_pa_s: 0.001,
};
const LINE: Pipe = Pipe {
    length_m: 800.,
    rise_m: -700.,
    diameter_m: 0.1,
    roughness_m: 0.00004,
};
#[test]
fn laminar_curve_and_power() {
    let q = 0.0001;
    let v = pump().duty(WATER, LINE, q, 1e6, 11e6).unwrap();
    let friction = 128. * 0.001 * 800. * q / (std::f64::consts::PI * 0.1_f64.powi(4));
    let discharge = 11e6 - 700. * 1000. * GRAVITY + friction;
    let head = 600. * (v.speed_ratio.powi(2) - 0.01);
    assert!((v.discharge_pa - discharge).abs() < 1e-8);
    assert!((head * 1000. * GRAVITY + 1e6 - discharge).abs() < 1e-8);
    assert!((v.shaft_power_w - (discharge - 1e6) * q / 0.8).abs() < 1e-9);
    assert_eq!(v.regulator_drop_pa, 0.);
}
#[test]
fn bypass_and_operating_limits() {
    let run = |p: WaterPump, q, bhp| p.duty(WATER, LINE, q, 1e6, bhp);
    let bypass = run(pump(), 0.0001, 7.5e6).unwrap();
    assert_eq!(bypass.shaft_power_w, 0.);
    assert!(bypass.regulator_drop_pa > 0.);
    assert_eq!(run(pump(), 0., 11e6).unwrap().speed_ratio, 0.);
    assert!(run(pump(), 0.001, 11e6).is_err());
    assert!(run(pump(), 0.0001, 16e6).is_err());
    assert!(run(pump(), -0.0001, 11e6).is_err());
    assert!(run(
        WaterPump {
            max_discharge_pa: 3e6,
            ..pump()
        },
        0.0001,
        11e6
    )
    .is_err());
}
