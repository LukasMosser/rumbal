//! Checks in physical units or against an independently fixed dimensionless value.
use rumbal::liquid::{Lift, Liquid, Pipe, Well, GRAVITY};
use std::f64::consts::PI;

fn lift(re: f64) -> Lift {
    let diameter_m = 0.1;
    let liquid = Liquid {
        density_kg_m3: 1000.0,
        viscosity_pa_s: 0.001,
    };
    Lift {
        schema_version: 1,
        liquid,
        pipe: Pipe {
            length_m: 400.0,
            diameter_m,
            roughness_m: 0.0001,
            rise_m: 100.0,
        },
        outlet_pressure_pa: 2e6,
        rate_m3_s: re * PI * diameter_m * liquid.viscosity_pa_s / (4.0 * liquid.density_kg_m3),
    }
}

fn near(actual: f64, expected: f64, absolute: f64) {
    assert!(
        (actual - expected).abs() <= absolute,
        "{actual} vs {expected}, atol={absolute}"
    );
}

#[test]
fn static_column_has_no_friction_or_singular_slope() {
    let r = lift(0.0).run().unwrap();
    near(r.inlet_pressure_pa, 2_980_665.0, 1e-9);
    assert_eq!(r.darcy_friction_factor, None);
    assert_eq!(r.friction_pa, 0.0);
    assert!(r.slope_pa_s_m3.is_finite() && r.slope_pa_s_m3 > 0.0);
}

#[test]
fn poiseuille_and_signed_reversal() {
    // At Re=1000, u=0.01 m/s and 32 mu L u / D² = 12.8 Pa.
    let a = lift(1000.0).run().unwrap();
    let b = lift(-1000.0).run().unwrap();
    near(a.friction_pa, 12.8, 1e-13);
    near(a.darcy_friction_factor.unwrap(), 0.064, 1e-15);
    assert_eq!(a.friction_pa, -b.friction_pa);
    assert_eq!(a.static_head_pa, b.static_head_pa);
    assert_eq!(a.slope_pa_s_m3, b.slope_pa_s_m3);
}

#[test]
fn colebrook_benchmark_and_smooth_limit() {
    // Independent fixed-point roots of Colebrook at Re=1e5.
    let mut case = lift(1e5);
    near(
        case.run().unwrap().darcy_friction_factor.unwrap(),
        0.022174535944515,
        1e-14,
    );
    case.pipe.roughness_m = 0.0;
    near(
        case.run().unwrap().darcy_friction_factor.unwrap(),
        0.017989773084274,
        1e-14,
    );
}

#[test]
fn analytical_slope_matches_finite_differences() {
    for re in [
        0.0, 500.0, 1999.0, 2150.0, 3000.0, 3860.0, 4100.0, 1e5, -1e5, 1e7,
    ] {
        let mut c = lift(re);
        let r = c.run().unwrap();
        let h = c.rate_m3_s.abs().max(1e-5) * 1e-5;
        c.rate_m3_s += h;
        let hi = c.run().unwrap().friction_pa;
        c.rate_m3_s -= 2.0 * h;
        let lo = c.run().unwrap().friction_pa;
        near((hi - lo) / (2.0 * h) / r.slope_pa_s_m3, 1.0, 1e-8);
    }
}

#[test]
fn monotone_loss_over_both_transition_knots() {
    let mut last = 0.0;
    for re in (1..=5000).step_by(3) {
        let r = lift(f64::from(re)).run().unwrap();
        assert!(r.friction_pa > last && r.slope_pa_s_m3 > 0.0);
        last = r.friction_pa;
    }
}

#[test]
fn linear_inflow_intersects_laminar_lift_and_shuts_in() {
    // Choose viscosity high enough to stay laminar, and L for resistance 5e7.
    let mut c = Well {
        schema_version: 1,
        liquid: Liquid {
            density_kg_m3: 1000.0,
            viscosity_pa_s: 1.0,
        },
        pipe: Pipe {
            length_m: 5e7 * PI * 1e-4 / 128.0,
            diameter_m: 0.1,
            roughness_m: 0.0,
            rise_m: 0.0,
        },
        reservoir_pressure_pa: 2.5e6,
        outlet_pressure_pa: 1e6,
        productivity_m3_s_pa: 1e-8,
    };
    let r = c.run().unwrap();
    assert!(r.flowing);
    near(r.rate_m3_s, 0.01, 1e-16);
    near(r.bottomhole_pressure_pa, 1.5e6, 1e-8);
    near(r.required_lift_pressure_pa, 1.5e6, 1e-8);
    c.pipe.rise_m = 100.0;
    for excess in [0.0, 1e5] {
        c.outlet_pressure_pa = 2.5e6 - GRAVITY * 100000.0 + excess;
        let r = c.run().unwrap();
        assert!(!r.flowing);
        assert_eq!(r.rate_m3_s, 0.0);
        near(r.bottomhole_pressure_pa, 2.5e6, 1e-8);
        near(
            r.required_lift_pressure_pa - r.bottomhole_pressure_pa,
            excess,
            1e-8,
        );
    }
}

#[test]
fn reconstruct_operating_rates_through_all_flow_regimes() {
    for re in [1.0, 2000.0, 2700.0, 4000.0, 60000.0, 1e6] {
        let c = lift(re);
        let pressure = c.run().unwrap().inlet_pressure_pa;
        let j = 2e-9;
        let well = Well {
            schema_version: 1,
            liquid: c.liquid,
            pipe: c.pipe,
            outlet_pressure_pa: c.outlet_pressure_pa,
            reservoir_pressure_pa: pressure + c.rate_m3_s / j,
            productivity_m3_s_pa: j,
        };
        let r = well.run().unwrap();
        near(r.required_lift_pressure_pa, pressure, 1e-5);
        near(r.rate_m3_s, c.rate_m3_s, 1e-14);
    }
}

#[test]
fn reject_unphysical_geometry_properties_and_pressure() {
    let mut c = lift(1000.0);
    c.pipe.rise_m = 401.0;
    assert!(c.run().is_err());
    c.pipe.rise_m = -400.0;
    assert!(c.run().is_err()); // negative absolute inlet
    c.pipe.rise_m = 0.0;
    c.pipe.roughness_m = 0.07;
    assert!(c.validate().is_err());
    c.pipe.roughness_m = 0.0;
    c.liquid.density_kg_m3 = f64::NAN;
    assert!(c.run().is_err());
}
