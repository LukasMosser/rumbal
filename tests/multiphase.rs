//! Independent momentum, mass, phase partition and spatial convergence tests.
use rumbal::{
    liquid::{Lift, Liquid, Pipe as LiquidPipe},
    multiphase::{Drift, InclinedDrift, MultiphaseLift},
    tank::{
        pvt::{Gas, Oil, Point, Water},
        Components, Phase,
    },
    Case,
};
use std::f64::consts::PI;

fn near(actual: f64, expected: f64, atol: f64) {
    assert!(
        (actual - expected).abs() <= atol,
        "got {actual}, expected {expected} within {atol}"
    );
}

fn live() -> MultiphaseLift {
    let Case::MultiphaseLift(case) =
        serde_json::from_str(include_str!("../examples/multiphase_lift.json")).unwrap()
    else {
        panic!()
    };
    case
}

fn points(b: impl Fn(f64) -> f64, viscosity_pa_s: f64) -> Vec<Point> {
    [1e5, 5e6]
        .map(|pressure_pa| Point {
            pressure_pa,
            b: b(pressure_pa),
            viscosity_pa_s,
        })
        .to_vec()
}

fn uniform() -> MultiphaseLift {
    let mut c = live();
    c.fluid.min_pressure_pa = 1e5;
    c.fluid.max_pressure_pa = 5e6;
    c.fluid.density_kg_m3 = Components {
        oil: 850.0,
        water: 1000.0,
        gas: 30.0,
    };
    c.fluid.pvt.oil = Oil::Dead {
        points: points(|_| 1.0, 0.002),
    };
    c.fluid.pvt.gas = Gas::Dry {
        points: points(|_| 1.0, 1e-5),
    };
    c.fluid.pvt.water = Water {
        reference_pressure_pa: 1e5,
        b: 1.0,
        viscosity_pa_s: 0.001,
        compressibility_pa_inv: 0.0,
        viscosibility_pa_inv: 0.0,
    };
    c.pipe.length_m = 400.0;
    c.pipe.rise_m = 100.0;
    c.pipe.diameter_m = 0.1;
    c.pipe.segments = 8;
    c.pipe.static_density_kg_m3 = 1000.0;
    c.outlet_pressure_pa = 2e6;
    c.rate_sm3_s = Components::default();
    c
}

#[test]
fn prescribed_static_column_has_no_arbitrary_composition() {
    let mut c = uniform();
    let path = c.run().unwrap();
    assert!(path.profile.is_empty());
    assert_eq!(path.mass_rate_kg_s, 0.0);
    assert_eq!(path.friction_pa, 0.0);
    near(path.inlet_pressure_pa, 2_980_665.0, 1e-9);
    c.pipe.rise_m = -100.0;
    near(c.run().unwrap().inlet_pressure_pa, 1_019_335.0, 1e-9);
}

#[test]
fn liquid_limit_and_pressure_recovery_downhill() {
    let mut c = uniform();
    for rise in [100.0, -100.0] {
        c.pipe.rise_m = rise;
        for re in [1000.0, 3000.0, 1e5] {
            let q = PI * c.pipe.diameter_m * re * 0.001 / (4.0 * 1000.0);
            c.rate_sm3_s.water = q;
            let path = c.run().unwrap();
            let reference = Lift {
                schema_version: 1,
                liquid: Liquid {
                    density_kg_m3: 1000.0,
                    viscosity_pa_s: 0.001,
                },
                pipe: LiquidPipe {
                    length_m: c.pipe.length_m,
                    rise_m: rise,
                    diameter_m: c.pipe.diameter_m,
                    roughness_m: c.pipe.roughness_m,
                },
                outlet_pressure_pa: c.outlet_pressure_pa,
                rate_m3_s: q,
            }
            .run()
            .unwrap();
            near(path.inlet_pressure_pa, reference.inlet_pressure_pa, 1e-7);
            near(path.friction_pa, reference.friction_pa, 1e-8);
            near(path.gravity_pa, 1000.0 * 9.80665 * rise, 1e-8);
            near(path.acceleration_pa, 0.0, 1e-12);
            near(path.profile[0].reynolds, re, 1e-8);
            if re == 1000.0 {
                near(path.friction_pa, 12.8, 1e-10);
                near(path.profile[0].friction_gradient_pa_m, 0.032, 1e-12);
            }
        }
    }
}

#[test]
fn drift_holdup_sets_gravity_and_momentum() {
    let mut c = uniform();
    let area = PI * c.pipe.diameter_m.powi(2) / 4.0;
    c.rate_sm3_s = Components {
        oil: 0.6 * area,
        water: 0.0,
        gas: 0.4 * area,
    };
    c.pipe.darcy_friction_factor = Some(0.02);
    let homogeneous = c.run().unwrap();
    c.pipe.drift = Some(Drift {
        distribution: 1.0,
        velocity_m_s: 0.0,
    });
    near(
        c.run().unwrap().inlet_pressure_pa,
        homogeneous.inlet_pressure_pa,
        1e-8,
    );
    c.pipe.drift = Some(Drift {
        distribution: 1.1,
        velocity_m_s: 0.15,
    });
    let slipped = c.run().unwrap();
    near(slipped.gravity_pa, 587.6 * 9.80665 * 100.0, 1e-8);
    near(
        slipped.friction_pa,
        0.02 * 400.0 / (2.0 * 0.1) * 522.0,
        1e-9,
    );
    for point in slipped.profile {
        near(point.holdup.gas, 0.32, 1e-14);
        near(point.velocity_m_s.gas, 1.25, 1e-14);
        near(point.velocity_m_s.oil, 0.6 / 0.68, 1e-14);
        near(point.mixture_density_kg_m3, 587.6, 1e-10);
        near(point.momentum_pa, 465.0, 1e-10);
    }
    c.rate_sm3_s.oil = 0.0;
    let gas = c.run().unwrap();
    near(gas.profile[0].holdup.gas, 1.0, 1e-14);
    near(gas.gravity_pa, 30.0 * 9.80665 * 100.0, 1e-8);
}

#[test]
fn oil_water_and_gas_share_area_without_losing_components() {
    let mut c = uniform();
    let area = PI * c.pipe.diameter_m.powi(2) / 4.0;
    c.rate_sm3_s = Components {
        oil: 0.4 * area,
        water: 0.2 * area,
        gas: 0.4 * area,
    };
    c.pipe.drift = Some(Drift {
        distribution: 1.1,
        velocity_m_s: 0.15,
    });
    for point in c.run().unwrap().profile {
        let h = point.holdup;
        near(h.gas, 0.32, 1e-14);
        near(h.oil + h.water + h.gas, 1.0, 1e-14);
        near(h.oil / h.water, 2.0, 1e-14);
        near(
            point.mixture_density_kg_m3,
            0.68 * 900.0 + 0.32 * 30.0,
            1e-10,
        );
        let v = point.velocity_m_s;
        near(h.oil * v.oil, 0.4, 1e-14);
        near(h.water * v.water, 0.2, 1e-14);
        near(h.gas * v.gas, 0.4, 1e-14);
    }
}

#[test]
fn live_oil_liberates_gas_and_preserves_mass() {
    let c = live();
    let path = c.run().unwrap();
    near(path.mass_rate_kg_s, 3.664, 1e-12);
    assert!(path.acceleration_pa > 0.0);
    near(path.residual_pa, 0.0, 1e-6);
    assert!(path.max_segment_residual_pa < 1e-6);
    assert_eq!(path.profile.len(), 33);
    assert_eq!(path.profile[0].phase, Phase::Oil);
    let outlet = path.profile.last().unwrap();
    assert_eq!(outlet.phase, Phase::Both);
    near(outlet.rs, 80.0 * 4.0 / 14.0, 1e-12);
    near(outlet.local_rate_m3_s.gas, 0.006, 1e-13);
    near(
        path.acceleration_pa,
        outlet.momentum_pa - path.profile[0].momentum_pa,
        1e-8,
    );
    for pair in path.profile.windows(2) {
        assert!(pair[1].distance_m > pair[0].distance_m);
        assert!(pair[1].pressure_pa < pair[0].pressure_pa);
    }
    for point in path.profile {
        assert_eq!(point.holdup.gas > 0.0, point.pressure_pa < 15e6);
        let q = point.local_rate_m3_s;
        let rho = point.density_kg_m3;
        near(
            q.oil * rho.oil + q.water * rho.water + q.gas * rho.gas,
            3.664,
            1e-12,
        );
        assert!(point.subcritical_margin > 0.0);
    }
}

fn wet() -> MultiphaseLift {
    let mut c = live();
    let Case::ConnectedBlackOil(m) =
        serde_json::from_str(include_str!("../bench/connected/cases/wet_gas.json")).unwrap()
    else {
        panic!()
    };
    c.fluid.pvt = m.pvt;
    c.fluid.density_kg_m3 = m.density_kg_m3;
    c.fluid.min_pressure_pa = m.min_pressure_pa;
    c.fluid.max_pressure_pa = m.max_pressure_pa;
    c.outlet_pressure_pa = 15e6;
    c
}

#[test]
fn wet_gas_equilibrium_transports_vaporized_oil() {
    let mut c = wet();
    let standard = c.fluid.density_kg_m3;
    c.rate_sm3_s = Components {
        oil: 0.00020,
        water: 0.00002,
        gas: 1.0,
    };
    let path = c.run().unwrap();
    for point in path.profile {
        let rho = point.density_kg_m3;
        let q = point.local_rate_m3_s;
        assert!(point.rv > 0.0);
        near(
            rho.oil * q.oil + rho.water * q.water + rho.gas * q.gas,
            path.mass_rate_kg_s,
            1e-11,
        );
        let x = rho.oil * q.oil / (standard.oil + point.rs * standard.gas);
        let y = rho.gas * q.gas / (standard.gas + point.rv * standard.oil);
        near(x + point.rv * y, 0.00020, 1e-15);
        near(y + point.rs * x, 1.0, 1e-12);
    }
}

#[test]
fn wet_gas_drops_liquid_at_the_dew_point() {
    let mut c = wet();
    c.rate_sm3_s = Components {
        oil: 0.000011,
        water: 0.0,
        gas: 0.1,
    };
    let path = c.run().unwrap();
    assert_eq!(path.profile[0].phase, Phase::Gas);
    assert_eq!(path.profile.last().unwrap().phase, Phase::Both);
    near(path.profile[0].rv, 0.00011, 1e-16);
    assert!(path.profile.last().unwrap().holdup.oil > 0.0);
    c.pipe.drift = Some(Drift {
        distribution: 1.1,
        velocity_m_s: 0.15,
    });
    assert!(c.run().unwrap_err().contains("liquid disappearance"));
    c.pipe.drift = None;
    near(
        c.run().unwrap().inlet_pressure_pa,
        path.inlet_pressure_pa,
        0.0,
    );
}

#[test]
fn horizontal_bubbly_no_slip_crosses_the_dew_point() {
    let mut c = wet();
    c.rate_sm3_s = Components {
        oil: 0.000011,
        water: 0.0,
        gas: 0.1,
    };
    c.pipe.rise_m = 0.0;
    c.pipe.diameter_m = 0.02;
    c.pipe.darcy_friction_factor = Some(0.02);
    let reference = c.run().unwrap();
    assert_eq!(reference.profile[0].phase, Phase::Gas);
    assert_eq!(reference.profile.last().unwrap().phase, Phase::Both);
    c.pipe.inclined_drift = Some(InclinedDrift::Bubbly {
        distribution: 1.0,
        surface_tension_n_m: 0.035,
    });
    let path = c.run().unwrap();
    near(path.inlet_pressure_pa, 15_840_285.570_82, 1e-5);
    for (actual, expected) in path.profile.iter().zip(reference.profile) {
        assert_eq!(actual.phase, expected.phase);
        near(actual.pressure_pa, expected.pressure_pa, 1e-8);
        near(actual.holdup.oil, expected.holdup.oil, 1e-14);
    }
    // Non-unit distribution or an axial rise term still leaves a holdup jump.
    c.pipe.inclined_drift = Some(InclinedDrift::Bubbly {
        distribution: 1.1,
        surface_tension_n_m: 0.035,
    });
    assert!(c.run().unwrap_err().contains("liquid disappearance"));
    c.pipe.inclined_drift = Some(InclinedDrift::Bubbly {
        distribution: 1.0,
        surface_tension_n_m: 0.035,
    });
    c.pipe.rise_m = 1.0;
    assert!(c.run().unwrap_err().contains("liquid disappearance"));
}

fn ideal_gas() -> MultiphaseLift {
    let mut c = uniform();
    // b_g=p/1e5, rho*=1. j*=sqrt(1e5) m/s gives momentum M=1e10/p.
    c.fluid.pvt.gas = Gas::Dry {
        points: points(|p| 1e5 / p, 1e-5),
    };
    c.fluid.density_kg_m3.gas = 1.0;
    c.rate_sm3_s.gas = 0.25 * PI * c.pipe.diameter_m.powi(2) * 1e5f64.sqrt();
    c.pipe.darcy_friction_factor = Some(0.02);
    c.pipe.length_m = 5.0 * (12.0 - 2.0 * 2f64.ln());
    c.pipe.rise_m = 0.0;
    c.outlet_pressure_pa = 2e5;
    c
}

#[test]
fn ideal_gas_pipe_converges_at_second_order_with_acceleration() {
    // p_i²-p_o²-2K ln(p_i/p_o)=f L K/D gives p_i=400000 Pa exactly.
    let mut c = ideal_gas();
    let mut previous = None;
    for segments in [10, 20, 40, 80] {
        c.pipe.segments = segments;
        let path = c.run().unwrap();
        let err = path.inlet_pressure_pa - 4e5;
        assert!(err > 0.0);
        if let Some(old) = previous {
            near(old / err, 4.0, 0.07);
        }
        previous = Some(err);
        near(path.profile.last().unwrap().momentum_pa, 50000.0, 1e-8);
        near(
            path.acceleration_pa,
            50000.0 - 1e10 / path.inlet_pressure_pa,
            1e-8,
        );
        near(path.residual_pa, 0.0, 1e-6);
        near(path.profile.last().unwrap().subcritical_margin, 0.75, 1e-6);
    }
    assert!(previous.unwrap() < 0.43);
}

#[test]
fn two_phase_column_matches_integrated_weight_and_acceleration_both_ways() {
    let mut c = ideal_gas();
    let area = 0.25 * PI * c.pipe.diameter_m.powi(2);
    // j(p) = A + B/p, F = mass flux. Integrate j(1 - FB/p²) dp.
    let (a, b) = (0.5, 3e6);
    let f = 850.0 * a + b / 1e5;
    let k = f * b;
    c.rate_sm3_s.oil = a * area;
    c.rate_sm3_s.gas = b / 1e5 * area;
    c.pipe.darcy_friction_factor = Some(0.0);
    for (pi, po) in [(4e5_f64, 2e5_f64), (2e5, 4e5)] {
        let height = (a * (pi - po)
            + b * (pi / po).ln()
            + a * k * (1.0 / pi - 1.0 / po)
            + 0.5 * b * k * (1.0 / pi.powi(2) - 1.0 / po.powi(2)))
            / (9.80665 * f);
        c.pipe.rise_m = height;
        c.pipe.length_m = height.abs();
        c.outlet_pressure_pa = po;
        c.pipe.segments = 160;
        let path = c.run().unwrap();
        let momentum_change = k * (1.0 / po - 1.0 / pi);
        near(path.inlet_pressure_pa, pi, 0.4);
        near(path.acceleration_pa, momentum_change, 0.01);
        near(path.gravity_pa, pi - po - momentum_change, 0.4);
        near(path.friction_pa, 0.0, 0.0);
        near(path.residual_pa, 0.0, 1e-6);
        c.pipe.segments /= 2;
        let coarse_error = c.run().unwrap().inlet_pressure_pa - pi;
        near(coarse_error / (path.inlet_pressure_pa - pi), 4.0, 0.01);
    }
}

#[test]
fn critical_and_out_of_domain_traverses_fail() {
    let mut c = ideal_gas();
    c.outlet_pressure_pa = 1e5;
    assert!(c.run().unwrap_err().contains("subcritical"));
    c.rate_sm3_s.gas *= 2.0;
    assert!(c.run().unwrap_err().contains("subcritical"));
    let mut c = live();
    c.fluid.max_pressure_pa = 12e6;
    assert!(c.run().unwrap_err().contains("pressure interval"));
    c.outlet_pressure_pa = 4.5e6;
    assert!(c.validate().is_err());
    let mut c = uniform();
    c.pipe.rise_m = -250.0;
    assert!(c.run().is_err());
}

#[test]
fn bad_rates_geometry_and_closures_are_rejected() {
    let mut c = live();
    c.rate_sm3_s.oil = -1e-10;
    assert!(c.validate().is_err());
    let mut c = live();
    c.pipe.drift = Some(Drift {
        distribution: 0.95,
        velocity_m_s: 0.1,
    });
    assert!(c.run().is_err());
    let mut c = live();
    c.pipe.darcy_friction_factor = Some(-1e-5);
    assert!(c.validate().is_err());
    let mut c = live();
    c.pipe.segments = 0;
    assert!(c.run().is_err());
    let mut c = live();
    c.pipe.static_density_kg_m3 = f64::NAN;
    assert!(c.run().is_err());
}
