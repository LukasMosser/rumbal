//! Independent heat and momentum solutions and endpoint tests for both slip laws.
use rumbal::{
    multiphase::{Drift, InclinedDrift, MultiphaseLift},
    tank::Components,
    Case,
};
use std::f64::consts::PI;

fn example() -> MultiphaseLift {
    let Case::MultiphaseLift(c) =
        serde_json::from_str(include_str!("../examples/thermal_lift.json")).unwrap()
    else {
        panic!()
    };
    c
}

fn near(actual: f64, expected: f64, atol: f64) {
    assert!((actual - expected).abs() <= atol, "{actual} vs {expected}");
}

#[test]
fn three_phase_cooling_closes_each_component_at_every_station() {
    let c = example();
    let path = c
        .pipe
        .traverse_thermal(
            &c.fluid,
            c.rate_sm3_s,
            c.outlet_pressure_pa,
            c.thermal.unwrap(),
        )
        .unwrap();
    let heat = path.heat_balance.unwrap();
    near(path.mass_rate_kg_s, 3.662, 1e-13);
    near(path.inlet_pressure_pa, 6_163_387.169_363_544, 1e-5);
    near(path.residual_pa, 0.0, 1e-6);
    near(heat.residual_w, 0.0, 1e-8);
    let capacity = 3.662 * 3200.0;
    near(
        heat.wall_heat_loss_w,
        capacity * (345.0 - heat.outlet_temperature_k),
        1e-8,
    );
    for station in &path.profile {
        let t = 285.0 + 60.0 * (-25.0 * PI * 0.1 * station.distance_m / capacity).exp();
        near(station.temperature_k.unwrap(), t, 1e-12);
        let q = station.local_rate_m3_s;
        let rho = station.density_kg_m3;
        near(q.oil * rho.oil, 0.002 * 830.0, 1e-13);
        near(q.water * rho.water, 0.002 * 998.0, 1e-13);
        near(q.gas * rho.gas, 0.005 * 1.2, 1e-13);
        near(rho.oil, 830.0 * (-0.0008 * (t - 300.0)).exp(), 1e-10);
        near(rho.water, 998.0 * (-0.0003 * (t - 300.0)).exp(), 1e-10);
        near(rho.gas, 1.2 * station.pressure_pa / 1e5 * 300.0 / t, 1e-10);
        let area = PI * 0.1_f64.powi(2) / 4.0;
        let rho_l = (830.0 + 998.0) * 0.002 / (q.oil + q.water);
        let rise = 1.53 * (9.80665 * 0.035 * (rho_l - rho.gas) / rho_l.powi(2)).powf(0.25);
        let j = (q.oil + q.water + q.gas) / area;
        near(station.velocity_m_s.gas, 1.2 * j + 0.6 * rise, 1e-12);
        near(
            station.holdup.gas,
            q.gas / area / station.velocity_m_s.gas,
            1e-12,
        );
    }
}

#[test]
fn frictionless_ideal_gas_momentum_conservation_allows_both_heat_directions() {
    let mut c = example();
    c.pipe.rise_m = 0.0;
    c.pipe.darcy_friction_factor = Some(0.0);
    c.rate_sm3_s = Components {
        gas: 0.1,
        ..Components::default()
    };
    let area = PI * 0.1_f64.powi(2) / 4.0;
    // p + M = p + K*T/p is constant, take the larger subcritical root.
    let k = 1.2 * 1e5 / 300.0 * (0.1 / area).powi(2);
    for ambient in [250.0, 375.0] {
        c.thermal.as_mut().unwrap().ambient_temperature_k = ambient;
        let t_out = ambient + (345.0 - ambient) * (-25.0 * PI * 100.0 / (0.12 * 3200.0)).exp();
        let flux = 1e6 + k * t_out / 1e6;
        let p_in = 0.5 * (flux + (flux.powi(2) - 4.0 * k * 345.0).sqrt());
        let path = c.run().unwrap();
        near(path.inlet_pressure_pa, p_in, 1e-6);
        assert_eq!(path.inlet_pressure_pa > 1e6, ambient > 345.0);
        assert_eq!(
            path.heat_balance.unwrap().wall_heat_loss_w > 0.0,
            ambient < 345.0
        );
        for station in &path.profile {
            near(station.pressure_pa + station.momentum_pa, flux, 1e-6);
        }
    }
}

#[test]
fn zero_transfer_at_reference_recovers_isothermal_solution_and_hot_oil_viscosity() {
    let mut c = example();
    c.thermal.as_mut().unwrap().heat_transfer_w_m2_k = 0.0;
    c.thermal.as_mut().unwrap().inlet_temperature_k = 300.0;
    let path = c.run().unwrap();
    let reference = c
        .pipe
        .traverse(&c.fluid, c.rate_sm3_s, c.outlet_pressure_pa)
        .unwrap();
    near(path.inlet_pressure_pa, reference.inlet_pressure_pa, 1e-6);
    assert!(reference.heat_balance.is_none());
    assert_eq!(path.heat_balance.unwrap().wall_heat_loss_w, 0.0);
    c.rate_sm3_s = Components {
        oil: 0.002,
        ..Components::default()
    };
    c.thermal.as_mut().unwrap().inlet_temperature_k = 345.0;
    let hot = c.run().unwrap();
    let mu = 0.003 * (-0.02_f64 * 45.0).exp();
    near(hot.profile[0].reynolds, 4.0 * 1.66 / (PI * 0.1 * mu), 1e-7);
}

#[test]
fn taylor_bubble_horizontal_vertical_and_inclined_intercepts() {
    let mut c = example();
    c.thermal = None;
    c.pipe.inclined_drift = Some(InclinedDrift::TaylorBubble { distribution: 1.2 });
    c.pipe.length_m = 20.0;
    for (sin, cos) in [(0.0, 1.0), (0.6, 0.8), (1.0, 0.0)] {
        c.pipe.rise_m = sin * c.pipe.length_m;
        let path = c.run().unwrap();
        for face in path.profile {
            let q = face.local_rate_m3_s;
            let j = 4.0 * (q.oil + q.water + q.gas) / (PI * 0.1_f64.powi(2));
            near(
                face.velocity_m_s.gas - 1.2 * j,
                (0.542 * cos + 0.345 * sin) * (9.80665_f64 * 0.1).sqrt(),
                1e-12,
            );
        }
    }
}

#[test]
fn reject_nonphysical_input_and_unsupported_regimes() {
    let mut c = example();
    c.rate_sm3_s = Components::default();
    assert!(c.validate().is_err() && c.run().is_err());
    let mut c = example();
    c.pipe.drift = Some(Drift {
        distribution: 1.0,
        velocity_m_s: 0.0,
    });
    assert!(c.validate().is_err());
    let mut c = example();
    c.pipe.rise_m = -1.0;
    assert!(c.run().is_err());
    let mut c = example();
    c.pipe.inclined_drift = Some(InclinedDrift::Bubbly {
        distribution: 1.0,
        surface_tension_n_m: 0.0,
    });
    assert!(c.validate().is_err());
    let mut c = example();
    c.pipe.inclined_drift = Some(InclinedDrift::TaylorBubble { distribution: 1.0 });
    c.rate_sm3_s.water = 0.1;
    assert!(c.run().unwrap_err().contains("Froude"));
    let mut c = example();
    c.fluid.density_kg_m3.gas = 500.0;
    assert!(c.run().unwrap_err().contains("denser"));
    let mut c = example();
    c.thermal.as_mut().unwrap().reference_temperature_k = 0.0;
    assert!(c.validate().is_err());
    let mut c = example();
    c.thermal.as_mut().unwrap().viscosity_slope_k_inv.oil = 1e5;
    assert!(c.run().unwrap_err().contains("thermal"));
}
