use rumbal::{
    surface::{Choke, Surface},
    tank::Components,
    Case,
};
fn case() -> Surface {
    match serde_json::from_str(include_str!("../examples/surface.json")).unwrap() {
        Case::Surface(c) => c,
        _ => unreachable!(),
    }
}
fn valve() -> Choke {
    Choke {
        area_m2: 0.0001,
        opening_fraction: 0.5,
        discharge_coefficient: 0.8,
        heat_capacity_ratio: None,
    }
}
#[test]
fn pressure_limits() {
    let f = case().fluid;
    let c = valve();
    let water = Components {
        water: 0.001,
        ..Components::default()
    };
    let (p, critical) = c.mixture_upstream(&f, water, 2e6, 1.3).unwrap();
    assert!(!critical);
    let dp = 0.5 * 1000. * (0.001_f64 / 0.00004).powi(2);
    assert!((p - 2e6 - dp).abs() < 0.001);
    assert!(c.mixture_upstream(&f, water, 2e6, 1.).is_err());
    assert!(c.mixture_upstream(&f, water, 20e6, 1.3).is_err());
    assert_eq!(
        c.mixture_upstream(&f, Components::default(), 2e6, 1.3)
            .unwrap(),
        (2e6, false)
    );
}
#[test]
fn dry_gas_and_mixture_critical_flux() {
    let f = match serde_json::from_str(include_str!("../examples/thermal_lift.json")).unwrap() {
        Case::MultiphaseLift(c) => c.fluid,
        _ => unreachable!(),
    };
    let c = valve();
    let k = 1.3_f64;
    let p = 4e6;
    let rho = 1.2 * p / 1e5;
    let critical = (2. / (k + 1.)).powf((k + 1.) / (k - 1.));
    let q = Components {
        gas: 0.00004 * (k * rho * p * critical).sqrt() / 1.2,
        ..Components::default()
    };
    let (actual, choked) = c.mixture_upstream(&f, q, 1e6, k).unwrap();
    assert!(choked);
    assert!((actual - p).abs() < 0.01);
    let mixed = Components {
        gas: 0.12,
        water: 0.001,
        oil: 0.0007,
    };
    let (p, choked) = c.mixture_upstream(&f, mixed, 1e5, k).unwrap();
    assert!(choked);
    let (p2, _) = c.mixture_upstream(&f, mixed, 2e5, k).unwrap();
    assert!((p - p2).abs() < 0.02);
    // Directly scan throat pressures and compare the best achievable flux.
    let m = 0.12 * 1.2 + 0.001 * 998. + 0.0007 * 830.;
    let peak = (1..=100000)
        .map(|i| {
            let r = i as f64 / 1e5;
            let vg = 0.12 * 1e5 / p;
            let work = p * (0.0017 * (1. - r) + vg * k / (k - 1.) * (1. - r.powf((k - 1.) / k)));
            0.00004 * (2. * m * work).sqrt() / (0.0017 + vg * r.powf(-1. / k))
        })
        .fold(0., f64::max);
    assert!((peak - m).abs() < 1e-7);
}
#[test]
fn opt_in_network_and_legacy_rejection() {
    let mut c = case();
    let line = c
        .network
        .links
        .iter_mut()
        .find(|e| e.id == "tubing")
        .unwrap();
    line.choke = Some(Choke {
        area_m2: 0.0006,
        ..valve()
    });
    assert!(c.run().is_err());
    let mut json = serde_json::to_value(Case::Surface(c)).unwrap();
    json["kind"] = "multiphase_surface".into();
    json["gas_exponent"] = 1.26.into();
    let Case::MultiphaseSurface(m) = serde_json::from_value(json).unwrap() else {
        unreachable!()
    };
    let r = m.run().unwrap();
    assert!(r.links["tubing"].choke_drop_pa > 0.);
    assert!(!r.links["tubing"].sonic);
    assert!(r.mass_error_kg_s.abs() < 1e-10);
    assert!(r.max_abs_pressure_error_pa < 1e-6);
}
