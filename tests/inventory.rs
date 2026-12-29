use rumbal::{
    inventory::{SeparatorStorage, WellStorage},
    tank::Components,
    Case,
};
fn near(a: Components, b: Components) {
    for (x, y) in a.values().into_iter().zip(b.values()) {
        assert!((x - y).abs() < 1e-12)
    }
}
#[test]
fn well_afterflow_and_rollback() {
    let well = WellStorage {
        capacity_m3_pa: 1e-6,
        pressure_pa: 10e6,
        volume_m3: 12.,
        inventory_sm3: Components {
            oil: 9.,
            water: 3.,
            gas: 270.,
        },
    };
    let q = Components {
        oil: 0.01,
        water: 0.,
        gas: 0.3,
    };
    let (full, out) = well.step(100., 0.01, q, 0.).unwrap();
    assert_eq!(out, Components::default());
    assert_eq!(full.pressure_pa, 11e6);
    near(full.inventory_sm3, well.inventory_sm3 + q * 100.);
    let (next, out) = full.step(100., 0., Components::default(), 0.01).unwrap();
    assert_eq!(next.pressure_pa, well.pressure_pa);
    near(out, full.inventory_sm3 * (0.01 / 13.));
    near(next.inventory_sm3 + out * 100., full.inventory_sm3);
    assert!(well.step(100., 0., Components::default(), 1.).is_err());
    assert!(well.step(100., 0., q, 0.).is_err());
    assert_eq!(well.volume_m3, 12.);
}
#[test]
fn vessel_fill_flash_and_drain() {
    let Case::MultiphaseLift(lift) =
        serde_json::from_str(include_str!("../examples/multiphase_lift.json")).unwrap()
    else {
        panic!()
    };
    let initial = SeparatorStorage {
        pressure_pa: 5e6,
        residence_s: 300.,
        inventory_sm3: Components::default(),
    };
    let q = lift.rate_sm3_s;
    let (full, report) = initial.step(&lift.fluid, 300., q).unwrap();
    near(full.inventory_sm3, q * 150.);
    near(report.feed_sm3_s, q * 0.5);
    assert!(report.gas_sm3_s.gas > 0.);
    let (next, drain) = full.step(&lift.fluid, 300., Components::default()).unwrap();
    near(next.inventory_sm3, q * 75.);
    near(
        next.inventory_sm3 + (drain.oil_sm3_s + drain.water_sm3_s + drain.gas_sm3_s) * 300.,
        full.inventory_sm3,
    );
    assert!(initial.step(&lift.fluid, -1., q).is_err());
}
