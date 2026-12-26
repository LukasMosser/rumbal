//! Synthetic columns with constant phase densities for hand-computable gradients.
use super::*;

pub(in crate::corner) fn layers() -> Input {
    let mut data = Input {
        dims: [1, 1, 4],
        ..Default::default()
    };
    for (name,value) in [
        ("METRIC",""), ("DISGAS",""), ("VAPOIL",""), ("GAS",""), ("OIL",""), ("WATER",""),
        ("EQLDIMS","2 20"),
        ("PVTO","0 10 1 2 210 1 2 / 100 110 1 2 210 1 2 / / 0 10 2 1 210 2 1 / 100 110 2 1 210 2 1 / /"),
        ("PVTG","10 .001 .01 1 0 .01 1 / 110 .001 .01 1 0 .01 1 / / 10 .001 .01 1 0 .01 1 / 110 .001 .01 1 0 .01 1 / /"),
        ("DENSITY","800 1000 1 / 800 1000 1"),
        ("PVTW","50 1 0 1 0 / 50 1 0 1 0"),
        ("ROCK","50 0  / 50 1D-4"),
        ("SWOF","0 0 1 2 1 1 0 0"),
        ("SGOF","0 0 1 0 1 1 0 0"),
        ("EQUIL","100 50 110 0 100 0 1 0 0 / 125 100 135 0 125 0 2 0 0"),
        ("RSVD","90 10 110 10 / 90 20 140 20"),
    ]{
        let records=value.split('/').map(|r|r.split_whitespace().map(str::to_owned).collect()).collect();
        data.keywords.insert(name.into(),records);
    }
    let corners = (0..8)
        .flat_map(|i| [90. + 10. * f64::from((i + 1) / 2); 4])
        .collect();
    for (name, array) in [
        (
            "COORD",
            vec![
                0., 0., 0., 0., 0., 1., 1., 0., 0., 1., 0., 1., 0., 1., 0., 0., 1., 1., 1., 1., 0.,
                1., 1., 1.,
            ],
        ),
        ("ZCORN", corners),
        ("ACTNUM", vec![1.; 4]),
        ("PORO", vec![1.; 4]),
        ("NTG", vec![1.; 4]),
        ("SWL", vec![0.1; 4]),
        ("SGU", vec![0.9; 4]),
        ("SWU", vec![1.; 4]),
        ("SGL", vec![0.; 4]),
        ("EQLNUM", vec![1., 1., 1., 2.]),
        ("PVTNUM", vec![1., 1., 1., 2.]),
        ("SATNUM", vec![1.; 4]),
        ("SWATINIT", vec![0.05, 0.25, 0.2, 0.25]),
    ] {
        data.arrays.insert(name.into(), array);
    }
    data
}

fn close(actual: f64, expected: f64) {
    assert!((actual - expected).abs() < 1e-9, "{actual} vs {expected}");
}

#[test]
fn sharp_gas_contact_water_transition_and_two_pvt_regions() {
    let input = layers();
    let grid = Grid::build(&input).unwrap();
    let a = initialize(&input, &grid).unwrap();
    let gravity = 9.80665e-5;
    let contact = 50. + 810. * 10. * gravity;
    let gas = a[0];
    close(gas.pressure, 50. - 180. * 5. * gravity);
    close(gas.sw, 0.1);
    close(gas.sg, 0.9);
    close(gas.rs, gas.pressure - 10.);
    close(gas.free_gas, 900.);
    close(gas.vaporized_oil, 0.9);
    close(gas.oil, 0.);
    let oil = a[1];
    close(oil.sw, 0.25);
    close(oil.sg, 0.);
    close(oil.pressure, 50. + 810. * 5. * gravity);
    close(oil.water_pressure, contact - 1000. * 5. * gravity);
    close(
        oil.pcow_max * (1. - oil.sw) / 0.9,
        oil.pressure - oil.water_pressure,
    );
    close(oil.oil, 7.5);
    close(oil.dissolved_gas, 75.);
    let water = a[2];
    close(water.sw, 1.);
    close(water.pressure, contact + 1000. * 5. * gravity);
    close(water.water, 10.);
    close(water.oil, 0.);
    let second = a[3];
    close(second.pressure, 100.);
    close(second.sg, 0.);
    close(second.rs, 20.);
    close(second.pore_volume, 10. * (1. + 0.005 + 0.005 * 0.005 / 2.));
    close(second.oil, second.pore_volume * 0.75 / 2.);
}

#[test]
fn undersaturated_oil_interpolates_at_common_absolute_pressure() {
    let mut input = layers();
    let branch = &mut input.keywords.get_mut("PVTO").unwrap()[0];
    branch[5] = "0.5".into();
    let t = Tables::read(&input).unwrap();
    let f = &t.pvt[0];
    // For Rs=0, 1/B rises from 1 at 10 bar to 2 at 210 bar. At
    // 110 bar, interpolate that value halfway to 1/B=1 at Rs=100.
    close(inverse_oil(f, 110., 50.), 1.25);
    // Saturated oil uses the bubble-point endpoints instead.
    close(inverse_oil(f, 60., 50.), 1.);
}

#[test]
fn rejects_inconsistent_regions_and_capillarity() {
    let base = layers();
    let grid = Grid::build(&base).unwrap();
    for (key, value) in [
        ("PVTNUM", 2.),
        ("EQLNUM", 1.1),
        ("SATNUM", 0.),
        ("SWATINIT", 1.1),
        ("SGU", 0.8),
    ] {
        let mut input = layers();
        input.arrays.get_mut(key).unwrap()[0] = value;
        assert!(initialize(&input, &grid).is_err(), "{key}");
    }
    let mut input = layers();
    input.keywords.get_mut("SGOF").unwrap()[0][7] = "1".into();
    assert!(initialize(&input, &grid).is_err());
}
