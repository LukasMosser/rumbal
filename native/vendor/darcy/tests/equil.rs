//! Analytical FIELD equilibration checks. These use synthetic fluids and no Flow outputs.
use darcy::{
    coupling::{Control, Session},
    deck::{read_deck, Deck},
    Options,
};

fn close(actual: f64, expected: f64) {
    assert!((actual - expected).abs() < 1e-9, "{actual} vs {expected}");
}

// Unit formation volume factors and constant phase densities give exact
// gradients of 0.25 psi/ft in oil and 0.5 psi/ft in water. At 5100 ft
// Po = 3025, Pw = 3024. Linear Pcow runs from 4 to -2 psi.
fn column() -> Deck {
    let mut d = read_deck("tests/water.DATA").unwrap();
    d.pressure.clear();
    d.swat.clear();
    d.sgas.clear();
    d.equil = vec![5000., 3000., 5100., 1., 4500., 0., 0., 0., 0.];
    d.pvdo = vec![vec![100., 1., 1.], vec![4000., 1., 1.]];
    d.pvtw = vec![3000., 1., 0., 1., 0.];
    d.density[..2].copy_from_slice(&[36., 72.]);
    d.swof = vec![vec![0.2, 0., 1., 4.], vec![0.8, 1., 0., -2.]];
    d
}

fn check(d: &Deck, expected: &[(f64, f64)]) {
    let opt = Options {
        blocks: (1..=expected.len()).collect(),
        ..Options::default()
    };
    let sim = Session::new(d, &opt).unwrap();
    let blocks = &sim.current().report.blocks;
    assert_eq!(blocks.len(), expected.len());
    for (&(_, p, sw, sg, _, _), &(pressure, saturation)) in blocks.iter().zip(expected) {
        close(p, pressure);
        close(sw, saturation);
        close(sg, 0.);
    }
}

#[test]
fn capillary_transition_preserves_oil_pressure_until_upper_water_endpoint() {
    let mut d = column();
    // Cell centers are 10 ft below the tops. Clipping at Swl preserves Po.
    // Clipping at Swu preserves Pw, even with residual oil saturation 0.2.
    d.tops[..6].copy_from_slice(&[5066., 5078., 5090., 5098., 5102., 5130.]);
    check(
        &d,
        &[
            (3019., 0.2),
            (3022., 0.2),
            (3025., 0.5),
            (3027., 0.7),
            (3028., 0.8),
            (3042., 0.8),
        ],
    );
}

#[test]
fn sharp_contact_uses_the_water_gradient_below_contact() {
    let mut d = column();
    d.equil[3] = 0.;
    for row in &mut d.swof {
        row[3] = 0.;
    }
    d.tops[..3].copy_from_slice(&[5050., 5130., 5170.]);
    check(&d, &[(3015., 0.2), (3045., 0.8), (3065., 0.8)]);
}

#[test]
fn equilibrated_water_zone_stays_at_rest_with_shut_wells() {
    let mut d = column();
    for (i, top) in d.tops.iter_mut().enumerate() {
        // Overlapping lateral faces connect water-filled cells 5 ft apart.
        *top = 5130. + (i % d.nx) as f64 * 5.;
    }
    let opt = Options {
        blocks: (1..=d.tops.len()).collect(),
        cnv: 1e-12,
        balance: 1e-12,
        ..Options::default()
    };
    let mut sim = Session::new(&d, &opt).unwrap();
    let trial = sim
        .evaluate(0.1, &[("P1", Control::Shut), ("I1", Control::Shut)])
        .unwrap();
    let s = trial.step();
    for &(g, p, sw, _, _, _) in &s.report.blocks {
        close(p, 3042. + ((g - 1) % d.nx) as f64 * 2.5);
        close(sw, 0.8);
    }
    assert_eq!(s.report.production, [0.; 3]);
    assert_eq!(s.report.injection, [0.; 3]);
}

#[test]
fn prescribed_states_and_swatinit_keep_their_pressure_convention() {
    let mut d = read_deck("tests/water.DATA").unwrap();
    d.swat[0] = 0.8;
    d.pressure[0] = 2876.;
    check(&d, &[(2876., 0.8)]);

    let mut d = column();
    d.tops.fill(5130.);
    d.equil[3] = 0.;
    for row in &mut d.swof {
        row[3] = 0.;
    }
    d.swatinit = vec![0.55; d.tops.len()];
    check(&d, &[(3035., 0.55)]);
}

#[test]
fn dissolved_gas_limit_uses_the_corrected_oil_pressure() {
    let mut d = read_deck("tests/small.DATA").unwrap();
    d.pressure.clear();
    d.swat.clear();
    d.sgas.clear();
    d.rs.clear();
    d.equil = vec![5000., 2400., 5000., 0., 4500., 0., 1., 0., 0.];
    d.rsvd = vec![vec![4500., 1.], vec![5600., 1.]];
    d.tops.fill(5480.);
    d.pvtw = vec![2400., 1., 0., 1., 0.];
    d.density[1] = 72.;
    d.swof = vec![vec![0.2, 0., 1., 4.], vec![0.8, 1., 0., -2.]];
    let opt = Options {
        blocks: vec![1],
        ..Options::default()
    };
    let sim = Session::new(&d, &opt).unwrap();
    let (_, p, sw, sg, rs, _) = sim.current().report.blocks[0];
    // Pw = 2400 + 500 * 0.5, Po = Pw - 2. The PVTO bubble-point
    // branch runs from (1500, 0.5) to (3000, 1.0) in psi and Mscf/STB.
    close(p, 2648.);
    close(sw, 0.8);
    close(sg, 0.);
    close(rs, 2648. / 3000.);
}
