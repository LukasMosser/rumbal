use darcy::{deck::read_deck, simulate, Options};

#[test]
fn gas_front_rates_and_component_balance() {
    let d = read_deck("tests/small.DATA").unwrap();
    let opt = Options {
        blocks: d.blocks.clone(),
        ..Default::default()
    };
    let mut rows = vec![];
    let stats = simulate(&d, &opt, |r| rows.push(r)).unwrap();
    assert_eq!(rows.len(), 6);
    assert!(stats.accepted > rows.len());
    assert!(stats.max_balance <= opt.balance);
    assert!(stats.max_cnv <= opt.cnv);
    assert!(stats.inventory_error.iter().all(|e| e.abs() < 2e-6));
    for (i, r) in rows.iter().enumerate() {
        assert_eq!(r.day, 10. * (i + 1) as f64);
        let target = if i < 3 { 800. } else { 100. };
        assert!((r.injection[2] - target).abs() < 1e-7);
        assert!((r.production[0] - 400.).abs() < 1e-7);
        for &(_, p, sw, sg, rs, rv) in &r.blocks {
            assert!(p > 0. && sw >= 0. && sg >= 0. && sw + sg <= 1. + 1e-12);
            assert!(rs >= 0. && rv == 0.);
        }
    }
    assert!(rows[0].blocks[0].3 > 0.);
    assert_eq!(rows[0].blocks[1].3, 0.);
    assert!(rows[2].blocks[1].3 > 0.);
    assert!((rows[5].injected[2] - 27000.).abs() < 1e-6);
    assert!((rows[5].produced[0] - 24000.).abs() < 1e-6);
}

#[test]
fn closed_grid_stays_in_equilibrium() {
    let mut d = read_deck("tests/small.DATA").unwrap();
    d.wells.clear();
    d.controls.clear();
    let stats = simulate(&d, &Options::default(), |r| {
        assert!((r.pressure - 2600.).abs() < 1e-9);
        assert_eq!(r.produced, [0.; 3]);
        assert_eq!(r.injected, [0.; 3]);
    })
    .unwrap();
    assert_eq!(stats.newton, 0);
    assert_eq!(stats.inventory_error, [0.; 3]);
}

#[test]
fn pressure_bound_overrides_target() {
    let mut d = read_deck("tests/small.DATA").unwrap();
    d.tstep.truncate(1);
    d.wells[0].bhp = 2590.;
    d.wells[1].bhp = 2610.;
    simulate(&d, &Options::default(), |r| {
        assert_eq!(r.bhp[0].1, 2590.);
        assert_eq!(r.bhp[1].1, 2610.);
        assert!((0.0..400.).contains(&r.production[0]));
        assert!((0.0..800.).contains(&r.injection[2]));
    })
    .unwrap();
}

#[test]
fn drsdt_is_monotone_even_when_a_trial_is_cut_back() {
    let mut d = read_deck("tests/small.DATA").unwrap();
    d.drsdt = 0.;
    d.tuning = Some(darcy::deck::Tuning {
        initial_dt: 10.,
        max_newton: 4,
        ..Default::default()
    });
    let mut previous = [0.8; 3];
    let opt = Options {
        blocks: vec![1, 2, 3],
        ..Options::default()
    };
    let stats = simulate(&d, &opt, |r| {
        for (prev, b) in previous.iter_mut().zip(&r.blocks) {
            assert!(b.4 <= *prev + 1e-10);
            *prev = b.4;
        }
    })
    .unwrap();
    assert!(stats.rejected > 0);
    assert!(stats.inventory_error.iter().all(|e| e.abs() < 1e-5));
}

#[test]
fn invalid_block_and_bad_tolerance_return_errors() {
    let d = read_deck("tests/small.DATA").unwrap();
    for opt in [
        Options {
            blocks: vec![4],
            ..Default::default()
        },
        Options {
            max_dt: f64::NAN,
            ..Default::default()
        },
        Options {
            linear_tolerance: 0.,
            ..Default::default()
        },
    ] {
        assert!(simulate(&d, &opt, |_| panic!("unexpected report")).is_err());
    }
}

#[test]
fn repeating_a_rate_control_preserves_wellbore_head() {
    let mut d = read_deck("tests/small.DATA").unwrap();
    d.tstep = vec![5., 5., 5.];
    d.wells[0].depth -= 200.;
    d.controls.clear();
    let history = |deck: &darcy::deck::Deck| {
        let mut bhps = vec![];
        simulate(deck, &Options::default(), |r| bhps.push(r.bhp)).unwrap();
        bhps
    };
    let unchanged = history(&d);
    d.controls.insert(1, d.wells.clone());
    assert_eq!(history(&d), unchanged);
}
