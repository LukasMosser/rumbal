//! Integration tests that require a real device.
#![cfg(feature = "cuda")]
use darcy::{blackoil, deck::read_deck, simulate, Options};

#[test]
fn compare_dissolved_and_mobile_gas_through_rate_change() {
    let d = read_deck("tests/small.DATA").unwrap();
    let opt = Options {
        blocks: vec![1, 2, 3],
        max_dt: 1.,
        cnv: 1e-7,
        balance: 1e-9,
        ..Default::default()
    };
    let mut cpu = vec![];
    let mut gpu = vec![];
    simulate(&d, &opt, |r| cpu.push(r)).unwrap();
    let stats = blackoil::simulate(&d, &opt, |r| gpu.push(r)).unwrap();
    assert_eq!(gpu.len(), 6);
    assert_eq!(stats.accepted, 60);
    assert!(stats.max_balance <= opt.balance && stats.max_cnv <= opt.cnv);
    assert!(stats.inventory_error.iter().all(|x| x.abs() < 1e-6));
    assert!(gpu[0].blocks[0].3 > 0. && gpu[0].blocks[2].3 == 0.);
    assert!(gpu[2].blocks[2].3 > 0.);
    assert!((gpu[5].injected[2] - 27000.).abs() < 1e-6);
    for (a, b) in gpu.iter().zip(cpu) {
        assert_eq!(a.day, b.day);
        let close = |v: f64, w: f64| {
            assert!(
                (v - w).abs() < 2e-5 * w.abs().max(1.),
                "day {}: {v} vs {w}",
                a.day
            )
        };
        close(a.pressure, b.pressure);
        for i in 0..3 {
            close(a.production[i], b.production[i]);
            close(a.produced[i], b.produced[i]);
            close(a.injection[i], b.injection[i]);
            let ((_, p, sw, sg, rs, rv), (_, q, w, g, s, v)) = (a.blocks[i], b.blocks[i]);
            close(p, q);
            close(sw, w);
            close(sg, g);
            close(rs, s);
            close(rv, v);
        }
        for (actual, expected) in a.bhp.iter().zip(&b.bhp) {
            close(actual.1, expected.1);
        }
    }
}

#[test]
fn drsdt_survives_rejected_trial() {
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
        ..Default::default()
    };
    let stats = blackoil::simulate(&d, &opt, |r| {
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
fn pressure_limits_and_closed_grid() {
    let mut d = read_deck("tests/small.DATA").unwrap();
    d.tstep.truncate(1);
    d.wells[0].bhp = 2590.;
    d.wells[1].bhp = 2610.;
    blackoil::simulate(&d, &Options::default(), |r| {
        assert_eq!(r.bhp[0].1, 2590.);
        assert_eq!(r.bhp[1].1, 2610.);
        assert!((0.0..400.).contains(&r.production[0]));
        assert!((0.0..800.).contains(&r.injection[2]));
    })
    .unwrap();
    d.wells.clear();
    d.controls.clear();
    let stats = blackoil::simulate(&d, &Options::default(), |r| {
        assert!((r.pressure - 2600.).abs() < 1e-9);
        assert_eq!(r.produced, [0.; 3]);
        assert_eq!(r.injected, [0.; 3]);
    })
    .unwrap();
    assert_eq!(stats.newton, 0);
}

#[test]
fn automatic_gas_dispatch() {
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_darcy-cuda"))
        .args(["tests/small.DATA", "20", "--repeat", "2", "--blocks", "1,2"])
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let csv = String::from_utf8(result.stdout).unwrap();
    assert!(csv.lines().next().unwrap().contains("BGSAT_1,BRS_1"));
    assert!(csv.lines().next().unwrap().contains("BGSAT_2,BRS_2"));
    assert_eq!(csv.lines().count(), 3);
    assert_eq!(
        String::from_utf8(result.stderr)
            .unwrap()
            .lines()
            .filter(|s| s.starts_with('{'))
            .count(),
        2
    );
}

#[test]
fn multilevel_pressure_corrections_agree_with_cpu() {
    use blackoil::Preconditioner::{CprAggregation, CprAmg};
    // Include the maximum reduction tile width, an odd padded last block,
    // a pressure graph wider than one warp, and variable coefficients.
    for (nx, ny, pc, band) in [
        (7, 1, CprAmg, 1),
        (19, 7, CprAmg, 7),
        (35, 32, CprAmg, 32),
        (37, 33, CprAmg, 0),
        (17, 13, CprAggregation, 0),
    ] {
        let mut d = read_deck("tests/small.DATA").unwrap();
        let n = nx * ny;
        d.nx = nx;
        d.ny = ny;
        for a in [
            &mut d.dx,
            &mut d.dy,
            &mut d.dz,
            &mut d.tops,
            &mut d.poro,
            &mut d.permx,
            &mut d.permy,
            &mut d.permz,
            &mut d.actnum,
            &mut d.pressure,
            &mut d.rs,
            &mut d.swat,
            &mut d.sgas,
        ] {
            a.resize(n, a[0]);
        }
        for (i, x) in d.permx.iter_mut().enumerate() {
            *x *= 1. + (i % 5) as f64;
        }
        if ny > 1 {
            d.actnum[n / 2] = 0.;
        }
        d.wells[0].cells = vec![n - 1];
        d.controls.clear();
        d.tstep = vec![0.5, 0.5, 0.5];
        let opt = Options {
            blocks: vec![1, n],
            cnv: 1e-7,
            balance: 1e-10,
            ..Default::default()
        };
        let mut cpu = vec![];
        let mut gpu = vec![];
        simulate(&d, &opt, |r| cpu.push(r)).unwrap();
        let stats = blackoil::simulate_with(&d, &opt, pc, |r| gpu.push(r)).unwrap();
        let info = stats.gpu_cpr.unwrap();
        assert_eq!(info.band, band);
        assert!(
            info.levels > 1
                && info.cycles >= stats.linear
                && info.cycles <= 2 * stats.linear
                && stats.linear > 0
        );
        assert_eq!(gpu.len(), 3);
        for (a, b) in gpu.iter().zip(cpu) {
            assert!((a.pressure - b.pressure).abs() < 0.005);
            for (x, y) in a.blocks.iter().zip(b.blocks) {
                assert!((x.1 - y.1).abs() < 0.01);
                assert!((x.3 - y.3).abs() < 1e-5);
                assert!((x.4 - y.4).abs() < 1e-5);
            }
        }
    }
}
