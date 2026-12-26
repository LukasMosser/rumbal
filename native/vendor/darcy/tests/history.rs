//! A standalone compressible case, and a full-grid test with cached OPM inputs.
use darcy::{
    corner::history::{first_interval, simulate, HistoryOptions},
    Options,
};

#[test]
fn two_days_of_resv_production_with_free_gas() {
    let path = std::env::temp_dir().join(format!("history-{}.DATA", std::process::id()));
    let text = include_str!("corner.DATA")
        .replace("METRIC", "METRIC\nSTART\n 6 NOV 1997 /")
        .replace("PROPS", "PROPS\nSCALECRS\n YES /")
        .replace("50 0 /", "50 0.001 /")
        .replace(
            "SCHEDULE\nEND",
            "SCHEDULE
WELSPECS
 'P' 'FIELD' 1 1 1* 'OIL' /
/
COMPDAT
 'P' 1 1 2 2 OPEN 1* 1.5 /
/
WCONHIST
 'P' OPEN RESV 0.1 0.01 1 /
/
DATES
 8 NOV 1997 /
/
UNSUPPORTED
",
        );
    std::fs::write(&path, &text).unwrap();
    let opt = Options {
        max_dt: 0.5,
        ..Default::default()
    };
    let r = first_interval(&path, &opt, false).unwrap();
    assert_eq!(r.stats.accepted, 4);
    let end = r.steps.last().unwrap();
    assert_eq!(end.day, 2.);
    assert!(end.pressure < r.steps[0].pressure);
    assert_eq!(r.completions[0].ijk, [1, 1, 2]);
    assert!(end.produced.iter().all(|&q| q > 0.));
    assert!(r.cells.iter().any(|s| s.sg > 0.));
    assert!(r.cells.iter().any(|s| s.sg == 0. && s.rs > 0.));
    for k in 0..3 {
        assert!((r.initial[k] - end.inventory[k] - end.produced[k]).abs() / r.initial[k] < 1e-6);
    }
    #[cfg(feature = "cuda")]
    {
        let other = first_interval(&path, &opt, true).unwrap();
        assert!(other.stats.gpu_cpr.unwrap().cycles > 0);
        assert!((other.steps.last().unwrap().pressure - end.pressure).abs() < 1e-4);
    }
    #[cfg(not(feature = "cuda"))]
    assert!(first_interval(&path, &opt, true).is_err());
    // Reading a longer prefix must validate the previously unseen controls.
    let mut run = HistoryOptions {
        intervals: 2,
        snapshots: true,
        ..HistoryOptions::default()
    };
    assert!(simulate(&path, &opt, &run).is_err());
    std::fs::write(
        &path,
        text.replace(
            "UNSUPPORTED",
            "WCONHIST
 'P' OPEN RESV 0.2 0.02 2 /
/
DATES
 9 NOV 1997 /
/
END",
        ),
    )
    .unwrap();
    for invalid in [
        vec![2., 2., 3.],
        vec![1., 3.],
        vec![2., 3., 4.],
        vec![f64::NAN, 2., 3.],
    ] {
        run.endpoints = invalid;
        assert!(simulate(&path, &opt, &run).is_err());
    }
    run.endpoints = vec![2., 3.];
    let extended = simulate(&path, &opt, &run).unwrap();
    assert_eq!(extended.snapshots.len(), 2);
    assert_eq!(extended.steps.len(), 6);
    assert_eq!(extended.steps[3].produced, end.produced);
    assert!(extended.steps[5].rates[0] > 1.9 * end.rates[0]);
    assert!(extended.steps[5].produced[0] > end.produced[0]);
    assert!(extended.stats.inventory_error.iter().all(|&x| x < 1e-6));
    std::fs::remove_file(path).unwrap();
}

#[test]
#[ignore = "run python3 bench/norne/fetch.py first"]
fn norne_first_report() {
    let result =
        first_interval(".data/norne/NORNE_ATW2013.DATA", &Options::default(), false).unwrap();
    assert_eq!(result.stats.active, 44431);
    assert_eq!(result.threshold_faces, 95);
    assert_eq!(result.stats.rejected, 0);
    assert_eq!(result.completions.len(), 18);
    assert!(result.stats.inventory_error.iter().all(|&e| e < 1e-6));
    let end = result.steps.last().unwrap();
    assert_eq!(end.day, 8.);
    assert!((end.pressure - 271.32214).abs() < 0.01);
    for (q, reference) in end.produced.iter().zip([34967.15625, 36.031433, 3797905.]) {
        assert!((q / reference - 1.).abs() < 0.001);
    }
    for (name, bhp) in [
        ("C-4H", 267.83047),
        ("B-2H", 270.69983),
        ("D-1H", 219.69374),
    ] {
        let w = end.wells.iter().find(|w| w.name == name).unwrap();
        assert!((w.bhp - bhp).abs() < 0.02);
        if name != "D-1H" {
            assert_eq!(w.rates, [0.; 3]);
            assert!(result
                .completions
                .iter()
                .any(|c| c.well == name && c.rates[2] < 0.));
            assert!(result
                .completions
                .iter()
                .any(|c| c.well == name && c.rates[2] > 0.));
        }
    }
}

#[test]
#[ignore = "run python3 bench/norne/fetch.py first"]
fn norne_gas_injection_and_new_producer() {
    let run = HistoryOptions {
        intervals: 7,
        endpoints: vec![1., 4., 8., 16.5, 25., 41., 56., 87., 115., 143.],
        ..Default::default()
    };
    let result = simulate(".data/norne/NORNE_ATW2013.DATA", &Options::default(), &run).unwrap();
    let rows: Vec<_> = result.steps.iter().filter(|r| r.report).collect();
    assert_eq!(
        rows.iter().map(|r| r.day).collect::<Vec<_>>(),
        [8., 25., 41., 56., 87., 115., 143.]
    );
    assert_eq!(result.stats.rejected, 0);
    assert_eq!(result.completions.len(), 27);
    assert_eq!(rows[0].injected, [0.; 3]);
    assert!((rows[1].injected[2] - 392180.973 * 17.).abs() < 1e-4);
    assert!(!rows[0].wells.iter().any(|w| w.injector));
    assert!(rows[1].wells.iter().any(|w| w.name == "C-4H" && w.injector));
    assert_eq!(rows[2].wells.len(), 3);
    assert!(rows[3]
        .wells
        .iter()
        .any(|w| w.name == "D-2H" && w.rates[0] > 0.));
    let last = rows.last().unwrap();
    assert!((last.injected[2] - 129083224.).abs() < 4.);
    assert!((last.pressure - 259.59305).abs() < 0.01);
    for (q, reference) in last
        .produced
        .iter()
        .zip([1334959.625, 1365.22827, 143430432.])
    {
        assert!((q / reference - 1.).abs() < 0.001);
    }
    assert!(result.stats.inventory_error.iter().all(|&x| x < 1e-6));
}
