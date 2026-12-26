use darcy::{deck::read_deck, simulate, Options};

#[test]
fn reservoir_rate_and_quarter_connections() {
    let mut d = read_deck("tests/water.DATA").unwrap();
    let mut p = 2600.;
    let stats = simulate(&d, &Options::default(), |r| {
        let x = (p - 2000.) * 3e-6;
        let surface = 200. * (1. + x + 0.5 * x * x) / 1.05;
        assert!((r.injection[1] - surface).abs() < 1e-6);
        p = r.pressure;
    })
    .unwrap();
    assert_eq!(stats.accepted, 4);
    assert!(stats.inventory_error.iter().all(|e| e.abs() < 1e-6));
    let quarter = p;
    d.wells[0].mult = 1.;
    simulate(&d, &Options::default(), |r| p = r.pressure).unwrap();
    assert!(p < quarter);
    d.wells[1].bhp = 2100.;
    d.tstep.truncate(1);
    simulate(&d, &Options::default(), |r| {
        assert!((r.bhp[1].1 - 2100.).abs() < 1e-8);
        assert!(r.injection[1] < 190.);
    })
    .unwrap();
}

#[cfg(feature = "cuda")]
#[test]
fn compare_gpu_and_cpu_on_identical_timesteps() {
    let d = read_deck("tests/water.DATA").unwrap();
    let mut expected = Vec::new();
    simulate(&d, &Options::default(), |r| expected.push(r)).unwrap();
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_darcy-cuda"))
        .arg("tests/water.DATA")
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let csv = String::from_utf8(result.stdout).unwrap();
    assert_eq!(csv.lines().count(), expected.len() + 1);
    for (line, r) in csv.lines().skip(1).zip(expected) {
        let a: Vec<f64> = line.split(',').map(|x| x.parse().unwrap()).collect();
        for (actual, reference) in a.iter().zip([
            r.day,
            r.production[0],
            r.production[1],
            r.injection[1],
            r.produced[0],
            r.produced[1],
            r.injected[1],
            r.pressure,
            r.bhp[0].1,
            r.bhp[1].1,
        ]) {
            assert!(
                (actual - reference).abs() < 1e-4 * reference.abs().max(1.),
                "{actual} vs {reference}"
            );
        }
    }
}
