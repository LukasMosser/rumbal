use rumbal::surge::Surge;
fn pipe() -> Surge {
    Surge {
        length_m: 1200.,
        diameter_m: 0.085,
        density_kg_m3: 1000.,
        wave_speed_m_s: 1000.,
        supply_pa: 3.5e6,
        initial_speed_m_s: 0.85,
        darcy_factor: 0.,
        closure_s: 0.,
        cells: 120,
    }
}
#[test]
fn reflected_step_and_arrival() {
    let mut p = pipe();
    for n in [60, 120, 240] {
        p.cells = n;
        let mut k = 0;
        let mut worst: f64 = 0.;
        p.run(4 * n, |s| {
            let rise = s.pressure_pa[n] - 3.5e6;
            let expected = if k == 0 {
                0.
            } else if k <= 2 * n {
                850000.
            } else {
                -850000.
            };
            worst = worst.max((rise - expected).abs());
            if k == n / 2 {
                assert_eq!(s.pressure_pa[n / 2], 3.5e6)
            }
            if k == n / 2 + 1 {
                assert_eq!(s.pressure_pa[n / 2], 4.35e6)
            }
            assert_eq!(s.pressure_pa[0], 3.5e6);
            k += 1;
        })
        .unwrap();
        assert!(worst < 1e-7);
    }
}
#[test]
fn slower_closure_reduces_surge() {
    let mut p = pipe();
    p.closure_s = 4. * p.one_way_s();
    let mut peak: f64 = 0.;
    p.run(8 * p.cells, |s| {
        peak = peak.max(s.pressure_pa[p.cells] - p.supply_pa)
    })
    .unwrap();
    assert!((peak - 425000.).abs() < 1e-6);
    p.darcy_factor = 0.018;
    let mut low = f64::INFINITY;
    p.run(8 * p.cells, |s| low = low.min(s.pressure_pa[p.cells]))
        .unwrap();
    assert!(low > 0. && low < 3.5e6);
}
#[test]
fn rejects_column_separation_and_invalid_parameters() {
    let mut p = pipe();
    p.supply_pa = 4e5;
    assert!(p.run(4 * p.cells, |_| {}).is_err());
    p.cells = 0;
    assert!(p.run(1, |_| {}).is_err());
}
