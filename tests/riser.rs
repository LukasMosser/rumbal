use rumbal::riser::Riser;
fn model() -> Riser {
    Riser {
        diameter_m: 0.15,
        height_m: 80.,
        feed_length_m: 800.,
        decline_rad: 0.04,
        density_kg_m3: 850.,
        rt_j_kg: 140000.,
        separator_pa: 500000.,
        gas_in_kg_s: 0.09,
        liquid_in_kg_s: 2.,
        choke_m2: 0.0006,
        bend_cd: 0.45,
        flooding_m_s: 0.28,
    }
}
fn simulate(p: Riser, dt: f64) -> (Vec<f64>, f64, f64) {
    let initial = p.initial(0.65).unwrap();
    let mut m = initial;
    let mut events = Vec::new();
    let (mut g, mut l, mut peak, mut last, mut low, mut high) =
        (0., 0., 0_f64, 0., f64::INFINITY, 0_f64);
    for i in 1..=(5400. / dt) as usize {
        let step = p.step(m, dt).unwrap();
        m = step.next;
        let f = p.flow(m).unwrap();
        let t = i as f64 * dt;
        if f.exposed > 0.15 && last <= 0.15 {
            events.push(t)
        }
        last = f.exposed;
        if t > 3000. {
            peak = peak.max(f.liquid_out_kg_s);
            low = low.min(f.feed_pa);
            high = high.max(f.feed_pa);
        }
        if f.exposed == 0. {
            assert_eq!(f.transfer_kg_s, 0.);
        }
        g += step.gas_out_kg;
        l += step.liquid_out_kg;
    }
    let eg = m.feed_gas_kg + m.riser_gas_kg - initial.feed_gas_kg - initial.riser_gas_kg + g
        - p.gas_in_kg_s * 5400.;
    let el = m.liquid_kg - initial.liquid_kg + l - p.liquid_in_kg_s * 5400.;
    println!(
        "dt {dt}, events {events:?}, gas {eg:e}, liquid {el:e}, peak {peak}, span {}",
        high - low
    );
    assert!(eg.abs() < 1e-7 && el.abs() < 1e-7);
    (events, peak, high - low)
}
#[test]
fn repeated_blockage_release_and_refinement() {
    let (events, peak, span) = simulate(model(), 0.1);
    let (fine, q, s) = simulate(model(), 0.05);
    assert_eq!(events.len(), 4);
    assert_eq!(fine.len(), events.len());
    for (a, b) in events.iter().zip(fine) {
        assert!((a - b).abs() <= 0.101);
    }
    assert!(span > 5e5 && peak > 6. && (q - peak).abs() < 0.001 && (s - span).abs() < 10.);
}
#[test]
fn tighter_outlet_settles_at_the_feed_rate() {
    let mut p = model();
    p.choke_m2 = 0.00026;
    let (_, peak, span) = simulate(p, 0.1);
    assert!((peak - p.liquid_in_kg_s).abs() < 1e-3 && span < 100.);
}
#[test]
fn hydrostatic_start_and_validation() {
    let p = model();
    let m = p.initial(0.65).unwrap();
    let f = p.flow(m).unwrap();
    assert!((f.top_pa - p.separator_pa).abs() < 1e-5);
    assert!((f.riser_holdup - 0.65).abs() < 1e-10);
    assert!(f.transfer_kg_s < 1e-8);
    assert!(p.step(m, 0.).is_err());
    assert!(p.initial(1.).is_err());
}
