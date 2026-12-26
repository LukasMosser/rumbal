//! Hydrostatic pressure in a two-completion injector with a datum above both layers.
use darcy::{
    coupling::{Control, Session},
    deck::{read_deck, Deck},
    Options,
};

fn deck() -> Deck {
    let mut d = read_deck("tests/coupling.DATA").unwrap();
    // Pure water injection. The pressure dependence distinguishes segment
    // midpoints from a midpoint always measured from the BHP datum.
    d.pvtw = vec![3000., 1., 3e-6, 1., 0.];
    d.wells.iter_mut().find(|w| w.name == "IW").unwrap().depth = 4910.;
    d
}

fn check(mut sim: Session<'_>) {
    let controls = |bhp| {
        [
            ("IW", Control::Bhp(bhp)),
            ("IG", Control::Shut),
            ("P1", Control::Shut),
            ("P2", Control::Shut),
        ]
    };
    // An unelected startup trial cannot affect the initial column.
    drop(sim.evaluate(0.1, &controls(3300.)).unwrap());
    let first = sim.evaluate(0.1, &controls(3100.)).unwrap();
    let w = first.step().wells.iter().find(|w| w.name == "IW").unwrap();
    assert_eq!(w.completions.len(), 2);
    assert!(w.completions.iter().all(|p| p.rate[1] > 0.));
    let p1 = w.bhp + w.completions[0].head;
    let p2 = w.bhp + w.completions[1].head;
    let head = |dz: f64, p: f64| {
        let x = 3e-6 * (p - 3000.);
        dz * 62.4 * (1. + x + 0.5 * x * x) / 144.
    };
    // Cold start uses local water densities, predicts effective BHP, and
    // recomputes each flowing segment at its own provisional midpoint.
    let top = head(110., 3000.);
    let bottom = top + head(40., 3020.);
    let primed = head(110., 3100. + 0.5 * top);
    assert!((p1 - 3100. - primed).abs() < 1e-9);
    assert!((p2 - 3100. - primed - head(40., 3100. + (top + bottom) * 0.5)).abs() < 1e-9);
    // BHP at 4910 ft, and completion depths 5020 and 5060 ft.
    let upper = head(110., (w.bhp + p1) / 2.);
    let lower = upper + head(40., (p1 + p2) / 2.);
    sim.accept(first).unwrap();

    // Trial BHP changes must not alter the preceding accepted fluid column.
    drop(sim.evaluate(0.1, &controls(3150.)).unwrap());
    let second = sim.evaluate(0.1, &controls(3190.)).unwrap();
    let w = second.step().wells.iter().find(|w| w.name == "IW").unwrap();
    for (p, expected) in w.completions.iter().zip([upper, lower]) {
        assert!(
            (p.head - expected).abs() < 1e-9,
            "block {}: {} vs {expected}",
            p.block,
            p.head
        );
    }
}

#[test]
fn injector_density_uses_adjacent_accepted_pressures() {
    let d = deck();
    check(Session::new(&d, &Options::default()).unwrap());
}

#[test]
#[cfg(feature = "cuda")]
fn cuda_injector_density_uses_adjacent_accepted_pressures() {
    let d = deck();
    check(
        Session::new_cuda(
            &d,
            &Options::default(),
            darcy::blackoil::Preconditioner::Auto,
        )
        .unwrap(),
    );
}
