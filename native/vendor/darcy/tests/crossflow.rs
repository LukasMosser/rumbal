//! Two isolated layers communicate through a producer only. Unit formation
//! factors and linear relative permeabilities give closed-form completion laws.
use darcy::{
    coupling::{Control, Session},
    deck::{read_deck, Deck},
    Options,
};

const FT3_PER_BBL: f64 = 5.614583333333333;
const DT: f64 = 0.05;

fn deck() -> (Deck, Options) {
    let mut d = read_deck("tests/coupling.DATA").unwrap();
    d.controls.clear();
    d.wells.retain(|w| w.name == "P1");
    d.actnum.fill(0.);
    d.actnum[0] = 1.;
    d.actnum[4] = 1.;
    d.permz.fill(0.);
    d.pressure[0] = 3200.;
    d.pressure[4] = 2900.;
    let opt = Options {
        cnv: 1e-12,
        balance: 1e-12,
        linear_tolerance: 1e-10,
        blocks: vec![1, 5],
        ..Options::default()
    };
    (d, opt)
}

fn near(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-7 * b.abs().max(1.), "{a} vs {b}");
}

fn mobility(sw: f64, sg: f64) -> [f64; 3] {
    [(1. - sw - sg) / 0.8, (sw - 0.2) / 0.8, sg / 0.16]
}

fn storage(p: f64, sw: f64, sg: f64) -> [f64; 3] {
    let x = 1e-5 * (p - 3000.);
    let pore = 200. * 200. * 40. * 0.2 / FT3_PER_BBL * (1. + x + 0.5 * x * x);
    [(1. - sw - sg) * pore, sw * pore, sg * pore]
}

fn rate(bhp_limit: f64) -> Control {
    Control::Rate {
        rate: 45.,
        bhp_limit,
    }
}

fn verify(mut sim: Session<'_>) {
    let stale = sim.evaluate(DT, &[("P1", rate(2000.))]).unwrap();
    assert_eq!(stale.step().wells[0].completions[1].rate, [0.; 3]);
    let mut sim = sim.with_producer_crossflow().unwrap();
    assert!(sim.accept(stale).is_err());
    // BHP above every connection, or too high to sustain a net surface
    // outflow, must not let a producer provide unmetered injection.
    for control in [Control::Shut, Control::Bhp(3300.), Control::Bhp(3180.)] {
        let t = sim.evaluate(DT, &[("P1", control)]).unwrap();
        assert_eq!(t.step().report.production, [0.; 3]);
        assert!(t.step().wells[0]
            .completions
            .iter()
            .all(|p| p.rate == [0.; 3]));
    }
    for control in [rate(2000.), Control::Bhp(3000.), rate(3030.)] {
        let trial = sim.evaluate(DT, &[("P1", control)]).unwrap();
        let step = trial.step();
        let w = &step.wells[0];
        let old = sim.current();
        let mut m = [[0.; 3]; 2];
        let mut effective = [0.; 2];
        // Both legs have the composition of the sole source. At cold
        // startup this uses the initial mobilities. Later it is the preceding
        // accepted mixture, even for the downward-flowing segment.
        let (_, _, sw, sg, _, _) = old.report.blocks[0];
        let source = mobility(sw, sg);
        let rho = (50. * source[0] + 62.4 * source[1] + 50. / FT3_PER_BBL * source[2])
            / source.iter().sum::<f64>();
        for (i, perf) in w.completions.iter().enumerate() {
            near(perf.head, rho * (20. + 40. * i as f64) / 144.);
            let (_, p, sw, sg, _, _) = step.report.blocks[i];
            effective[i] = p - perf.head;
            m[i] = mobility(sw, sg);
            let (_, p0, sw0, sg0, _, _) = old.report.blocks[i];
            let before = storage(p0, sw0, sg0);
            let after = storage(p, sw, sg);
            for k in 0..3 {
                near(before[k] - after[k], perf.volume[k]);
                near(perf.rate[k] * DT, perf.volume[k]);
            }
        }
        let a = m[0].iter().sum::<f64>();
        let b = m[1].iter().sum::<f64>();
        let wi = 0.7;
        let expected = match control {
            Control::Bhp(p) => p,
            Control::Rate { rate, bhp_limit } => {
                ((a * effective[0] + b * effective[1] - rate * a / (wi * m[0][0])) / (a + b))
                    .max(bhp_limit)
            }
            _ => unreachable!(),
        };
        near(w.bhp, expected);
        assert!(w.bhp < effective[0] && w.bhp > effective[1]);
        for (k, mobility) in m[0].into_iter().enumerate() {
            let up = wi * mobility * (effective[0] - expected);
            let down = wi * b * (effective[1] - expected) * mobility / a;
            near(w.completions[0].rate[k], up);
            near(w.completions[1].rate[k], down);
            near(w.rate[k], up + down);
            near(step.report.production[k], up + down);
            near(
                step.report.produced[k] - old.report.produced[k],
                DT * (up + down),
            );
            near(step.report.injected[k], 0.);
            near(step.step_error[k], 0.);
        }
        if let Control::Rate { bhp_limit, rate } = control {
            if bhp_limit == 2000. {
                near(w.rate[0], rate);
            } else {
                near(w.bhp, bhp_limit);
                assert!(w.rate[0] < rate);
            }
        }
        drop(sim.evaluate(DT, &[("P1", Control::Shut)]).unwrap());
        sim.accept(trial).unwrap();
    }
    assert!(sim.with_producer_crossflow().is_err());
}

#[test]
fn mixed_producer_closes_both_cell_ledgers_and_honors_limits() {
    let (d, opt) = deck();
    verify(Session::new(&d, &opt).unwrap());
}

#[cfg(feature = "cuda")]
#[test]
fn cuda_mixed_producer_closes_both_cell_ledgers_and_honors_limits() {
    let (d, opt) = deck();
    verify(Session::new_cuda(&d, &opt, darcy::blackoil::Preconditioner::Auto).unwrap());
}
