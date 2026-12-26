//! Native FIELD transaction checks. The two-layer deck deliberately has
//! constant fluid properties so the perforation laws can be checked directly.
use darcy::{
    coupling::{Control, Session, Step, WellFlow},
    deck::{read_deck, Deck, Tuning},
    simulate, Options, Report,
};

#[cfg(feature = "cuda")]
use darcy::blackoil::Preconditioner;

const CASE: &str = "tests/coupling.DATA";
const FT3_PER_BBL: f64 = 5.614583333333333;

fn options() -> Options {
    Options {
        cnv: 1e-11,
        balance: 1e-11,
        linear_tolerance: 1e-10,
        blocks: (1..=8).collect(),
        ..Options::default()
    }
}

fn near(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.), "{a} vs {b}");
}

fn rate(rate: f64, bhp_limit: f64) -> Control {
    Control::Rate { rate, bhp_limit }
}

fn controls(late: bool) -> [(&'static str, Control); 4] {
    // Deliberately different from deck order.
    let (p, o, w, g) = if late {
        (2900., 75., 90., 20.)
    } else {
        (2780., 100., 130., 40.)
    };
    [
        ("IG", rate(g, 4000.)),
        ("P1", Control::Bhp(p)),
        ("IW", rate(w, 4000.)),
        ("P2", rate(o, 1500.)),
    ]
}

fn well<'a>(step: &'a Step, name: &str) -> &'a WellFlow {
    step.wells.iter().find(|w| w.name == name).unwrap()
}

fn compare_report(actual: &Report, expected: &Report) {
    near(actual.day, expected.day);
    near(actual.pressure, expected.pressure);
    for c in 0..3 {
        near(actual.production[c], expected.production[c]);
        near(actual.injection[c], expected.injection[c]);
        near(actual.produced[c], expected.produced[c]);
        near(actual.injected[c], expected.injected[c]);
    }
    assert_eq!(actual.bhp.len(), expected.bhp.len());
    for ((name, got), (key, want)) in actual.bhp.iter().zip(&expected.bhp) {
        assert_eq!(name, key);
        near(*got, *want);
    }
    assert_eq!(actual.blocks.len(), expected.blocks.len());
    for (a, b) in actual.blocks.iter().zip(&expected.blocks) {
        assert_eq!(a.0, b.0);
        near(a.1, b.1);
        near(a.2, b.2);
        near(a.3, b.3);
        near(a.4, b.4);
        near(a.5, b.5);
    }
}

fn inventory(r: &Report) -> [f64; 3] {
    let mut total = [0.; 3];
    for &(_, p, sw, sg, rs, rv) in &r.blocks {
        assert_eq!((rs, rv), (0., 0.));
        let x = 1e-5 * (p - 3000.);
        let pv = 200. * 200. * 40. * 0.2 / FT3_PER_BBL * (1. + x + 0.5 * x * x);
        total[0] += pv * (1. - sw - sg);
        total[1] += pv * sw;
        total[2] += pv * sg;
    }
    total
}

fn check_connections(d: &Deck, step: &Step, old: &Step) {
    let mut field = [[0.; 3]; 2];
    assert_eq!(step.wells.len(), 4);
    for spec in &d.wells {
        let w = well(step, &spec.name);
        assert_eq!(w.phase, spec.phase);
        assert_eq!(w.injector, spec.injector);
        near(
            w.bhp,
            step.report
                .bhp
                .iter()
                .find(|(id, _)| *id == w.name)
                .unwrap()
                .1,
        );
        assert_eq!(w.completions.len(), 2);
        // Startup uses the density of the target phase. Later the column
        // integrates the previous accepted mixture flowing up each segment.
        let rho = [50., 62.4, 0.05 * 1000. / FT3_PER_BBL];
        let mut z = spec.depth;
        let mut head = 0.;
        let mut sum = [0.; 3];
        for (j, perf) in w.completions.iter().enumerate() {
            assert_eq!(perf.block, spec.cells[j] + 1);
            near(perf.wi, spec.wi);
            let density = if old.report.day == 0. {
                match spec.phase.as_str() {
                    "OIL" => rho[0],
                    "WATER" => rho[1],
                    "GAS" => rho[2],
                    other => panic!("unknown phase {other}"),
                }
            } else {
                let last = well(old, &spec.name);
                let q = if j == 0 {
                    last.rate
                } else {
                    last.completions[1].rate
                };
                (rho[0] * q[0] + rho[1] * q[1] + rho[2] * q[2]) / q.iter().sum::<f64>()
            };
            let depth = 5020. + 40. * j as f64;
            head += (depth - z) * density / 144.;
            z = depth;
            near(perf.head, head);
            let (_, p, sw, sg, _, _) = step.report.blocks[perf.block - 1];
            // Linear relative permeability curves, unit B and unit liquid
            // viscosity. Gas viscosity is 0.2 cP. Only the injected phase
            // flows into the cell, with total mobility at reservoir conditions.
            let mob = [(1. - sw - sg) / 0.8, (sw - 0.2) / 0.8, sg / (0.8 * 0.2)];
            let dp = p - head - w.bhp;
            let expected = if w.injector {
                let k = if w.phase == "GAS" { 2 } else { 1 };
                let mut q = [0.; 3];
                q[k] = spec.wi * (-dp).max(0.) * mob.iter().sum::<f64>();
                q
            } else {
                mob.map(|m| m * spec.wi * dp.max(0.))
            };
            for c in 0..3 {
                near(perf.rate[c], expected[c]);
                near(perf.volume[c], expected[c] * step.dt);
                sum[c] += perf.rate[c];
            }
        }
        for (c, q) in sum.into_iter().enumerate() {
            near(w.rate[c], q);
            near(w.volume[c], q * step.dt);
            field[usize::from(w.injector)][c] += q;
        }
    }
    for (totals, reported) in field
        .into_iter()
        .zip([step.report.production, step.report.injection])
    {
        for (a, b) in totals.into_iter().zip(reported) {
            near(a, b);
        }
    }
}

#[test]
fn four_wells_match_perforation_laws_native_history_and_storage() {
    let d = read_deck(CASE).unwrap();
    let opt = options();
    let mut rows = vec![];
    let stats = simulate(&d, &opt, |r| rows.push(r)).unwrap();
    assert_eq!((stats.rejected, stats.accepted), (0, 4));
    let mut session = Session::new(&d, &opt).unwrap();
    let first = inventory(&session.current().report);
    assert_eq!(session.current().report.day, 0.);
    for (n, expected) in rows.iter().enumerate() {
        let dt = d.tstep[n];
        let trial = session.evaluate(dt, &controls(n >= 2)).unwrap();
        let s = trial.step();
        let old = session.current();
        near(s.dt, dt);
        near(s.report.day, old.report.day + dt);
        assert_eq!((s.stats.accepted, s.stats.rejected), (1, 0));
        assert!(s.stats.max_cnv <= opt.cnv && s.stats.max_balance <= opt.balance);
        check_connections(&d, s, old);
        compare_report(&s.report, expected);
        let end = inventory(&s.report);
        for c in 0..3 {
            near(s.inventory[c], end[c]);
            let delta =
                end[c] - old.inventory[c] + dt * (s.report.production[c] - s.report.injection[c]);
            let cumulative = end[c] - first[c] + s.report.produced[c] - s.report.injected[c];
            let scale = first[c].max(1.);
            for e in [delta, cumulative, s.step_error[c], s.balance_error[c]] {
                assert!(e.abs() < 1e-9 * scale, "step {n} component {c}: {e}");
            }
            near(s.step_error[c], delta);
            near(s.balance_error[c], cumulative);
        }
        compare_report(&session.accept(trial).unwrap().report, expected);
    }
}

#[test]
fn commit_uses_the_selected_trial_and_disallows_stale_or_foreign_history() {
    let d = read_deck(CASE).unwrap();
    let opt = options();
    let mut a = Session::new(&d, &opt).unwrap();
    let mut b = Session::new(&d, &opt).unwrap();
    let first = a.evaluate(0.25, &controls(false)).unwrap();
    let other = a.evaluate(0.5, &controls(true)).unwrap();
    let foreign = b.evaluate(0.25, &controls(false)).unwrap();
    assert!(a.accept(foreign).is_err());
    assert_eq!(a.current().report.day, 0.);
    assert_eq!(a.current().report.produced, [0.; 3]);
    let reference = b.evaluate(0.25, &controls(false)).unwrap();
    compare_report(
        &a.accept(first).unwrap().report,
        &b.accept(reference).unwrap().report,
    );
    assert!(a.accept(other).is_err());
    compare_report(&a.current().report, &b.current().report);
    // Trial history must not leak into the next time level's wellbore head.
    drop(a.evaluate(0.25, &controls(true)).unwrap());
    let x = a.evaluate(0.25, &controls(false)).unwrap();
    let y = b.evaluate(0.25, &controls(false)).unwrap();
    compare_report(&x.step().report, &y.step().report);
    check_connections(&d, x.step(), a.current());
}

#[test]
fn rate_bounds_close_only_reverse_perforations_then_shut_and_restart() {
    let d = read_deck(CASE).unwrap();
    let opt = options();
    let mut sim = Session::new(&d, &opt).unwrap();
    let limits = [
        ("P1", rate(500., 2996.)),
        ("P2", Control::Shut),
        ("IW", rate(500., 2996.5)),
        ("IG", Control::Shut),
    ];
    let trial = sim.evaluate(0.001, &limits).unwrap();
    let s = sim.accept(trial).unwrap();
    let p = well(s, "P1");
    let i = well(s, "IW");
    near(p.bhp, 2996.);
    near(i.bhp, 2996.5);
    assert_eq!(p.completions[0].rate, [0.; 3]);
    assert!(p.completions[1].rate[0] > 0.);
    assert!(i.completions[0].rate[1] > 0.);
    assert_eq!(i.completions[1].rate, [0.; 3]);
    for name in ["P2", "IG"] {
        assert_eq!(well(s, name).rate, [0.; 3]);
    }
    let produced = s.report.produced;
    let injected = s.report.injected;
    let off = ["P1", "P2", "IW", "IG"].map(|id| (id, Control::Shut));
    let shut = sim.evaluate(0.25, &off).unwrap();
    let s = sim.accept(shut).unwrap();
    assert_eq!(s.report.produced, produced);
    assert_eq!(s.report.injected, injected);
    for w in &s.wells {
        assert_eq!(w.volume, [0.; 3]);
        assert!(w.completions.iter().all(|c| c.rate == [0.; 3]));
    }
    let on = sim.evaluate(0.25, &controls(false)).unwrap();
    let s = sim.accept(on).unwrap();
    near(well(s, "P2").rate[0], 100.);
    near(well(s, "IG").rate[2], 40.);
    near(well(s, "IW").rate[1], 130.);
}

#[test]
fn solution_gas_moves_with_oil_and_injected_gas_is_not_production() {
    let d = read_deck("tests/small.DATA").unwrap();
    let opt = Options {
        blocks: vec![1, 3],
        ..options()
    };
    let mut sim = Session::new(&d, &opt).unwrap();
    let trial = sim
        .evaluate(0.1, &[("P1", rate(400., 500.)), ("I1", rate(800., 4000.))])
        .unwrap();
    let s = sim.accept(trial).unwrap();
    let (_, _, _, sg, rs, _) = s.report.blocks[1];
    assert_eq!(sg, 0.);
    assert!(rs > 0.);
    near(well(s, "P1").rate[2], 400. * rs);
    near(s.report.produced[2], 40. * rs);
    near(s.report.injected[2], 80.);
    assert_eq!(well(s, "I1").rate[0], 0.);
}

#[test]
fn failed_nonlinear_solve_cannot_install_a_partial_step() {
    let mut d = read_deck("tests/small.DATA").unwrap();
    d.tuning = Some(Tuning {
        max_newton: 1,
        ..Tuning::default()
    });
    let opt = Options {
        blocks: vec![1, 2, 3],
        ..options()
    };
    let check_rollback = |mut sim: Session<'_>| {
        let zero = sim.current().report.clone();
        let hard = [("P1", rate(400., 500.)), ("I1", rate(800., 4000.))];
        assert!(sim.evaluate(1., &hard).is_err());
        compare_report(&sim.current().report, &zero);
        let trial = sim
            .evaluate(1., &[("P1", Control::Shut), ("I1", Control::Shut)])
            .unwrap();
        let result = sim.accept(trial).unwrap();
        assert_eq!(result.report.day, 1.);
        assert_eq!(result.report.blocks, zero.blocks);
        assert_eq!(result.stats.newton, 0);
        assert_eq!(result.report.produced, [0.; 3]);
        assert_eq!(result.report.injected, [0.; 3]);
    };
    check_rollback(Session::new(&d, &opt).unwrap());
    #[cfg(feature = "cuda")]
    check_rollback(Session::new_cuda(&d, &opt, Preconditioner::Auto).unwrap());
}

#[test]
fn invalid_intervals_controls_and_output_blocks_fail_before_commit() {
    let d = read_deck(CASE).unwrap();
    let mut opt = options();
    opt.max_dt = 0.5;
    let mut sim = Session::new(&d, &opt).unwrap();
    let initial = sim.current().report.clone();
    for dt in [0., -1., f64::NAN, f64::INFINITY, 0.51] {
        assert!(sim.evaluate(dt, &controls(false)).is_err());
    }
    assert!(sim.evaluate(0.25, &controls(false)[..3]).is_err());
    for name in ["IG", "UNKNOWN"] {
        let mut invalid = controls(false);
        invalid[1].0 = name;
        assert!(sim.evaluate(0.25, &invalid).is_err());
    }
    for bad in [
        Control::Bhp(0.),
        Control::Bhp(f64::NAN),
        Control::Bhp(f64::INFINITY),
        rate(-1., 3000.),
        rate(f64::INFINITY, 3000.),
        rate(5., -1.),
        rate(5., f64::NAN),
    ] {
        let mut invalid = controls(false);
        invalid[1].1 = bad;
        assert!(sim.evaluate(0.25, &invalid).is_err());
    }
    compare_report(&sim.current().report, &initial);
    assert!(sim.evaluate(0.25, &controls(false)).is_ok());
    let out_of_range = Options {
        blocks: vec![0, 9],
        ..options()
    };
    assert!(Session::new(&d, &out_of_range).is_err());
}

#[test]
fn explicit_surface_rate_replaces_deck_reservoir_voidage_control() {
    let d = read_deck("tests/water.DATA").unwrap();
    assert!(d.wells[1].resv && d.pvtw[1] != 1.);
    let opt = options();
    let mut sim = Session::new(&d, &opt).unwrap();
    let targets = [("P1", Control::Bhp(2000.)), ("I1", rate(200., 4500.))];
    assert!(sim.evaluate(0.11, &targets).is_err()); // deck TUNING caps dt at 0.1 d
    let t = sim.evaluate(0.1, &targets).unwrap();
    let s = sim.accept(t).unwrap();
    near(well(s, "I1").rate[1], 200.);
    near(s.report.injected[1], 20.);
    assert_eq!(s.report.injected[2], 0.);
}

#[cfg(feature = "cuda")]
#[test]
fn cuda_trials_restore_selected_cells_well_heads_and_component_ledgers() {
    let d = read_deck(CASE).unwrap();
    let opt = options();
    let mut cpu = Session::new(&d, &opt).unwrap();
    let mut gpu = Session::new_cuda(&d, &opt, Preconditioner::Auto).unwrap();
    for (n, &dt) in d.tstep.iter().enumerate() {
        let mut active = controls(n >= 2);
        if n == 3 {
            active[2].1 = Control::Bhp(3050.); // IW now pressure-controlled
        }
        let host = cpu.evaluate(dt, &active).unwrap();
        let selected = gpu.evaluate(dt, &active).unwrap();
        let newer = gpu.evaluate(dt, &controls(n < 2)).unwrap();
        let repeat = gpu.evaluate(dt, &active).unwrap();
        compare_report(&selected.step().report, &repeat.step().report);
        drop(repeat);
        // Ensure device memory holds a different candidate at commit.
        let off = ["P1", "P2", "IW", "IG"].map(|id| (id, Control::Shut));
        drop(gpu.evaluate(dt, &off).unwrap());
        compare_report(&gpu.current().report, &cpu.current().report);
        check_connections(&d, selected.step(), gpu.current());
        let a = cpu.accept(host).unwrap();
        let b = gpu.accept(selected).unwrap();
        compare_report(&b.report, &a.report);
        for c in 0..3 {
            near(b.inventory[c], a.inventory[c]);
            assert!(b.balance_error[c].abs() < 1e-9 * a.inventory[c]);
            assert!(b.step_error[c].abs() < 1e-9 * a.inventory[c]);
        }
        for expected in &a.wells {
            let w = well(b, &expected.name);
            near(w.bhp, expected.bhp);
            for c in 0..3 {
                near(w.rate[c], expected.rate[c]);
                near(w.volume[c], expected.volume[c]);
            }
            for (p, q) in w.completions.iter().zip(&expected.completions) {
                near(p.head, q.head);
                for c in 0..3 {
                    near(p.rate[c], q.rate[c]);
                    near(p.volume[c], q.volume[c]);
                }
            }
        }
        near(well(b, "IG").rate[2], if n < 2 { 40. } else { 20. });
        if n == 3 {
            near(well(b, "IW").bhp, 3050.);
            assert!(well(b, "IW").rate[1] > 0.);
        } else {
            near(well(b, "IW").rate[1], if n < 2 { 130. } else { 90. });
        }
        assert!(gpu.accept(newer).is_err());
        compare_report(&gpu.current().report, &a.report);
    }
}

#[test]
fn calculated_connection_factors_respect_each_layers_permeability() {
    let mut deck = read_deck(CASE).unwrap();
    let spec = deck.wells.iter_mut().find(|w| w.name == "P1").unwrap();
    spec.wi = 0.;
    let mut session = Session::new(&deck, &options()).unwrap();
    let trial = session.evaluate(0.25, &controls(false)).unwrap();
    let perfs = &well(trial.step(), "P1").completions;
    // Equal square blocks, skin and thickness. Isotropic horizontal
    // permeability is 150 mD above and 80 mD below.
    near(perfs[0].wi / perfs[1].wi, 150. / 80.);
    assert!(perfs.iter().all(|p| p.rate[0] > 0.));
}
