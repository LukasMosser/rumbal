use super::*;
use crate::corner::equil::{initialize, tests::layers};

pub(super) fn fixture() -> Input {
    let mut d = layers();
    let row = |s: &str| s.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
    for (key, value) in [
        ("SCALECRS", "YES"),
        ("SATOPTS", "HYSTER"),
        ("EHYSTR", "0.1 0 0.1 * KR"),
    ] {
        d.keywords.insert(key.into(), vec![row(value)]);
    }
    for (key, x) in [
        ("IMBNUM", 1.),
        ("SWCR", 0.18),
        ("SOWCR", 0.13),
        ("SGCR", 0.03),
        ("SOGCR", 0.07),
        ("ISWL", 0.1),
        ("ISWCR", 0.18),
        ("ISOWCR", 0.13),
        ("ISGCR", 0.22),
        ("ISOGCR", 0.07),
    ] {
        d.arrays.insert(key.into(), vec![x; 4]);
    }
    let rows = d.keywords.get_mut("PVTO").unwrap();
    rows[0] = row("0 10 1 2 210 .97 1.8");
    rows[1] = row("100 110 1.15 2.8 210 1.12 2.6");
    let rows = d.keywords.get_mut("PVTG").unwrap();
    rows[0] = row("10 .001 .01 .02 0 .009 .019");
    rows[1] = row("110 .0015 .008 .03 0 .0078 .029");
    d.keywords.get_mut("PVTW").unwrap()[0] = row("50 1 5e-5 1 3e-5");
    d.keywords.get_mut("ROCK").unwrap()[0] = row("50 6e-5");
    d
}

fn setup() -> (Grid, Vec<Initial>, Properties) {
    let d = fixture();
    let grid = Grid::build(&d).unwrap();
    let a = initialize(&d, &grid).unwrap();
    let props = Properties::new(&d, &grid, &a, [0.5, 0.]).unwrap();
    (grid, a, props)
}

#[test]
fn initial_pressure_and_component_volumes_survive_primary_conversion() {
    let (grid, a, props) = setup();
    for (i, init) in a.iter().enumerate() {
        let s = primary(init);
        let values = props.eval(i, s);
        let pv = grid.cells[i].pv;
        assert!((pv * props.pv_mult(i, s.p) - init.pore_volume).abs() < 1e-10);
        assert!((values.pressure[1].0 - init.water_pressure).abs() < 1e-10);
        let mass = [
            init.oil + init.vaporized_oil,
            init.water,
            init.free_gas + init.dissolved_gas,
        ];
        for (m, expected) in values.mass.into_iter().zip(mass) {
            assert!((pv * m.0 - expected).abs() < 1e-10);
        }
    }
    let water = primary(&a[2]);
    assert_eq!(water.phase, Hydrocarbon::Both);
    assert!(props.eval(2, water).mass[2].1 .0[2] > 0.);
}

fn fields(v: Props) -> impl Iterator<Item = D> {
    v.pressure
        .into_iter()
        .chain(v.rho)
        .chain(v.b)
        .chain(v.mob)
        .chain([v.rs, v.rv])
        .chain(v.mass)
}

#[test]
fn metric_jacobians_match_finite_differences_in_all_phase_states() {
    let (_, _, props) = setup();
    for (phase, x) in [
        (Hydrocarbon::Both, 0.18),
        (Hydrocarbon::Oil, 12.),
        (Hydrocarbon::Gas, 0.0008),
    ] {
        let s = State {
            p: 61.,
            sw: 0.285,
            x,
            phase,
        };
        let dx = if phase == Hydrocarbon::Gas {
            1e-8
        } else {
            1e-6
        };
        for (col, eps) in [1e-4, 1e-6, dx].into_iter().enumerate() {
            let offset = |h| {
                let mut trial = s;
                *[&mut trial.p, &mut trial.sw, &mut trial.x][col] += h;
                fields(props.eval(1, trial))
            };
            for (k, (exact, (hi, lo))) in offset(0.).zip(offset(eps).zip(offset(-eps))).enumerate()
            {
                let fd = (hi.0 - lo.0) / (2. * eps);
                let derivative = exact.1 .0[col];
                assert!(
                    (derivative - fd).abs() <= 1e-5 * fd.abs().max(1.),
                    "{phase:?} field {k}, column {col}: AD {derivative}, finite difference {fd}"
                );
            }
        }
    }
}

#[test]
fn only_accepted_saturations_change_scanning_curves_and_vappars() {
    let (_, _, mut props) = setup();
    let a = State {
        p: 55.,
        sw: 0.26,
        x: 0.20,
        phase: Hydrocarbon::Both,
    };
    let b = State { x: 0.32, ..a };
    let dry = props.eval(1, a);
    let turn = props.eval(1, b);
    assert_eq!(props.eval(1, a).mob[2].0, dry.mob[2].0);
    props.accept(1, b);
    assert_eq!(props.eval(1, b).mob[2].0, turn.mob[2].0);
    assert!(props.eval(1, a).mob[2].0 < dry.mob[2].0);
    let before = props.rv_sat(1, a.p, 0.6);
    let oil = State {
        sw: 0.20,
        x: 12.,
        phase: Hydrocarbon::Oil,
        ..a
    };
    props.eval(1, oil);
    assert_eq!(props.rv_sat(1, a.p, 0.6), before);
    props.accept(1, oil);
    let expected = props.pvt(1).sat_rv(c(a.p)).0 * (0.6_f64 / 0.8).sqrt();
    assert!((props.rv_sat(1, a.p, 0.6) - expected).abs() < 1e-12);
    assert!(props.rv_sat(1, a.p, 0.6) < before);
}

#[test]
fn incompatible_hysteresis_or_inverted_endpoints_are_rejected() {
    let (grid, a, _) = setup();
    let build = |d: &Input| Properties::new(d, &grid, &a, [0.; 2]);
    let mut d = fixture();
    d.keywords.get_mut("EHYSTR").unwrap()[0][1] = "2".into();
    assert!(build(&d).is_err());
    d.keywords.remove("SATOPTS");
    d.keywords.remove("EHYSTR");
    d.arrays.remove("IMBNUM");
    assert!(build(&d).is_ok());
    d.arrays.get_mut("SWCR").unwrap()[0] = 0.99;
    assert!(build(&d).is_err());
}
