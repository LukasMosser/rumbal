//! Host representation of the fluid tables and cell state in cuda/fluid.cuh.
use crate::{
    deck::Deck,
    fluid::{self, Fluid, Hydrocarbon, Table},
};

#[repr(C)]
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct State {
    pub(crate) p: f64,
    pub(crate) sw: f64,
    pub(crate) x: f64,
    pub(crate) phase: i32,
    pub(crate) pad: i32,
}

impl From<fluid::State> for State {
    fn from(s: fluid::State) -> Self {
        Self {
            p: s.p,
            sw: s.sw,
            x: s.x,
            phase: match s.phase {
                Hydrocarbon::Oil => 0,
                Hydrocarbon::Both => 1,
                Hydrocarbon::Gas => 2,
            },
            pad: 0,
        }
    }
}

// A table starts with its row count, then (argument, values...) in row order.
// Offsets count f64 elements from the start of the buffer.
pub(crate) fn table<const N: usize>(buf: &mut Vec<f64>, t: &Table<N>) -> f64 {
    let offset = buf.len();
    buf.push(t.0.len() as f64);
    for &(x, v) in &t.0 {
        buf.push(x);
        buf.extend(v);
    }
    offset as f64
}

fn branches<T>(buf: &mut Vec<f64>, rows: &[T], data: impl Fn(&T) -> (f64, f64, &Table<2>)) -> f64 {
    let offset = buf.len();
    buf.push(rows.len() as f64);
    buf.resize(buf.len() + rows.len() * 3, 0.);
    for (i, r) in rows.iter().enumerate() {
        let (p, ratio, t) = data(r);
        let subtable = table(buf, t);
        let j = offset + 1 + i * 3;
        buf[j..j + 3].copy_from_slice(&[p, ratio, subtable]);
    }
    offset as f64
}

pub(crate) fn pack(d: &Deck) -> Vec<f64> {
    // Reuse CPU table construction, including inherited undersaturated data.
    pack_fluid(&Fluid::new(d))
}

pub(crate) fn pack_fluid(f: &Fluid) -> Vec<f64> {
    // Device interpolation always reads two adjacent rows. Preserve that
    // invariant even for a Deck assembled by hand outside the deck parser.
    assert!(f.ow.0.len() >= 2 && f.go.0.len() >= 2);
    assert!(if f.live() {
        f.oil.len() >= 2
    } else {
        f.dead.0.len() >= 2
    });
    assert!(if f.wet() {
        f.wet.len() >= 2
    } else {
        f.gas.0.len() >= 2
    });
    let [pr, bw, cw, mu, cv] = f.water;
    let mut buf = f.rho.to_vec();
    buf.extend(f.rock);
    buf.extend([pr, 1. / bw, cw, 1. / (bw * mu), cw - cv, f.swc]);
    // Header order matches the Slot enum in cuda/fluid.cuh.
    buf.resize(17, 0.);
    buf[11] = table(&mut buf, &f.ow);
    buf[12] = table(&mut buf, &f.go);
    buf[13] = table(&mut buf, &f.dead);
    buf[14] = table(&mut buf, &f.gas);
    buf[15] = branches(&mut buf, &f.oil, |r| (r.pb, r.rs, &r.pvt));
    buf[16] = branches(&mut buf, &f.wet, |r| (r.p, r.rv, &r.pvt));
    buf
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::{
        deck::read_deck,
        fluid::{c, State as CpuState},
        linear::V,
    };
    use std::{fmt::Write, fs, process::Command};

    // Compile the same CUDA header as ordinary C++17 for CPU-only CI.
    const PROBE: &str = r#"
#define __host__
#define __device__
#include "fluid.cuh"
#include <iostream>
#include <vector>
using namespace bo;
int main() {
    std::cout.precision(17);
    int n, count;
    while (std::cin >> n >> count) {
        std::vector<double> data(n);
        for (auto &v : data) std::cin >> v;
        Fluid f{data.data()};
        for (int i = 0; i < count; ++i) {
            State s{};
            V dx{};
            double limit;
            if (!(std::cin >> s.p >> s.sw >> s.x >> s.phase >> limit >> dx.x >> dx.y >> dx.z))
                return 1;
            Props a = f.evaluate(s, limit);
            auto emit = [](D x) {
                std::cout << x.v << ' ' << x.d[0] << ' ' << x.d[1] << ' ' << x.d[2] << ' ';
            };
            for (const D *field : {a.pressure, a.rho, a.b, a.mob, a.mass})
                for (int j = 0; j < 3; ++j) emit(field[j]);
            emit(a.rs);
            emit(a.rv);
            std::cout << f.mixture_density({7., 3., 22.}, s.p) << ' ' << f.water_b(s.p) << ' ';
            State r = f.update(s, dx, 0.5, limit);
            std::cout << r.p << ' ' << r.sw << ' ' << r.x << ' ' << r.phase << '\n';
        }
    }
}
"#;

    fn cases(d: &Deck, input: &mut String, reference: &mut Vec<Vec<f64>>) {
        use Hydrocarbon::*;
        let f = Fluid::new(d);
        let i = d.actnum.iter().position(|&x| x == 1.).unwrap();
        let p = f.initial(d, i, d.tops[i] + 0.5 * d.dz[i]).p * 0.987;
        let rs = f.sat_rs(c(p)).0;
        let rv = f.sat_rv(c(p)).0;
        let limit = rs * 0.75;
        let full = 1e30;
        // Input, correction, solution ratio limit, expected updated state.
        let state = |phase, sw, x| CpuState { p, sw, x, phase };
        let mut cases = vec![
            (
                state(Both, 0.27, 0.18),
                [0., 0.1, -0.02],
                limit,
                state(Both, 0.22, 0.19),
            ),
            (
                state(Both, f.swc, 0.),
                [0.; 3],
                full,
                state(Both, f.swc, 0.),
            ),
            (
                state(Both, 0.30, 0.01),
                [0., 0., 0.1],
                limit,
                if f.live() {
                    state(Oil, 0.30, limit)
                } else {
                    state(Both, 0.30, 0.)
                },
            ),
            (
                state(Both, 0.31, 0.38),
                [0., 0.6, 0.4],
                full,
                state(Both, 0.19, 0.30),
            ),
            (
                state(Both, 0.1, 0.2),
                [2. * p, 0., 0.],
                full,
                CpuState {
                    p: p / 2.,
                    ..state(Both, 0.1, 0.2)
                },
            ),
        ];
        if f.live() {
            cases.push((
                state(Oil, 0.2, rs * 0.5),
                [0., 0., -2. * rs - 1.],
                full,
                state(Both, 0.2, 0.),
            ));
        }
        if f.wet() {
            cases.push((
                state(Gas, 0.26, rv * 0.72),
                [0., 0., -2. * rv - 1.],
                full,
                state(Both, 0.26, 0.74),
            ));
            cases.push((
                state(Both, 0.22, 0.75),
                [0., 0., -0.1],
                full,
                state(Gas, 0.22, rv),
            ));
        }
        let data = pack(d);
        writeln!(input, "{} {}", data.len(), cases.len()).unwrap();
        for v in data {
            write!(input, "{v} ").unwrap();
        }
        for (s, [a, b, h], limit, expected) in cases {
            let props = f.eval(s, limit);
            let s = State::from(s);
            writeln!(
                input,
                "{} {} {} {} {limit} {a} {b} {h}",
                s.p, s.sw, s.x, s.phase
            )
            .unwrap();
            let mut row = vec![];
            for fluid::D(value, V(grad)) in
                [props.pressure, props.rho, props.b, props.mob, props.mass]
                    .into_iter()
                    .flatten()
                    .chain([props.rs, props.rv])
            {
                row.push(value);
                row.extend(grad);
            }
            let r = State::from(expected);
            row.extend([
                f.mixture_density(V([7., 3., 22.]), p),
                f.water_pvt(c(p))[0].0,
                r.p,
                r.sw,
                r.x,
                f64::from(r.phase),
            ]);
            reference.push(row);
        }
    }

    fn compare(decks: &[Deck]) {
        assert_eq!(std::mem::size_of::<State>(), 32);
        let (mut input, mut reference) = (String::new(), vec![]);
        for d in decks {
            cases(d, &mut input, &mut reference);
        }
        compare_header(PROBE, input, reference);
    }

    pub(crate) fn compare_header(probe: &str, input: String, reference: Vec<Vec<f64>>) {
        let compiler = std::env::var_os("CXX").unwrap_or_else(|| "c++".into());
        let dir = std::env::temp_dir().join(format!(
            "darcy-fluid-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        fs::create_dir(&dir).unwrap();
        let source = dir.join("probe.cpp");
        let bin = dir.join("probe");
        let data = dir.join("input");
        fs::write(&source, probe).unwrap();
        let build = Command::new(compiler)
            .args(["-std=c++17", "-ffp-contract=off", "-Icuda"])
            .arg(&source)
            .arg("-o")
            .arg(&bin)
            .status();
        fs::remove_file(source).unwrap();
        if matches!(&build,Err(e) if e.kind() == std::io::ErrorKind::NotFound) {
            fs::remove_dir(dir).unwrap();
            eprintln!("No C++ compiler available, skipping device header comparison");
            return;
        }
        assert!(build.unwrap().success());
        fs::write(&data, input).unwrap();
        let output = Command::new(&bin)
            .stdin(fs::File::open(&data).unwrap())
            .output()
            .unwrap();
        fs::remove_file(data).unwrap();
        fs::remove_file(bin).unwrap();
        fs::remove_dir(dir).unwrap();
        assert!(output.status.success());
        let values = String::from_utf8(output.stdout).unwrap();
        assert_eq!(values.lines().count(), reference.len());
        for (i, (line, row)) in values.lines().zip(reference).enumerate() {
            assert_eq!(line.split_whitespace().count(), row.len());
            for (j, (x, y)) in line.split_whitespace().zip(row).enumerate() {
                let x = x.parse::<f64>().unwrap();
                assert!(
                    (x - y).abs() < 1e-10 * (1. + y.abs()),
                    "case {i}, column {j}, header {x}, reference {y}"
                );
            }
        }
    }

    #[test]
    fn header_matches_properties_derivatives_and_switches() {
        let d = read_deck("tests/small.DATA").unwrap();
        let mut wet = d.clone();
        wet.pvtg = vec![
            vec![1000., 0.02, 3., 0.015],
            vec![4000., 0.10, 0.8, 0.03, 0., 0.72, 0.02],
        ];
        wet.pvdg.clear();
        wet.swof[0][3] = 4.;
        let mut dead = d.clone();
        dead.pvto.clear();
        dead.pvdo = vec![vec![500., 1.1, 2.], vec![5000., 1., 3.]];
        compare(&[d, wet, dead]);
    }

    #[test]
    #[ignore = "fetch OPM inputs with python3 bench/fetch.py"]
    fn header_matches_opm_fluids() {
        compare(&[
            read_deck(".data/spe1/SPE1CASE1.DATA").unwrap(),
            read_deck(".data/spe3/SPE3CASE1.DATA").unwrap(),
            read_deck(".data/spe9/SPE9.DATA").unwrap(),
            read_deck(".data/spe10/SPE10-MOD01-01.DATA").unwrap(),
        ]);
    }
}
