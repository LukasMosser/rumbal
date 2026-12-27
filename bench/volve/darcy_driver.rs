//! CPU adapter for a reduced FIELD deck with explicit graph transmissibilities
//! and prescribed net component withdrawals. No Rumbal states enter this driver.
//! Compile directly with rustc --edition=2021 -O against the verified pin.
#![allow(dead_code)]
#[path = "../../native/vendor/darcy/src"]
mod pinned {
    pub mod amg;
    pub mod deck;
    pub mod fluid;
    pub mod linear;
    pub mod well;
}
pub use model::{Options, Report, Stats};
use pinned::*;

mod model {
    // Keep the adapter in the same module so that it can supply fixed source
    // terms to the private CPU Model without patching the vendored solver.
    include!("../../native/vendor/darcy/src/model.rs");

    fn values(record: &str) -> Result<Vec<f64>, String> {
        record.split_whitespace().map(crate::deck::num).collect()
    }

    fn emit(m: &mut Model, number: usize, days: f64, iterations: usize, restart: bool) {
        println!("STEP {number} {days} {iterations} {}", u8::from(restart));
        for (s, (state, props)) in m.state.iter().zip(&m.props).enumerate() {
            let [o, w, g] = props.mass.map(|q| q.0 * m.pv[s]);
            println!(
                "CELL {} {} {} {} {o} {w} {g}",
                state.p,
                state.sw,
                state.sg(),
                props.rs.0
            );
        }
        // Probe each face individually with Darcy's own upwinding. The next
        // assembly overwrites the scratch Jacobian and RHS before solving.
        if number > 0 {
            for face in &m.faces {
                m.sys.rhs[face.i] = V::default();
                fluxes::<false>(std::slice::from_ref(face), &m.props, &mut m.sys, false);
                let [o, w, g] = m.sys.rhs[face.i].0;
                println!("FACE {o} {w} {g}");
            }
        }
    }

    pub fn replay(deck: &Deck, text: &str) -> Result<(), String> {
        let mut m = Model::new(deck)?;
        let n = m.pv.len();
        if !deck.wells.is_empty()
            || !deck.controls.is_empty()
            || !m.fluid.live()
            || m.fluid.wet()
            || deck.nx != n
            || deck.ny != 1
            || deck.nz != 1
        {
            return Err("Expected a live-oil Volve graph deck without implicit wells".into());
        }
        m.volume = m.pv.iter().sum();
        m.faces.clear();
        let mut graph = vec![vec![]; n];
        for row in text
            .lines()
            .filter_map(|s| s.strip_prefix("-- VOLVE_FACE "))
        {
            let [a, b, trans] = values(row)?[..] else {
                return Err("Invalid VOLVE_FACE".into());
            };
            if a.fract() != 0.
                || b.fract() != 0.
                || a.min(b) < 1.
                || a.max(b) > n as f64
                || a == b
                || trans < 0.
            {
                return Err("Invalid Volve face".into());
            }
            let (i, j) = (a as usize - 1, b as usize - 1);
            graph[i].push(j);
            graph[j].push(i);
            m.faces.push(Face {
                i,
                j,
                ij: 0,
                ji: 0,
                trans,
                gravity: 0.,
                threshold: 0.,
            });
        }
        m.sys = System::new(graph);
        m.sys.enable_pressure();
        for f in &mut m.faces {
            f.ij = m.sys.index(f.i, f.j);
            f.ji = m.sys.index(f.j, f.i);
        }
        let opt = Options {
            cnv: 1e-15,
            balance: 1e-15,
            linear_tolerance: 1e-11,
            ..Options::default()
        };
        let mut rows = text.lines().filter_map(|s| s.strip_prefix("-- VOLVE_NET "));
        let mut days = 0.;
        emit(&mut m, 0, days, 0, false);
        for (step, &dt) in deck.tstep.iter().enumerate() {
            m.begin_step()?;
            let q = values(rows.next().ok_or("Missing VOLVE_NET")?)?;
            if q.len() != 3 * n {
                return Err("Wrong number of prescribed transfers".into());
            }
            for (i, r) in q.chunks_exact(3).enumerate() {
                // Shift the per-PV storage on the old side by the prescribed
                // volume. This gives the exact constant source in the residual
                // with zero derivative, including at phase changes.
                m.initial[i] = m.initial[i] - V([r[0], r[1], r[2]]) * (1. / m.pv[i]);
                // Dissolved gas ratio is indeterminate at zero oil volume.
                // Use Darcy's free-gas coordinate with Sg=0 at this boundary.
                if m.state[i].sw == 1. {
                    m.state[i].phase = Hydrocarbon::Both;
                    m.state[i].x = 0.;
                }
            }
            let before = m.stats.newton;
            let retry = m.step(dt, &opt).is_none();
            if retry {
                // A trial at Sw=1 can have a singular Rs column even when the
                // accepted states on both sides contain oil. Change coordinates
                // at this trial only and resume the *same* implicit equation.
                let mut switched = false;
                for s in &mut m.state {
                    if s.sw == 1. && s.phase == Hydrocarbon::Oil {
                        s.phase = Hydrocarbon::Both;
                        s.x = 0.;
                        switched = true;
                    }
                }
                if !switched || m.step(dt, &opt).is_none() {
                    return Err(format!(
                        "Darcy failed at step {}, day {}",
                        step + 1,
                        days + dt
                    ));
                }
            }
            let newton = m.stats.newton - before;
            days += dt;
            emit(&mut m, step + 1, days, newton, retry);
        }
        if rows.next().is_some() {
            return Err("Extra VOLVE_NET".into());
        }
        println!(
            "END {} {} {}",
            m.stats.accepted, m.stats.max_cnv, m.stats.max_balance
        );
        Ok(())
    }
}
fn main() -> Result<(), String> {
    let path = std::env::args().nth(1).ok_or("Expected Volve.DATA")?;
    let deck = deck::read_deck(&path)?;
    model::replay(
        &deck,
        &std::fs::read_to_string(path).map_err(|e| e.to_string())?,
    )
}
