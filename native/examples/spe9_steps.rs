//! Replay a prefix of OPM Flow's accepted SPE9 intervals as exact Darcy trials.
//!
//! spe9_steps --backend cpu|cuda --steps dt_days.txt SPE9.DATA [--producer-crossflow] > darcy.jsonl
//! Each input line is a positive *duration* in days. Every JSONL row uses FIELD
//! units. Block tuples are [one-based global cell, pressure, Sw, Sg, Rs, Rv].
//! Component vectors are [oil, water, gas], positive in the well's direction.
//! Only a successful exit and the complete expected clock signify a valid run.
use darcy::{
    coupling::{Control, Session, Step},
    deck::{read_deck, Deck, DeckWell},
    Options,
};
use serde_json::json;
use std::{
    collections::BTreeMap,
    env, fs,
    io::{self, Write},
};

const USAGE: &str =
    "usage: spe9_steps --backend cpu|cuda --steps dt_days.txt SPE9.DATA [--producer-crossflow]";
const BLOCKS: usize = 24 * 25 * 15;
const DAY_EPS: f64 = 1e-9;
const CNV: f64 = 1e-9;
const MB: f64 = 1e-11;
const LINEAR: f64 = 1e-4;
const MAX_NEWTON: usize = 32;
const MAX_LINEAR: usize = 250;

fn near(what: &str, a: f64, b: f64, limit: f64) -> Result<(), String> {
    if !(a - b).abs().is_finite() || (a - b).abs() > limit {
        return Err(format!("{what}: {a} vs {b} (absolute limit {limit})"));
    }
    Ok(())
}

// Determine which report interval owns each step before emitting any data.
// A control change on a report date affects only the *following* interval.
fn intervals(text: &str, report_lengths: &[f64]) -> Result<Vec<(usize, f64)>, String> {
    let mut steps = Vec::new();
    let mut day = 0.;
    let mut report = 0;
    let mut end = report_lengths.first().copied().ok_or("empty schedule")?;
    for (n, line) in text.lines().enumerate() {
        let invalid = || format!("invalid interval {} at day {day}", n + 1);
        let dt: f64 = line.trim().parse().map_err(|_| invalid())?;
        let next = day + dt;
        if report >= report_lengths.len() || !next.is_finite() || next <= day {
            return Err(invalid());
        }
        if next > end + DAY_EPS {
            return Err(format!("interval {} crosses report day {end}", n + 1));
        }
        steps.push((report, dt));
        day = next;
        if (day - end).abs() <= DAY_EPS {
            report += 1;
            if let Some(length) = report_lengths.get(report) {
                end += length;
            }
        }
    }
    if steps.is_empty() {
        return Err("no intervals to replay".into());
    }
    Ok(steps)
}

fn check_deck(d: &Deck) -> Result<(), String> {
    if (d.nx, d.ny, d.nz) != (24, 25, 15)
        || d.tstep != [10.; 90]
        || !d.controls.keys().copied().eq([30, 36])
        || d.wells.len() != 26
        || d.wells.iter().filter(|w| w.injector).count() != 1
    {
        return Err("expected the original SPE9 grid, wells and 90 report intervals".into());
    }
    for (ws, oil_target) in [
        (&d.wells, 1500.),
        (&d.controls[&30], 100.),
        (&d.controls[&36], 1500.),
    ] {
        if ws.len() != d.wells.len() {
            return Err("changing well set".into());
        }
        for (base, w) in d.wells.iter().zip(ws) {
            if w.name != base.name
                || w.cells != base.cells
                || w.injector != base.injector
                || w.depth != 9110.
                || w.resv
                || if w.injector {
                    w.name != "INJE1"
                        || w.phase != "WATER"
                        || w.rate != 5000.
                        || w.bhp != 4000.
                        || w.cells != [6599, 7199, 7799, 8399, 8999]
                } else {
                    w.phase != "OIL"
                        || w.rate != oil_target
                        || w.bhp != 1000.
                        || w.cells.len() != 3
                        || !(600..1200).contains(&w.cells[0])
                        || w.cells.windows(2).any(|p| p[1] != p[0] + 600)
                }
            {
                return Err(format!(
                    "unexpected SPE9 geometry or control for {}",
                    w.name
                ));
            }
        }
    }
    Ok(())
}

fn audit(
    specs: &[DeckWell],
    old: &Step,
    step: &Step,
    initial: [f64; 3],
    dt: f64,
) -> Result<(), String> {
    let r = &step.report;
    near("day", r.day, old.report.day + dt, 0.)?;
    near("duration", step.dt, dt, 0.)?;
    if step.stats.accepted != 1 || step.stats.rejected != 0 || step.wells.len() != specs.len() {
        return Err("unexpected trial count or missing wells".into());
    }
    near("cnv", step.stats.max_cnv, 0., CNV)?;
    near("material balance", step.stats.max_balance, 0., MB)?;
    let mut field = [[0.; 3]; 2];
    for (w, spec) in step.wells.iter().zip(specs) {
        if w.name != spec.name
            || w.phase != spec.phase
            || w.injector != spec.injector
            || w.completions.len() != spec.cells.len()
        {
            return Err(format!("wrong well or completions at {}", spec.name));
        }
        let q = w.rate[usize::from(w.injector)];
        let margin = if w.injector {
            spec.bhp - w.bhp
        } else {
            w.bhp - spec.bhp
        };
        if !margin.is_finite()
            || margin < -1e-5
            || q < 0.
            || q > spec.rate + 1e-5
            || (margin > 1e-5 && (q - spec.rate).abs() > 1e-5)
        {
            return Err(format!(
                "{} control violation, rate {q} bhp {}",
                w.name, w.bhp
            ));
        }
        let mut sum = [0.; 3];
        for (perf, &cell) in w.completions.iter().zip(&spec.cells) {
            if perf.block != cell + 1 {
                return Err(format!("wrong completion in {}", w.name));
            }
            for (i, s) in sum.iter_mut().enumerate() {
                near("completion volume", perf.volume[i], perf.rate[i] * dt, 1e-7)?;
                *s += perf.rate[i];
            }
        }
        for (i, q) in sum.into_iter().enumerate() {
            near("well rate", w.rate[i], q, 1e-7)?;
            near("well volume", w.volume[i], q * dt, 1e-6)?;
            field[usize::from(w.injector)][i] += q;
        }
    }
    for (i, first) in initial.into_iter().enumerate() {
        let prod = field[0][i];
        let inj = field[1][i];
        near("production rate", r.production[i], prod, 1e-7)?;
        near("injection rate", r.injection[i], inj, 1e-7)?;
        near(
            "produced",
            r.produced[i],
            old.report.produced[i] + prod * dt,
            1e-6,
        )?;
        near(
            "injected",
            r.injected[i],
            old.report.injected[i] + inj * dt,
            1e-6,
        )?;
        let scale = (first + r.injected[i]).max(r.produced[i]).max(1.);
        let delta = step.inventory[i] - old.inventory[i] + dt * (prod - inj);
        let total = step.inventory[i] - first + r.produced[i] - r.injected[i];
        for (actual, expected) in [(step.step_error[i], delta), (step.balance_error[i], total)] {
            near("component ledger", actual, expected, 1e-12 * scale)?;
            near("scaled component imbalance", expected / scale, 0., 1e-8)?;
        }
    }
    Ok(())
}

fn write_row(
    out: &mut impl Write,
    backend: &str,
    producer_crossflow: bool,
    s: &Step,
) -> Result<(), String> {
    let r = &s.report;
    if r.blocks.len() != BLOCKS || s.inventory.iter().any(|x| !x.is_finite() || *x < 0.) {
        return Err("missing blocks or invalid component inventory".into());
    }
    for (i, &(g, p, sw, sg, rs, rv)) in r.blocks.iter().enumerate() {
        if g != i + 1
            || ![p, sw, sg, rs, rv].into_iter().all(f64::is_finite)
            || p <= 0.
            || sw < 0.
            || sg < 0.
            || sw + sg > 1. + 1e-12
            || rs < 0.
            || rv < 0.
        {
            return Err(format!("invalid cell state at block {g}, day {}", r.day));
        }
    }
    let mut wells = BTreeMap::new();
    for w in &s.wells {
        let perfs: Vec<_> = w.completions.iter().map(|p| json!({
            "block": p.block, "head": p.head, "wi": p.wi, "rate": p.rate, "volume": p.volume,
        })).collect();
        wells.insert(
            &w.name,
            json!({
                "injector":w.injector, "bhp":w.bhp, "rate":w.rate, "volume":w.volume,
                "completions":perfs,
            }),
        );
    }
    let row = json!({
        "backend":backend,"producer_crossflow":producer_crossflow,"day":r.day,"dt":s.dt,"blocks":r.blocks,"wells":wells,
        "inventory":s.inventory,"production":r.production,"injection":r.injection,
        "produced":r.produced,"injected":r.injected,"step_error":s.step_error,
        "balance_error":s.balance_error,"cnv":s.stats.max_cnv,"material_balance":s.stats.max_balance,
        "newton":s.stats.newton,"linear":s.stats.linear,
        "tolerances":{"cnv":CNV,"material_balance":MB,"linear":LINEAR,
                      "max_newton":MAX_NEWTON,"max_linear":MAX_LINEAR},
    });
    serde_json::to_writer(&mut *out, &row).map_err(|e| e.to_string())?;
    writeln!(out).map_err(|e| e.to_string())
}

fn main() -> Result<(), String> {
    let mut args: Vec<_> = env::args().skip(1).collect();
    let crossflow = args.last().is_some_and(|s| s == "--producer-crossflow");
    if crossflow {
        args.pop();
    }
    let [b, backend, t, file, path] = args.as_slice() else {
        return Err(USAGE.into());
    };
    if b != "--backend" || t != "--steps" {
        return Err(USAGE.into());
    }
    let mut deck = read_deck(path)?;
    check_deck(&deck)?;
    let clock = intervals(
        &fs::read_to_string(file).map_err(|e| e.to_string())?,
        &deck.tstep,
    )?;
    // Preserve all physical inputs and step lengths. Allow more iterations
    // than the adaptive deck, which could otherwise cut the day-300 step.
    let tuning = deck.tuning.as_mut().ok_or("missing SPE9 TUNING")?;
    tuning.max_newton = MAX_NEWTON;
    tuning.max_linear = MAX_LINEAR;
    let opt = Options {
        cnv: CNV,
        balance: MB,
        linear_tolerance: LINEAR,
        blocks: (1..=BLOCKS).collect(),
        ..Options::default()
    };
    let mut sim = match backend.as_str() {
        "cpu" => Session::new(&deck, &opt)?,
        #[cfg(feature = "cuda")]
        "cuda" => Session::new_cuda(&deck, &opt, darcy::blackoil::Preconditioner::Auto)?,
        #[cfg(not(feature = "cuda"))]
        "cuda" => return Err("CUDA unavailable, rebuild with --features cuda".into()),
        _ => return Err(USAGE.into()),
    };
    if crossflow {
        sim = sim.with_producer_crossflow()?;
    }
    let mut out = io::BufWriter::new(io::stdout().lock());
    let initial = sim.current().inventory;
    write_row(&mut out, backend, crossflow, sim.current())?;
    for (i, (report, dt)) in clock.into_iter().enumerate() {
        let specs = deck
            .controls
            .range(..=report)
            .next_back()
            .map_or(&deck.wells, |(_, ws)| ws);
        let controls: Vec<_> = specs
            .iter()
            .map(|w| {
                (
                    w.name.as_str(),
                    Control::Rate {
                        rate: w.rate,
                        bhp_limit: w.bhp,
                    },
                )
            })
            .collect();
        let trial = sim
            .evaluate(dt, &controls)
            .map_err(|e| format!("interval {}: {e}", i + 1))?;
        audit(specs, sim.current(), trial.step(), initial, dt).map_err(|e| {
            format!(
                "interval {} ending day {}: {e}",
                i + 1,
                trial.step().report.day
            )
        })?;
        write_row(&mut out, backend, crossflow, sim.accept(trial)?)?;
    }
    out.flush().map_err(|e| e.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn report_end_and_next_start_use_distinct_control_sets() {
        assert_eq!(
            intervals("4\n6\n10\n", &[10., 10.]).unwrap(),
            [(0, 4.), (0, 6.), (1, 10.)]
        );
        assert_eq!(intervals("2\n", &[10., 10.]).unwrap(), [(0, 2.)]);
    }

    #[test]
    fn reject_invalid_crossing_or_extra_steps() {
        for schedule in ["", "0", "-1", "NaN", "inf", "1 9", "4\n7", "10\n1"] {
            assert!(intervals(schedule, &[10.]).is_err(), "{schedule}");
        }
    }
}
