//! Compare native Darcy FIELD transactions against the first three OPM Flow
//! SPE1 Case 2 report dates. No external process or schedule replay.
use darcy::{
    coupling::{Control, Session, Step, WellFlow},
    deck::read_deck,
    Options,
};
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    path::{Path, PathBuf},
};

const BLOCKS: [usize; 9] = [1, 10, 100, 101, 110, 200, 201, 210, 300];
const PERIODS: [&[f64]; 3] = [&[1., 3., 9., 18.], &[28.], &[31.]];
const END: [f64; 3] = [31., 59., 90.];
type Row = BTreeMap<String, f64>;

// The saved Flow export has an unquoted header and numeric cells only.
fn reference(csv: &str) -> Result<Vec<Row>, String> {
    let mut lines = csv.lines();
    let names: Vec<_> = lines.next().ok_or("empty Flow CSV")?.split(',').collect();
    if names.contains(&"") || names.iter().collect::<BTreeSet<_>>().len() != names.len() {
        return Err("missing or duplicate Flow column".into());
    }
    let mut rows = vec![];
    for day in END {
        let fields: Vec<_> = lines.next().ok_or("missing Flow row")?.split(',').collect();
        if fields.len() != names.len() {
            return Err(format!("wrong Flow column count on day {day}"));
        }
        let mut row = Row::new();
        for (key, field) in names.iter().zip(fields) {
            let v: f64 = field.parse().map_err(|_| format!("invalid Flow {key}"))?;
            if !v.is_finite() {
                return Err(format!("nonfinite Flow {key}"));
            }
            row.insert(key.to_string(), v);
        }
        if row.get("day") != Some(&day) {
            return Err(format!("expected Flow day {day}"));
        }
        rows.push(row);
    }
    Ok(rows)
}

fn well<'a>(step: &'a Step, name: &str) -> Result<&'a WellFlow, String> {
    step.wells
        .iter()
        .find(|w| w.name == name)
        .ok_or_else(|| format!("missing well {name}"))
}

fn check(label: &str, x: f64, y: f64, tolerance: f64) -> Result<(), String> {
    if !(x.is_finite() && y.is_finite() && (x - y).abs() <= tolerance) {
        return Err(format!("{label}: {x} vs {y}, limit {tolerance}"));
    }
    Ok(())
}

// Check all six accepted intervals, including dates with no Flow sample.
fn audit(s: &Step, old: &Step, first: [f64; 3]) -> Result<f64, String> {
    let (r, prev) = (&s.report, &old.report);
    if s.stats.accepted != 1 || s.stats.rejected != 0 || s.wells.len() != 2 {
        return Err("unexpected Darcy step count or well count".into());
    }
    let p = well(s, "PROD")?;
    let i = well(s, "INJ")?;
    if p.bhp < 1000. || i.bhp > 9014. || p.injector || !i.injector {
        return Err("wrong well direction or BHP outside limit".into());
    }
    check("producer oil target", p.rate[0], 20000., 1e-5)?;
    check("injected gas target", i.rate[2], 100000., 1e-5)?;
    for (w, block, q, v, last) in [
        (p, 300, r.production, r.produced, prev.produced),
        (i, 1, r.injection, r.injected, prev.injected),
    ] {
        if w.completions.len() != 1 || w.completions[0].block != block {
            return Err(format!("wrong completion in {}", w.name));
        }
        let perf = &w.completions[0];
        for c in 0..3 {
            check("completion and well", perf.rate[c], w.rate[c], 1e-7)?;
            check("well and field", w.rate[c], q[c], 1e-7)?;
            check("completion transfer", perf.volume[c], q[c] * s.dt, 1e-6)?;
            check("well transfer", w.volume[c], v[c] - last[c], 1e-6)?;
        }
    }
    let mut worst = 0_f64;
    for (c, initial) in first.into_iter().enumerate() {
        let scale = (initial + r.injected[c]).max(r.produced[c]).max(1.);
        let step = s.inventory[c] - old.inventory[c] + p.volume[c] - i.volume[c];
        let total = s.inventory[c] - initial + r.produced[c] - r.injected[c];
        check("interval ledger", step, s.step_error[c], 1e-12 * scale)?;
        check(
            "cumulative ledger",
            total,
            s.balance_error[c],
            1e-12 * scale,
        )?;
        for residual in [step / scale, total / scale] {
            check("scaled component balance", residual, 0., 1e-8)?;
            worst = worst.max(residual.abs());
        }
    }
    Ok(worst)
}

fn compare(s: &Step, flow: &Row) -> Result<Value, String> {
    let r = &s.report;
    let p = well(s, "PROD")?;
    let i = well(s, "INJ")?;
    let mut pairs = BTreeMap::new();
    let mut pair = |key: &str, x: f64, abs: f64, rel: f64| -> Result<(), String> {
        let y = *flow.get(key).ok_or_else(|| format!("missing Flow {key}"))?;
        let limit = abs.max(rel * y.abs());
        check(key, x, y, limit)?;
        pairs.insert(
            key.to_owned(),
            json!({"darcy": x, "flow": y, "error": x-y, "limit": limit}),
        );
        Ok(())
    };
    pair("WBHP_INJ", i.bhp, 3., 0.)?;
    pair("WBHP_PROD", p.bhp, 3., 0.)?;
    for (c, code) in ["O", "W", "G"].iter().enumerate() {
        let gas = c == 2;
        let rate_floor = if c == 1 { 1e-3 } else { 1e-5 };
        let total_floor = if c == 1 { 0.1 } else { 1e-4 };
        let rate_tol = if gas { 0.001 } else { 0. };
        let total_tol = if gas { 0.002 } else { 0. };
        pair(&format!("W{code}PR_PROD"), p.rate[c], rate_floor, rate_tol)?;
        pair(&format!("W{code}IR_INJ"), i.rate[c], 1e-5, 0.)?;
        pair(&format!("F{code}PR"), r.production[c], rate_floor, rate_tol)?;
        // SPE1 Flow CSV includes WOIR_INJ but no field oil injection columns.
        if c == 0 {
            check("oil injection", r.injection[c], 0., 0.)?;
            check("oil injected", r.injected[c], 0., 0.)?;
        } else {
            pair(&format!("F{code}IR"), r.injection[c], 1e-5, 0.)?;
            pair(&format!("F{code}IT"), r.injected[c], 1e-4, 0.)?;
        }
        pair(&format!("F{code}PT"), r.produced[c], total_floor, total_tol)?;
    }
    if r.blocks.len() != BLOCKS.len() {
        return Err("wrong number of block samples".into());
    }
    for (&expected, &(block, pressure, _, sg, _, _)) in BLOCKS.iter().zip(&r.blocks) {
        if expected != block {
            return Err("unexpected block ID".into());
        }
        if block == 1 || block == 300 {
            pair(&format!("BPR_{block}"), pressure, 10., 0.)?;
        }
        pair(&format!("BGSAT_{block}"), sg, 0.002, 0.)?;
    }
    Ok(json!({"day": r.day, "pairs": pairs}))
}

fn verify(root: &Path) -> Result<Value, String> {
    let path = root.join(".data/spe1/SPE1CASE2.DATA");
    let deck = read_deck(path.to_str().ok_or("invalid UTF-8 path")?)?;
    let flow_path = root.join("results/flow/SPE1CASE2.csv");
    let csv =
        fs::read_to_string(&flow_path).map_err(|e| format!("{}: {e}", flow_path.display()))?;
    let rows = reference(&csv)?;
    if (deck.nx, deck.ny, deck.nz) != (10, 10, 3)
        || !deck.tstep.starts_with(&[31., 28., 31.])
        || !deck.controls.is_empty()
        || deck.wells.len() != 2
    {
        return Err("expected SPE1 Case 2 geometry and schedule".into());
    }
    let controls: Vec<_> = deck
        .wells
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
    let opt = Options {
        cnv: 1e-10,
        balance: 1e-11,
        linear_tolerance: 1e-10,
        blocks: BLOCKS.to_vec(),
        ..Options::default()
    };
    let mut sim = Session::new(&deck, &opt)?;
    let initial = sim.current().inventory;
    let mut reports = vec![];
    let mut steps = vec![];
    for ((intervals, day), flow) in PERIODS.into_iter().zip(END).zip(&rows) {
        for &dt in intervals {
            let trial = sim.evaluate(dt, &controls)?;
            let max_balance = audit(trial.step(), sim.current(), initial)?;
            let s = sim.accept(trial)?;
            steps.push(
                json!({"day": s.report.day, "dt": dt, "max_scaled_balance": max_balance,
                              "step_error": s.step_error, "balance_error": s.balance_error}),
            );
        }
        check("report day", sim.current().report.day, day, 0.)?;
        reports.push(compare(sim.current(), flow).map_err(|e| format!("day {day}: {e}"))?);
    }
    Ok(json!({"case":"SPE1CASE2", "units":"FIELD", "passed":true,
              "steps":steps, "reports":reports}))
}

fn main() -> Result<(), String> {
    let mut args = env::args_os().skip(1);
    let root = args
        .next()
        .map(PathBuf::from)
        .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../../darcy"));
    if args.next().is_some() {
        return Err("usage: spe1 [DARCY_DIR]".into());
    }
    println!("{}", serde_json::to_string_pretty(&verify(&root)?).unwrap());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn missing_changed_and_nonfinite_flow_data_are_rejected() {
        let valid = "day,A\n31,1\n59,2\n90,3\n";
        assert!(reference(valid).is_ok());
        for bad in [
            valid.replace("59,2", "60,2"),
            valid.replace("59,2", "59,NaN"),
            valid.replace("90,3", ""),
            valid.replace("31,1", "31,1,0"),
            valid.replace("day,A", "day,day"),
        ] {
            assert!(reference(&bad).is_err());
        }
        assert!(check("WBHP_INJ", 7000., 7004., 3.).is_err());
    }
}
