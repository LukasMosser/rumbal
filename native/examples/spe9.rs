//! Short SPE9 CPU audit. See spe9_steps for the 900-day CPU/CUDA replay.
//! Discrepancies against independent OPM Flow samples are descriptive.
use darcy::{
    coupling::{Control, Session, Step},
    deck::{read_deck, Deck},
    Options,
};
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    path::{Path, PathBuf},
};

fn near(label: &str, a: f64, b: f64, limit: f64) -> Result<(), String> {
    if (a - b).abs() > limit || !a.is_finite() || !b.is_finite() {
        return Err(format!("{label}: {a} vs {b}, limit {limit}"));
    }
    Ok(())
}

fn audit(d: &Deck, s: &Step, initial: [f64; 3]) -> Result<Value, String> {
    let r = &s.report;
    if s.stats.accepted != 1 || s.stats.rejected != 0 || s.wells.len() != 26 {
        return Err("unexpected interval or well count".into());
    }
    let mut field = [[0.; 3]; 2];
    let mut bound = vec![];
    let mut count = 0;
    for spec in &d.wells {
        let w = s
            .wells
            .iter()
            .find(|w| w.name == spec.name)
            .ok_or("missing well")?;
        if w.injector != spec.injector || w.completions.len() != spec.cells.len() {
            return Err(format!(
                "unexpected completions or direction for {}",
                spec.name
            ));
        }
        let (q, margin) = if w.injector {
            (w.rate[1], spec.bhp - w.bhp)
        } else {
            (w.rate[0], w.bhp - spec.bhp)
        };
        // Each well reaches either its surface rate target or its BHP limit.
        if q < 0. || q > spec.rate + 1e-5 || !margin.is_finite() || margin < -1e-5 {
            return Err(format!("control violation in {}", w.name));
        }
        if margin.abs() <= 1e-5 {
            bound.push(&w.name);
        } else {
            near(&w.name, q, spec.rate, 1e-5)?;
        }
        let mut sum = [0.; 3];
        for (perf, &g) in w.completions.iter().zip(&spec.cells) {
            if perf.block != g + 1 {
                return Err(format!("unexpected block in {}", w.name));
            }
            count += 1;
            for (c, v) in sum.iter_mut().enumerate() {
                near(
                    "completion amount",
                    perf.volume[c],
                    perf.rate[c] * s.dt,
                    1e-6,
                )?;
                *v += perf.rate[c];
            }
        }
        for (c, rate) in sum.into_iter().enumerate() {
            near("well rate", rate, w.rate[c], 1e-7)?;
            near("well amount", rate * s.dt, w.volume[c], 1e-6)?;
            field[usize::from(w.injector)][c] += rate;
        }
    }
    let mut worst = 0_f64;
    for (c, first) in initial.into_iter().enumerate() {
        near("produced rate", field[0][c], r.production[c], 1e-7)?;
        near("injected rate", field[1][c], r.injection[c], 1e-7)?;
        let scale = (first + r.injected[c]).max(r.produced[c]).max(1.);
        let total = s.inventory[c] - first + r.produced[c] - r.injected[c];
        near(
            "cumulative ledger",
            s.balance_error[c],
            total,
            scale * 1e-12,
        )?;
        for error in [total, s.step_error[c]] {
            near("scaled balance", error / scale, 0., 1e-8)?;
            worst = worst.max((error / scale).abs());
        }
    }
    Ok(
        json!({"day":r.day,"dt":s.dt,"completions":count,"bhp_limited":bound,
              "max_scaled_balance":worst,"produced":r.produced,"injected":r.injected}),
    )
}

fn compare(s: &Step, names: &[&str], line: &str) -> Result<Value, String> {
    let r = &s.report;
    let mut obs = BTreeMap::new();
    for w in &s.wells {
        obs.insert(format!("WBHP_{}", w.name), w.bhp);
        for (c, code) in ["O", "W", "G"].iter().enumerate() {
            let (prod, inj) = if w.injector {
                (0., w.rate[c])
            } else {
                (w.rate[c], 0.)
            };
            obs.insert(format!("W{code}PR_{}", w.name), prod);
            obs.insert(format!("W{code}IR_{}", w.name), inj);
        }
    }
    for (c, code) in ["O", "W", "G"].iter().enumerate() {
        obs.insert(format!("F{code}PR"), r.production[c]);
        obs.insert(format!("F{code}PT"), r.produced[c]);
        if c != 0 {
            obs.insert(format!("F{code}IR"), r.injection[c]);
        }
    }
    let [(1, p, _, _, _, _), (289, _, _, sg, _, _), (8986, _, sw, _, _, _)] = r.blocks.as_slice()
    else {
        return Err("unexpected SPE9 output blocks".into());
    };
    obs.insert("BPR_1".into(), *p);
    obs.insert("BGSAT_289".into(), *sg);
    obs.insert("BWSAT_8986".into(), *sw);
    obs.insert("day".into(), r.day);
    let values: Vec<_> = line.split(',').collect();
    if values.len() != names.len() || values.len() != obs.len() {
        return Err("incomplete SPE9 Flow export".into());
    }
    let mut pairs = BTreeMap::new();
    for (&key, v) in names.iter().zip(values) {
        let y: f64 = v.parse().map_err(|_| format!("invalid Flow {key}"))?;
        let x = *obs.get(key).ok_or_else(|| format!("unknown Flow {key}"))?;
        if !y.is_finite() || !x.is_finite() {
            return Err(format!("nonfinite {key}"));
        }
        if key == "day" {
            near("report day", x, y, 0.)?;
        } else {
            pairs.insert(key, json!({"darcy":x,"flow":y,"delta":x-y}));
        }
    }
    Ok(json!({"day":r.day,"pairs":pairs}))
}

fn verify(root: &Path, first: &[f64], split: u32) -> Result<Value, String> {
    let path = root.join(".data/spe9/SPE9.DATA");
    let d = read_deck(path.to_str().ok_or("expected UTF-8 path")?)?;
    if (d.nx, d.ny, d.nz) != (24, 25, 15)
        || !d.tstep.starts_with(&[10.; 3])
        || d.controls.keys().any(|&index| index < 3)
        || d.wells.len() != 26
        || d.wells.iter().filter(|w| w.injector).count() != 1
        || d.wells.iter().any(|w| {
            w.resv
                || if w.injector {
                    w.phase != "WATER" || w.cells.len() != 5 || w.rate != 5000. || w.bhp != 4000.
                } else {
                    w.phase != "OIL" || w.cells.len() != 3 || w.rate != 1500. || w.bhp != 1000.
                }
        })
    {
        return Err("expected SPE9 geometry and initial controls".into());
    }
    let csv = fs::read_to_string(root.join("results/flow/SPE9.csv")).map_err(|e| e.to_string())?;
    let mut rows = csv.lines();
    let names: Vec<_> = rows
        .next()
        .ok_or("missing Flow header")?
        .split(',')
        .collect();
    if names.iter().collect::<BTreeSet<_>>().len() != names.len() {
        return Err("duplicate Flow column".into());
    }
    let controls: Vec<_> = d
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
        cnv: 1e-7,
        balance: 1e-9,
        blocks: vec![1, 289, 8986],
        ..Options::default()
    };
    let mut sim = Session::new(&d, &opt)?;
    let initial = sim.current().inventory;
    let mut steps = vec![];
    let mut reports = vec![];
    for intervals in [first, &[10.], &[10.]] {
        for &dt in intervals {
            for _ in 0..split {
                let trial = sim.evaluate(dt / f64::from(split), &controls)?;
                steps.push(audit(&d, trial.step(), initial)?);
                sim.accept(trial)?;
            }
        }
        reports.push(compare(
            sim.current(),
            &names,
            rows.next().ok_or("missing Flow day")?,
        )?);
    }
    Ok(
        json!({"case":"SPE9","first_intervals":first,"substeps_per_interval":split,"units":"FIELD","ledger_passed":true,
              "flow_comparison":"diagnostic","steps":steps,"reports":reports}),
    )
}

fn main() -> Result<(), String> {
    let mut args = env::args_os().skip(1).peekable();
    // Preserve the two original timestep sensitivity experiments.
    let (first, split): (&[f64], u32) = if args.peek().is_some_and(|v| v == "--half-steps") {
        args.next();
        (&[4., 6.], 2)
    } else if args.peek().is_some_and(|v| v == "--coarse") {
        args.next();
        (&[4., 6.], 1)
    } else {
        (&[1., 3., 6.], 1)
    };
    let root = args
        .next()
        .map(PathBuf::from)
        .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../../darcy"));
    if args.next().is_some() {
        return Err("usage: spe9 [--coarse|--half-steps] [DARCY_DIR]".into());
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&verify(&root, first, split)?).unwrap()
    );
    Ok(())
}
