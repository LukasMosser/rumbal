use darcy::{deck::read_deck, simulate, Options};
use std::io::{self, Write};
use std::time::Instant;

pub fn run(cuda: bool) -> Result<(), String> {
    let start = Instant::now();
    let mut args = std::env::args().skip(1);
    let name = if cuda {
        "darcy-cuda CASE.DATA [END_DAY] [--blackoil] [--preconditioner auto|dilu|cpr-amg|cpr-aggregation]"
    } else {
        "darcy CASE.DATA"
    };
    let usage = format!(
        "{name} [--output FILE | --no-output] [--blocks 1,2,...] [--max-dt DAYS] \
         [--cnv X] [--balance X] [--linear-tol X] [--repeat N] [--verbose]"
    );
    let path = args.next().ok_or(&usage)?;
    if path == "--help" || path == "-h" {
        println!("{usage}");
        return Ok(());
    }
    let mut opt = Options::default();
    let mut output = Some("-".to_string());
    let mut blocks = None;
    let mut repeats = 1;
    let mut until = None;
    // The compact waterflood backend has its own controls and CSV format.
    #[cfg(feature = "cuda")]
    let mut water = cuda;
    #[cfg(feature = "cuda")]
    let mut pc = darcy::blackoil::Preconditioner::Auto;
    #[cfg(feature = "cuda")]
    let mut general = false;
    while let Some(arg) = args.next() {
        #[cfg(feature = "cuda")]
        {
            general |= arg.starts_with("--") && !matches!(arg.as_str(), "--verbose" | "--blackoil");
        }
        let mut value = || {
            args.next()
                .ok_or_else(|| format!("missing value for {arg}"))
        };
        match arg.as_str() {
            #[cfg(feature = "cuda")]
            "--blackoil" if cuda => water = false,
            #[cfg(feature = "cuda")]
            "--preconditioner" if cuda => {
                use darcy::blackoil::Preconditioner::*;
                pc = match value()?.as_str() {
                    "auto" => Auto,
                    "dilu" => Dilu,
                    "cpr-amg" => CprAmg,
                    "cpr-aggregation" => CprAggregation,
                    _ => return Err("expected auto, dilu, cpr-amg or cpr-aggregation".into()),
                };
                water = false;
            }
            _ if cuda && until.is_none() && !arg.starts_with("--") => {
                let day = arg.parse::<f64>().map_err(|_| "invalid end day")?;
                if !day.is_finite() || day <= 0. {
                    return Err("expected a positive end day".into());
                }
                until = Some(day);
            }
            "--output" => output = Some(value()?),
            "--repeat" => {
                repeats = value()?
                    .parse::<usize>()
                    .map_err(|_| "invalid repeat count")?
            }
            "--no-output" => output = None,
            "--verbose" => opt.verbose = true,
            "--blocks" => {
                blocks = Some(
                    value()?
                        .split(',')
                        .map(|s| s.parse::<usize>().map_err(|_| "invalid block"))
                        .collect::<Result<Vec<_>, _>>()?,
                )
            }
            "--max-dt" => opt.max_dt = value()?.parse().map_err(|_| "invalid max step")?,
            "--cnv" => opt.cnv = value()?.parse().map_err(|_| "invalid cnv")?,
            "--balance" => opt.balance = value()?.parse().map_err(|_| "invalid balance")?,
            "--linear-tol" => {
                opt.linear_tolerance = value()?.parse().map_err(|_| "invalid linear tolerance")?
            }
            _ => return Err(format!("unknown flag {arg}\n{usage}")),
        }
    }
    if repeats == 0 {
        return Err("expected a positive repeat count".into());
    }
    for i in 0..repeats {
        let start = if i == 0 { start } else { Instant::now() };
        let mut d = read_deck(&path)?;
        #[cfg(feature = "cuda")]
        if water && darcy::accelerated::supports(&d) {
            if general {
                return Err(
                    "use --blackoil for general solver options on a waterflood deck".into(),
                );
            }
            return darcy::accelerated::run(&d, until.unwrap_or(f64::INFINITY), opt.verbose, start);
        }
        if let Some(mut left) = until {
            for dt in &mut d.tstep {
                *dt = dt.min(left);
                left -= *dt;
            }
            d.tstep.retain(|t| *t > 0.);
        }
        let output = output.as_ref().filter(|_| i + 1 == repeats);
        opt.blocks = blocks.clone().unwrap_or_else(|| d.blocks.clone());
        let mut rows = Vec::with_capacity(d.tstep.len());
        let timer = Instant::now();
        let collect = |r| {
            if output.is_some() {
                rows.push(r)
            }
        };
        let stats = match cuda {
            #[cfg(feature = "cuda")]
            true => darcy::blackoil::simulate_with(&d, &opt, pc, collect)?,
            _ => simulate(&d, &opt, collect)?,
        };
        let seconds = timer.elapsed().as_secs_f64();
        if let Some(path) = output {
            let dest: Box<dyn Write> = if path == "-" {
                Box::new(io::stdout().lock())
            } else {
                Box::new(std::fs::File::create(path).map_err(|e| format!("{path}: {e}"))?)
            };
            darcy::output::csv(dest, &rows).map_err(|e| e.to_string())?;
        }
        darcy::output::diagnostics(
            &stats,
            d.tstep.len(),
            seconds,
            start.elapsed().as_secs_f64(),
        );
    }
    Ok(())
}
