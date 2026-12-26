//! Run a prefix of the history schedule and optionally export all active cells.
use darcy::{
    corner::history::{simulate, Backend, HistoryOptions, Sample, Solution},
    Options,
};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
};

const USAGE: &str = concat!(
    "darcy-history DECK.DATA [--intervals N] [--gpu | --gpu-linear | --verify-assembly] ",
    "[--max-dt DAYS] [--endpoints FILE] [--cells FILE] [--snapshots DIR] [--verbose] ",
    "[--cnv FLOAT] [--balance FLOAT] [--linear-tolerance FLOAT]"
);

fn cells_csv(path: &Path, cells: &[Sample]) -> std::io::Result<()> {
    let mut out = BufWriter::new(File::create(path)?);
    writeln!(out, "global,pressure,sw,sg,rs,rv")?;
    for s in cells {
        writeln!(
            out,
            "{},{},{},{},{},{}",
            s.global, s.pressure, s.sw, s.sg, s.rs, s.rv
        )?;
    }
    out.flush()
}

fn summary(result: &Solution) -> Result<(), String> {
    let s = &result.stats;
    #[cfg(not(feature = "cuda"))]
    let (levels, cycles) = (0, 0);
    #[cfg(feature = "cuda")]
    let (levels, cycles) = s.gpu_cpr.map_or((0, 0), |c| (c.levels, c.cycles));
    for step in &result.steps {
        if step.wells.iter().any(|w| {
            !w.name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || "-_.".contains(c))
        }) {
            return Err("unsupported well name in JSON report".into());
        }
    }
    println!(
        r#"{{"active":{},"threshold_faces":{},"accepted":{},"rejected":{},"newton":{},"linear":{},"levels":{levels},"cycles":{cycles},"#,
        s.active, result.threshold_faces, s.accepted, s.rejected, s.newton, s.linear
    );
    println!(
        r#""assembly_s":{},"assemblies":{},"gpu_assemblies":{},"max_matrix_difference":{},"max_residual_difference":{},"#,
        result.assembly.as_secs_f64(),
        result.assemblies,
        result.gpu_assemblies,
        result.max_matrix_difference,
        result.max_residual_difference
    );
    println!(
        r#""setup_s":{},"simulation_s":{},"linear_s":{},"max_cnv":{},"max_balance":{},"inventory_error":{:?},"initial":{:?},"reports":["#,
        result.setup.as_secs_f64(),
        result.simulation.as_secs_f64(),
        result.linear.as_secs_f64(),
        s.max_cnv,
        s.max_balance,
        s.inventory_error,
        result.initial
    );
    for (i, step) in result.steps.iter().enumerate() {
        if i > 0 {
            println!(",");
        }
        let [o, w, g] = step.rates;
        let [ot, wt, gt] = step.produced;
        let [oi, wi, gi] = step.inventory;
        print!(
            r#"{{"TIME":{},"FPR":{},"FOPR":{o},"FWPR":{w},"FGPR":{g},"FOPT":{ot},"FWPT":{wt},"FGPT":{gt},"FOIP":{oi},"FWIP":{wi},"FGIP":{gi}"#,
            step.day, step.pressure
        );
        print!(
            r#","report":{},"FGIR":{},"FGIT":{}"#,
            step.report, step.injection[2], step.injected[2]
        );
        for well in &step.wells {
            let name = &well.name;
            let [o, w, g] = well.rates;
            if well.injector {
                print!(
                    r#","WBHP_{name}":{},"WGIR_{name}":{},"WOPR_{name}":0,"WWPR_{name}":0,"WGPR_{name}":0"#,
                    well.bhp, -g
                );
                continue;
            }
            print!(
                r#","WBHP_{name}":{},"WOPR_{name}":{o},"WWPR_{name}":{w},"WGPR_{name}":{g}"#,
                well.bhp
            );
        }
        print!("}}");
    }
    print!(r#"],"completions":["#);
    for (i, c) in result.completions.iter().enumerate() {
        if i > 0 {
            print!(",");
        }
        print!(
            r#"{{"well":"{}","ijk":{:?},"pressure_bara":{},"rates":{:?}}}"#,
            c.well, c.ijk, c.pressure, c.rates
        );
    }
    println!("]}}");
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let deck = args.next().ok_or(USAGE)?;
    if deck == "--help" {
        println!("{USAGE}");
        return Ok(());
    }
    let mut run = HistoryOptions::default();
    let mut snapshots = None;
    let mut cells = None;
    let mut opt = Options::default();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--gpu" | "--gpu-linear" | "--verify-assembly" => {
                if run.backend != Backend::Cpu {
                    return Err(USAGE.into());
                }
                run.backend = match arg.as_str() {
                    "--gpu" => Backend::Gpu,
                    "--gpu-linear" => Backend::GpuLinear,
                    _ => Backend::GpuVerify,
                };
            }
            "--intervals" => run.intervals = args.next().ok_or(USAGE)?.parse()?,
            "--snapshots" => {
                run.snapshots = true;
                snapshots = Some(PathBuf::from(args.next().ok_or(USAGE)?));
            }
            "--endpoints" => {
                run.endpoints = std::fs::read_to_string(args.next().ok_or(USAGE)?)?
                    .split_whitespace()
                    .map(str::parse)
                    .collect::<Result<_, _>>()?
            }
            "--verbose" => opt.verbose = true,
            "--cells" => cells = Some(args.next().ok_or(USAGE)?),
            "--max-dt" => opt.max_dt = args.next().ok_or(USAGE)?.parse()?,
            "--cnv" => opt.cnv = args.next().ok_or(USAGE)?.parse()?,
            "--balance" => opt.balance = args.next().ok_or(USAGE)?.parse()?,
            "--linear-tolerance" => opt.linear_tolerance = args.next().ok_or(USAGE)?.parse()?,
            _ => return Err(USAGE.into()),
        }
    }
    let result = simulate(deck, &opt, &run)?;
    if let Some(dir) = snapshots {
        std::fs::create_dir_all(&dir)?;
        for (day, states) in &result.snapshots {
            cells_csv(&dir.join(format!("day-{day}.csv")), states)?;
        }
    }
    if let Some(path) = cells {
        cells_csv(Path::new(&path), &result.cells)?;
    }
    summary(&result)?;
    Ok(())
}
