use crate::{Report, Stats};
use std::io::{self, BufWriter, Write};
pub fn csv(mut out: impl Write, rows: &[Report]) -> io::Result<()> {
    if rows.is_empty() {
        return Ok(());
    }
    let mut out = BufWriter::new(&mut out);
    write!(
        out,
        "day,FOPR,FGPR,FWPR,FGIR,FWIR,FPR,FOPT,FGPT,FGIT,FWPT,FWIT"
    )?;
    for (name, _) in &rows[0].bhp {
        write!(out, ",WBHP_{name}")?;
    }
    for (g, ..) in &rows[0].blocks {
        write!(
            out,
            ",BPR_{g},BWSAT_{g},BGSAT_{g},BRS_{g},BOSAT_{g},BRV_{g}"
        )?;
    }
    writeln!(out)?;
    for row in rows {
        let [o, w, g] = row.production;
        let [_, wi, gi] = row.injection;
        let [ot, wt, gt] = row.produced;
        let [_, wit, git] = row.injected;
        write_fields(
            &mut out,
            [row.day, o, g, w, gi, wi, row.pressure, ot, gt, git, wt, wit],
        )?;
        for (_, p) in &row.bhp {
            write!(out, ",{p:.10}")?;
        }
        for (_, p, w, g, rs, rv) in &row.blocks {
            write!(
                out,
                ",{p:.10},{w:.10},{g:.10},{rs:.10},{:.10},{rv:.10}",
                1. - w - g
            )?;
        }
        writeln!(out)?;
    }
    out.flush()
}

fn write_fields(out: &mut impl Write, values: [f64; 12]) -> io::Result<()> {
    write!(out, "{}", values[0])?;
    for x in &values[1..] {
        write!(out, ",{x:.10}")?;
    }
    Ok(())
}

pub fn diagnostics(stats: &Stats, reports: usize, seconds: f64, wall: f64) {
    #[cfg(feature = "cuda")]
    let extra = stats
        .gpu_cpr
        .map(|g| {
            let kind = if g.band > 0 {
                "reduction"
            } else {
                "aggregation"
            };
            format!(
                r#","gpu_cpr":{{"method":"{kind}","band":{},"levels":{},"cycles":{}}}"#,
                g.band, g.levels, g.cycles
            )
        })
        .unwrap_or_default();
    #[cfg(not(feature = "cuda"))]
    let extra = "";
    eprintln!(
        r#"{{"active_cells":{},"report_steps":{},"accepted_steps":{},"rejected_steps":{},"newton_iterations":{},"linear_iterations":{},"max_cnv":{},"max_balance":{},"inventory_error":{:?},"solver_s":{},"wall_s":{}{extra}}}"#,
        stats.active,
        reports,
        stats.accepted,
        stats.rejected,
        stats.newton,
        stats.linear,
        stats.max_cnv,
        stats.max_balance,
        stats.inventory_error,
        seconds,
        wall
    );
}
