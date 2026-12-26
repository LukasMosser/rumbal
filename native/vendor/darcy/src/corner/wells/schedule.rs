use super::{Control, Interval, Perf, Well};
use crate::corner::{Grid, Reservoir};
use crate::deck::{calendar_day, num, Input};
use std::path::Path;

fn field<'a>(r: &[&'a str], n: usize, default: &'a str) -> &'a str {
    r.get(n)
        .copied()
        .filter(|s| !s.is_empty())
        .unwrap_or(default)
}

fn index(s: &str, bound: usize) -> Result<usize, String> {
    s.parse::<usize>()
        .ok()
        .filter(|&v| v > 0 && v <= bound)
        .map(|v| v - 1)
        .ok_or_else(|| format!("invalid completion index {s:?}, expected 1..={bound}"))
}

impl Interval {
    fn record(&mut self, key: &str, r: &[&str], grid: &Grid) -> Result<(), String> {
        let name = r[0];
        let well = self.wells.iter_mut().find(|w| w.name == name);
        if key == "WELSPECS" {
            if name.is_empty() || well.is_some() || field(r, 9, "YES") != "YES" {
                return Err(format!("unsupported WELSPECS for {name:?}"));
            }
            self.wells.push(Well {
                name: name.to_owned(),
                datum: r
                    .get(4)
                    .filter(|s| !s.is_empty())
                    .map(|s| num(s))
                    .transpose()?,
                ..Default::default()
            });
            return Ok(());
        }
        let w = well.ok_or_else(|| format!("{key} before WELSPECS for {name}"))?;
        if key == "WCONINJE" {
            if field(r, 1, "") != "GAS"
                || field(r, 2, "OPEN") != "OPEN"
                || field(r, 3, "") != "RATE"
                || !field(r, 5, "").is_empty()
                || r.iter().skip(7).any(|s| !s.is_empty())
            {
                return Err(format!(
                    "expected open WCONINJE GAS RATE and BHP limit for {name}"
                ));
            }
            w.target = num(field(r, 4, "0"))?;
            w.limit = num(field(r, 6, "0"))?;
            if w.target <= 0. || w.limit <= 0. {
                return Err(format!(
                    "expected positive gas rate and BHP limit for {name}"
                ));
            }
            w.control = Control::GasRate;
            return Ok(());
        }
        if field(r, if key == "COMPDAT" { 5 } else { 1 }, "OPEN") != "OPEN" {
            return Err(format!("only OPEN {key} supported for {name}"));
        }
        if key == "WCONHIST" {
            w.observed = [
                num(field(r, 3, "0"))?,
                num(field(r, 4, "0"))?,
                num(field(r, 5, "0"))?,
            ];
            w.control = match field(r, 2, "") {
                "RESV" => Control::Voidage,
                "ORAT" if w.observed == [0.; 3] => Control::Stopped,
                mode => return Err(format!("unsupported WCONHIST mode {mode} for {name}")),
            };
            if w.observed.iter().any(|&q| q < 0.) {
                return Err(format!("negative historical production for {name}"));
            }
            return Ok(());
        }
        // Explicit METRIC connection factors already incorporate well path
        // direction, partial penetration, permeability and skin.
        let [nx, ny, nz] = grid.dims;
        let i = index(field(r, 1, ""), nx)?;
        let j = index(field(r, 2, ""), ny)?;
        let k1 = index(field(r, 3, ""), nz)?;
        let k2 = index(field(r, 4, ""), nz)?;
        let wi = num(field(r, 7, "0"))?;
        if wi <= 0.
            || k2 < k1
            || !matches!(field(r, 12, "Z"), "X" | "Y" | "Z")
            || !field(r, 6, "").is_empty()
            || num(field(r, 11, "0"))? != 0.
        {
            return Err(format!("expected explicit positive COMPDAT factors and default saturation table for {name}"));
        }
        for k in k1..=k2 {
            let cell = grid.local[i + nx * (j + ny * k)];
            if cell == usize::MAX || w.cells().any(|c| c == cell) {
                return Err(format!("inactive or repeated completion for {name}"));
            }
            let depth = grid.cells[cell].depth;
            w.datum.get_or_insert(depth);
            w.perf.push(Perf {
                cell,
                wi,
                depth,
                ..Default::default()
            });
        }
        Ok(())
    }

    fn parse(
        &mut self,
        path: &Path,
        grid: &Grid,
        depth: usize,
        schedule: &mut Vec<Interval>,
        count: usize,
    ) -> Result<(), String> {
        if depth > 32 {
            return Err("SCHEDULE INCLUDE nesting exceeds 32".into());
        }
        let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let text = String::from_utf8_lossy(&bytes);
        let mut src = Input::new(&text);
        if depth == 0 {
            loop {
                match src.next()? {
                    Some((_, "SCHEDULE")) => break,
                    Some(_) => (),
                    None => return Err("missing SCHEDULE".into()),
                }
            }
        }
        while schedule.len() < count {
            let Some((_, key)) = src.next()? else { break };
            match key {
                "NOECHO" | "ECHO" | "/" => (),
                "INCLUDE" => {
                    let file = src.record()?;
                    if file.len() != 1 {
                        return Err("expected SCHEDULE INCLUDE file name".into());
                    }
                    self.parse(
                        &path.with_file_name(file[0]),
                        grid,
                        depth + 1,
                        schedule,
                        count,
                    )?;
                }
                // No THP or group controls in this interval. Consume the
                // unused VFP tables and group definitions without storing them.
                "VFPPROD" | "VFPINJ" => {
                    src.record()?;
                    src.record()?;
                    let mut rows = 1usize;
                    for _ in 0..if key == "VFPPROD" { 4 } else { 1 } {
                        rows = rows
                            .checked_mul(src.record()?.len())
                            .ok_or("VFP axis overflow")?;
                    }
                    for _ in 0..rows {
                        src.runs(|_, _, _| Ok(()))?;
                    }
                }
                "WELSPECS" | "COMPDAT" | "WCONHIST" | "WCONINJE" | "GRUPTREE" => loop {
                    let r = src.record()?;
                    if r.is_empty() {
                        break;
                    }
                    if key != "GRUPTREE" {
                        self.record(key, &r, grid)?;
                    }
                },
                "ZIPPY2" | "NETBALAN" | "WPAVE" | "RPTSCHED" => {
                    src.record()?;
                }
                "TUNING" => {
                    let row = src.record()?;
                    self.initial_dt = num(field(&row, 0, "1"))?;
                    self.max_dt = num(field(&row, 1, "365"))?;
                    self.growth = num(field(&row, 4, "3"))?;
                    src.record()?;
                    src.record()?;
                }
                "DRSDT" => self.drsdt = Some(num(field(&src.record()?, 0, ""))?),
                "VAPPARS" => {
                    self.drsdt = None;
                    let r = src.record()?;
                    self.vappars = [num(field(&r, 0, "0"))?, num(field(&r, 1, "0"))?];
                }
                "DATES" => {
                    while schedule.len() < count {
                        let row = src.record()?;
                        if row.is_empty() {
                            break;
                        }
                        let day = ((calendar_day(&row)? - self.start) * 86400.).round() / 86400.;
                        if day <= self.days {
                            return Err("DATES must increase strictly after START".into());
                        }
                        self.days = day;
                        self.validate()?;
                        // The controls preceding this date apply until that date.
                        // Subsequent edits affect only future snapshots.
                        schedule.push(self.clone());
                    }
                }
                "END" => break,
                _ => {
                    return Err(format!(
                        "unsupported schedule keyword {key} after day {}",
                        self.days
                    ))
                }
            }
        }
        Ok(())
    }

    fn validate(&self) -> Result<(), String> {
        if self.drsdt.is_some() {
            return Err("active DRSDT not supported in metric history".into());
        }
        if self.initial_dt <= 0. || self.max_dt <= 0. || self.growth < 1. {
            return Err("expected valid TUNING timesteps".into());
        }
        for w in &self.wells {
            if w.perf.is_empty() || matches!(w.control, Control::Unspecified) {
                return Err(format!("missing COMPDAT or well controls for {}", w.name));
            }
        }
        Ok(())
    }
}

/// Parse the first count report dates. Each snapshot contains all wells
/// and controls in effect for the interval ending on that date.
pub fn read_schedule(
    path: impl AsRef<Path>,
    reservoir: &Reservoir,
    count: usize,
) -> Result<Vec<Interval>, String> {
    if count == 0 {
        return Err("expected at least one report date".into());
    }
    let start = reservoir
        .input
        .records("START")?
        .first()
        .ok_or("missing START")?;
    let mut interval = Interval {
        start: calendar_day(&start.iter().map(String::as_str).collect::<Vec<_>>())?,
        initial_dt: 1.,
        max_dt: 365.,
        growth: 3.,
        ..Default::default()
    };
    let mut schedule = Vec::new();
    interval.parse(path.as_ref(), &reservoir.grid, 0, &mut schedule, count)?;
    if schedule.len() != count {
        return Err(format!(
            "requested {count} report dates, found {}",
            schedule.len()
        ));
    }
    Ok(schedule)
}
