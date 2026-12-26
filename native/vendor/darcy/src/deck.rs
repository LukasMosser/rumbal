//! FIELD-format deck input for Cartesian single-region black-oil models.
//! See docs/keywords.md for supported keyword combinations.
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

/// All inputs stay in FIELD units. Cells use zero-based global indexing, I fastest.
#[derive(Clone, Debug, Default)]
pub struct DeckWell {
    pub name: String,
    pub phase: String,
    pub cells: Vec<usize>,
    pub injector: bool,
    pub depth: f64,
    pub diameter: f64,
    pub skin: f64,
    pub wi: f64,
    /// Whole-well productivity multiplier, applied to each completion.
    pub mult: f64,
    /// The injection rate is in reservoir bbl/day when true.
    pub resv: bool,
    pub rate: f64,
    pub bhp: f64,
}

/// Supported TUNING fields. Timestep values are in days.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tuning {
    pub initial_dt: f64,
    pub max_dt: f64,
    pub min_dt: f64,
    pub max_newton: usize,
    pub min_newton: usize,
    pub max_linear: usize,
}

impl Default for Tuning {
    fn default() -> Self {
        Self {
            initial_dt: 1.,
            max_dt: f64::INFINITY,
            min_dt: 1e-5,
            max_newton: 15,
            min_newton: 0,
            max_linear: 100,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct Deck {
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
    pub dx: Vec<f64>,
    pub dy: Vec<f64>,
    pub dz: Vec<f64>,
    pub tops: Vec<f64>,
    pub poro: Vec<f64>,
    pub permx: Vec<f64>,
    pub permy: Vec<f64>,
    pub permz: Vec<f64>,
    pub actnum: Vec<f64>,
    pub swatinit: Vec<f64>,
    pub pressure: Vec<f64>,
    pub rs: Vec<f64>,
    pub swat: Vec<f64>,
    pub sgas: Vec<f64>,
    pub pvtw: Vec<f64>,
    pub rock: Vec<f64>,
    pub density: Vec<f64>,
    pub equil: Vec<f64>,
    pub tstep: Vec<f64>,
    pub swof: Vec<Vec<f64>>,
    pub sgof: Vec<Vec<f64>>,
    pub pvdg: Vec<Vec<f64>>,
    /// Each row is pressure followed by one or more (Rv, Bg, mu) triples.
    pub pvtg: Vec<Vec<f64>>,
    pub pvdo: Vec<Vec<f64>>,
    /// Each row is Rs followed by one or more (pressure, Bo, mu) triples.
    pub pvto: Vec<Vec<f64>>,
    pub rsvd: Vec<Vec<f64>>,
    pub drsdt: f64,
    pub tuning: Option<Tuning>,
    /// Distinct one-based global block numbers from the SUMMARY section.
    pub blocks: Vec<usize>,
    pub wells: Vec<DeckWell>,
    /// Full well sets replacing the previous set before the indicated step.
    pub controls: BTreeMap<usize, Vec<DeckWell>>,
}

type Table = Vec<Vec<f64>>;
type Parse<T> = Result<T, String>;
type Bounds = [usize; 6]; // inclusive, one-based

// Guard allocations driven directly by DIMENS or a single repeated field.
const MAX_VALUES: usize = 32_000_000;

fn require(ok: bool, reason: &str) -> Parse<()> {
    if ok {
        Ok(())
    } else {
        Err(reason.to_string())
    }
}

pub(crate) fn num(s: &str) -> Parse<f64> {
    let v = if s.contains(['d', 'D']) {
        s.replace(['d', 'D'], "e").parse::<f64>()
    } else {
        s.parse::<f64>()
    };
    v.ok()
        .filter(|x| x.is_finite())
        .ok_or_else(|| format!("expected a finite number, got '{s}'"))
}

fn integer(s: &str) -> Parse<usize> {
    s.parse()
        .map_err(|_| format!("invalid index or count '{s}'"))
}

fn values(row: &[&str]) -> Parse<Vec<f64>> {
    row.iter().map(|s| num(s)).collect()
}

fn field<'a>(row: &[&'a str], i: usize, default: &'a str) -> &'a str {
    row.get(i)
        .copied()
        .filter(|s| !s.is_empty())
        .unwrap_or(default)
}

fn phase(name: &str) -> &str {
    if name == "WAT" {
        "WATER"
    } else {
        name
    }
}

// Gregorian serial day. Only differences appear in the simulation schedule.
pub(crate) fn calendar_day(row: &[&str]) -> Parse<f64> {
    require(
        row.len() <= 4,
        "expected day, month, year and optional time",
    )?;
    let day = integer(field(row, 0, "1"))?;
    let month = match field(row, 1, "JAN") {
        "JAN" => 0,
        "FEB" => 1,
        "MAR" => 2,
        "APR" => 3,
        "MAY" | "MAI" => 4,
        "JUN" => 5,
        "JUL" | "JLY" => 6,
        "AUG" => 7,
        "SEP" => 8,
        "OCT" | "OKT" => 9,
        "NOV" => 10,
        "DEC" | "DES" => 11,
        _ => return Err("invalid month".into()),
    };
    let year = integer(field(row, 2, "1983"))?;
    require((1..=9999).contains(&year), "invalid year")?;
    let before = |y: usize| y * 365 + y / 4 - y / 100 + y / 400;
    let start = before(year - 1);
    let leap_day = before(year) - start - 365;
    let months = [31, 28 + leap_day, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];
    require((1..=months[month]).contains(&day), "invalid day of month")?;
    let mut t = field(row, 3, "00:00:00").split(':');
    let h = integer(t.next().unwrap_or(""))?;
    let m = integer(t.next().unwrap_or(""))?;
    let s = num(t.next().unwrap_or("0"))?;
    require(
        h < 24 && m < 60 && (0.0..60.).contains(&s) && t.next().is_none(),
        "invalid time of day",
    )?;
    let days = start + months[..month].iter().sum::<usize>() + day - 1;
    Ok(days as f64 + ((3600 * h + 60 * m) as f64 + s) / 86400.)
}

// A deck may contain slashes in quoted paths and stars in well patterns.
// Keep the raw slices borrowed until we know which kind of record this is.
#[derive(Clone)]
pub(crate) struct Input<'a> {
    lines: std::str::Lines<'a>,
    rest: &'a str,
    line: usize,
}

impl<'a> Input<'a> {
    pub(crate) fn new(text: &'a str) -> Self {
        Self {
            lines: text.lines(),
            rest: "",
            line: 0,
        }
    }

    // A slash can be followed by free-form annotations, including another
    // slash in a date or well name. Used by the line-oriented corner reader.
    pub(crate) fn skip_annotation(&mut self) {
        // Keep consecutive slash records on the same line. Free text
        // after a record (e.g. "updated 22/7") starts with a letter.
        if self
            .rest
            .trim_start()
            .starts_with(|c: char| c.is_ascii_alphabetic())
        {
            self.rest = "";
        }
    }

    // Tokenize on demand. A dense include can contain millions of numbers.
    pub(crate) fn next(&mut self) -> Parse<Option<(usize, &'a str)>> {
        loop {
            let s = self
                .rest
                .trim_start_matches(|c: char| c.is_whitespace() || c == ',');
            if s.is_empty() || s.starts_with("--") {
                let Some(line) = self.lines.next() else {
                    return Ok(None);
                };
                self.rest = line;
                self.line += 1;
                continue;
            }
            let len = match s.as_bytes()[0] {
                b'/' => 1,
                q @ (b'\'' | b'"') => {
                    s[1..]
                        .find(q as char)
                        .ok_or_else(|| format!("line {} unterminated quoted value", self.line))?
                        + 2
                }
                _ => {
                    let end = s
                        .find(|c: char| c.is_whitespace() || c == ',' || c == '/')
                        .unwrap_or(s.len());
                    s[..end].find("--").unwrap_or(end)
                }
            };
            self.rest = &s[len..];
            return Ok(Some((self.line, &s[..len])));
        }
    }

    // Visit each literal or run once, with the expanded start/count. This
    // avoids both reparsing repeated numbers and building temporary arrays.
    pub(crate) fn runs(
        &mut self,
        mut visit: impl FnMut(usize, usize, &'a str) -> Parse<()>,
    ) -> Parse<usize> {
        let mut pos = 0;
        while let Some((_, word)) = self.next()? {
            if word == "/" {
                // Eclipse records may end with annotations like "/ TABLE No. 01".
                if !self.rest.split("--").next().unwrap().contains('/') {
                    self.rest = "";
                }
                return Ok(pos);
            }
            let (n, v) = if word.starts_with(['\'', '"']) {
                (1, &word[1..word.len() - 1])
            } else if let Some((n, v)) = word
                .split_once('*')
                .filter(|(n, _)| n.bytes().all(|b| b.is_ascii_digit()))
            {
                (if n.is_empty() { 1 } else { integer(n)? }, v)
            } else {
                (1, word)
            };
            require(n > 0 && n <= MAX_VALUES - pos, "invalid repeat count")?;
            visit(pos, n, v)?;
            pos += n;
        }
        Err("unterminated slash record".into())
    }

    pub(crate) fn record(&mut self) -> Parse<Vec<&'a str>> {
        let mut out = Vec::new();
        self.runs(|pos, n, v| {
            out.resize(pos + n, v);
            Ok(())
        })?;
        Ok(out)
    }
}

fn table(r: &[&str], width: usize) -> Parse<Table> {
    require(
        r.len() >= 2 * width && r.chunks_exact(width).remainder().is_empty(),
        "invalid table dimensions",
    )?;
    let t: Table = r.chunks_exact(width).map(values).collect::<Parse<_>>()?;
    require(
        t.windows(2).all(|p| p[0][0] < p[1][0]),
        "table axis must increase",
    )?;
    Ok(t)
}

fn tuning(src: &mut Input<'_>) -> Parse<Option<Tuning>> {
    let dt = src.record()?;
    let tolerance = src.record()?;
    let it = src.record()?;
    require(
        dt.iter()
            .skip(3)
            .chain(&tolerance)
            .chain(it.get(3))
            .chain(it.iter().skip(5))
            .all(|s| s.is_empty()),
        "only TSINIT, TSMAXZ, TSMINZ, NEWTMX, NEWTMN, LITMAX and MXWSIT are accepted",
    )?;
    // MXWSIT concerns the separate well iteration used in Flow. Darcy
    // analytically eliminates well pressures, so there is no inner loop.
    require(
        integer(field(&it, 4, "8"))? > 0,
        "MXWSIT must be a positive integer",
    )?;
    if dt.iter().chain(&it).all(|s| s.is_empty()) {
        return Ok(None);
    }
    let mut t = Tuning::default();
    for (&s, v) in dt
        .iter()
        .zip([&mut t.initial_dt, &mut t.max_dt, &mut t.min_dt])
    {
        if !s.is_empty() {
            *v = num(s)?;
        }
    }
    for (&s, v) in it
        .iter()
        .zip([&mut t.max_newton, &mut t.min_newton, &mut t.max_linear])
    {
        if !s.is_empty() {
            *v = integer(s)?;
        }
    }
    require(
        t.initial_dt > 0. && t.min_dt > 0. && t.min_dt <= t.max_dt,
        "expected positive timestep sizes with TSMINZ <= TSMAXZ",
    )?;
    require(
        t.max_linear > 0 && t.max_newton > 0 && t.min_newton <= t.max_newton,
        "expected positive iteration limits with NEWTMN <= NEWTMX",
    )?;
    Ok(Some(t))
}

fn interp(t: &Table, x: f64, col: usize) -> f64 {
    let i = t.partition_point(|r| r[0] < x);
    if i == 0 {
        return t[0][col];
    }
    let a = &t[i - 1];
    if i == t.len() {
        return a[col];
    }
    let b = &t[i];
    a[col] + (x - a[0]) / (b[0] - a[0]) * (b[col] - a[col])
}

// Independent knots in Sw, Sg and So. Keep their union when converting
// family II to SWOF/SGOF so that sharp endpoints are preserved.
fn combine(phase: &Table, oil: &Table, total: f64, col: usize) -> Table {
    let mut x: Vec<f64> = phase.iter().map(|r| r[0]).collect();
    let (lo, hi) = (x[0], x[x.len() - 1]);
    x.extend(
        oil.iter()
            .map(|r| total - r[0])
            .filter(|v| *v > lo + 1e-12 && *v < hi - 1e-12),
    );
    x.sort_by(f64::total_cmp);
    x.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
    x.iter()
        .map(|&s| {
            vec![
                s,
                interp(phase, s, 1),
                interp(oil, total - s, col),
                interp(phase, s, 2),
            ]
        })
        .collect()
}

#[derive(Default)]
struct Parser {
    d: Deck,
    swfn: Table,
    sgfn: Table,
    sof3: Table,
    seen: BTreeSet<String>,
    paths: BTreeMap<String, String>,
    reading: BTreeSet<PathBuf>,
    heads: Vec<(usize, usize)>,
    current: Vec<DeckWell>,
    bounds: Option<Bounds>,
    summary: bool,
    changed: bool,
    start: Option<f64>,
    elapsed: f64,
}

impl Parser {
    fn full(&self) -> Bounds {
        [1, self.d.nx, 1, self.d.ny, 1, self.d.nz]
    }

    fn bounds(&self, row: &[&str]) -> Parse<Bounds> {
        let parent = self.bounds.unwrap_or_else(|| self.full());
        let mut b = parent;
        require(row.len() <= 6, "invalid box")?;
        for (i, s) in row.iter().enumerate() {
            if !s.is_empty() {
                b[i] = integer(s)?;
            }
        }
        for a in [0, 2, 4] {
            require(
                b[a] >= parent[a] && b[a + 1] <= parent[a + 1] && b[a] <= b[a + 1],
                "box out of range",
            )?;
        }
        Ok(b)
    }

    fn cells(&self, b: Bounds) -> impl Iterator<Item = usize> {
        let (nx, ny) = (self.d.nx, self.d.ny);
        (b[4]..=b[5]).flat_map(move |k| {
            (b[2]..=b[3]).flat_map(move |j| {
                (b[0]..=b[1]).map(move |i| (i - 1) + nx * ((j - 1) + ny * (k - 1)))
            })
        })
    }

    fn property(&mut self, name: &str) -> Parse<&mut Vec<f64>> {
        let d = &mut self.d;
        let v = match name {
            "DX" => &mut d.dx,
            "DY" => &mut d.dy,
            "DZ" => &mut d.dz,
            "TOPS" => &mut d.tops,
            "ACTNUM" => &mut d.actnum,
            "PORO" => &mut d.poro,
            "PERMX" => &mut d.permx,
            "PERMY" => &mut d.permy,
            "PERMZ" => &mut d.permz,
            "SWATINIT" => &mut d.swatinit,
            "PRESSURE" => &mut d.pressure,
            "RS" => &mut d.rs,
            "SWAT" => &mut d.swat,
            "SGAS" => &mut d.sgas,
            _ => return Err(format!("unsupported keyword or grid property {name}")),
        };
        require(d.nx > 0, "DIMENS must precede grid data")?;
        if v.is_empty() {
            v.resize(d.nx * d.ny * d.nz, f64::NAN);
        }
        Ok(v)
    }

    fn array(&mut self, key: &str, src: &mut Input<'_>) -> Parse<()> {
        let b = self.bounds(&[])?;
        let size = (b[1] + 1 - b[0]) * (b[3] + 1 - b[2]) * (b[5] + 1 - b[4]);
        let n = if self.bounds.is_none() {
            let v = self.property(key)?;
            src.runs(|pos, n, s| {
                let cells = v.get_mut(pos..pos + n).ok_or("too many grid entries")?;
                if !s.is_empty() {
                    cells.fill(num(s)?);
                }
                Ok(())
            })?
        } else {
            let mut cells = self.cells(b);
            let v = self.property(key)?;
            src.runs(|_, n, s| {
                let value = if s.is_empty() { None } else { Some(num(s)?) };
                for _ in 0..n {
                    let c = cells.next().ok_or("too many grid entries")?;
                    if let Some(x) = value {
                        v[c] = x;
                    }
                }
                Ok(())
            })?
        };
        let first_layer = key == "TOPS" && self.bounds.is_none() && n == self.d.nx * self.d.ny;
        require(
            n == size || first_layer,
            &format!("expected {size} entries, found {n}"),
        )
    }

    fn operation(&mut self, key: &str, r: &[&str]) -> Parse<()> {
        require(r.len() >= 2, "expected an array and operand")?;
        let cells = self.cells(self.bounds(&r[2..])?);
        if key == "COPY" {
            let src = self.property(r[0])?.clone();
            let dst = self.property(r[1])?;
            for c in cells {
                dst[c] = src[c];
            }
        } else {
            let arg = num(r[1])?;
            let v = self.property(r[0])?;
            for c in cells {
                match key {
                    "EQUALS" => v[c] = arg,
                    "MULTIPLY" => v[c] *= arg,
                    _ => v[c] += arg,
                }
            }
        }
        Ok(())
    }

    fn well(&mut self, key: &str, r: &[&str]) -> Parse<()> {
        let pattern = r[0];
        require(!pattern.is_empty(), "missing well name")?;
        if key == "WELSPECS" {
            require(self.d.tstep.is_empty(), "late well additions unsupported")?;
            require((6..=7).contains(&r.len()) && !self.current.iter().any(|w| w.name == pattern),
                    "expected unique well, group, I, J, reference depth, phase and optional drainage radius")?;
            let (i, j) = (integer(field(r, 2, "0"))?, integer(field(r, 3, "0"))?);
            require(i <= self.d.nx && j <= self.d.ny, "well head out of range")?;
            let depth = num(field(r, 4, "-1"))?;
            self.heads.push((i, j));
            self.current.push(DeckWell {
                name: pattern.into(),
                depth,
                mult: 1.,
                phase: phase(r[5]).into(),
                ..Default::default()
            });
            return Ok(());
        }

        let mut found = false;
        for (ix, w) in self.current.iter_mut().enumerate() {
            if !pattern
                .strip_suffix('*')
                .map_or(w.name == pattern, |prefix| w.name.starts_with(prefix))
            {
                continue;
            }
            found = true;
            if key == "WPIMULT" {
                require(
                    r.len() <= 7 && r.iter().skip(2).all(|s| s.is_empty()) && !w.cells.is_empty(),
                    "WPIMULT must apply to every completion of an existing well",
                )?;
                w.mult *= num(field(r, 1, "1"))?;
                require(
                    w.mult.is_finite() && w.mult > 0.,
                    "invalid well productivity multiplier",
                )?;
                self.changed = true;
            } else if key == "COMPDAT" {
                require(
                    self.d.tstep.is_empty(),
                    "late completion changes unsupported",
                )?;
                require(
                    (5..=13).contains(&r.len())
                        && field(r, 5, "OPEN") == "OPEN"
                        && matches!(field(r, 6, "0"), "0" | "1")
                        && num(field(r, 9, "-1"))? == -1.
                        && num(field(r, 11, "0"))? == 0.
                        && field(r, 12, "Z") == "Z",
                    "expected open vertical completion with default Kh and D-factor",
                )?;
                let (mut i, mut j) = (integer(field(r, 1, "0"))?, integer(field(r, 2, "0"))?);
                if i == 0 {
                    i = self.heads[ix].0;
                }
                if j == 0 {
                    j = self.heads[ix].1;
                }
                let (k1, k2) = (integer(r[3])?, integer(r[4])?);
                let d = &self.d;
                require(
                    (1..=d.nx).contains(&i)
                        && (1..=d.ny).contains(&j)
                        && k1 > 0
                        && k1 <= k2
                        && k2 <= d.nz,
                    "completion out of range",
                )?;
                let wi = num(field(r, 7, "0"))?;
                let diameter = num(field(r, 8, "1"))?;
                let skin = num(field(r, 10, "0"))?;
                require(wi >= 0. && diameter > 0., "invalid well index or diameter")?;
                require(
                    w.cells.is_empty()
                        || ((w.wi, w.diameter, w.skin) == (wi, diameter, skin)
                            && w.cells[0] % (d.nx * d.ny) == (i - 1) + d.nx * (j - 1)),
                    "different geometry within a well",
                )?;
                (w.wi, w.diameter, w.skin) = (wi, diameter, skin);
                for k in k1..=k2 {
                    let cell = i - 1 + d.nx * ((j - 1) + d.ny * (k - 1));
                    require(!w.cells.contains(&cell), "duplicate connection")?;
                    w.cells.push(cell);
                }
            } else {
                let inj = key == "WCONINJE";
                let mode = 2 + usize::from(inj);
                let bhp = if inj { 6 } else { 8 };
                require(
                    (mode + 1..=bhp + 1).contains(&r.len()) && field(r, mode - 1, "OPEN") == "OPEN",
                    "expected OPEN status without THP or other advanced controls",
                )?;
                if inj {
                    require(
                        matches!(phase(r[1]), "GAS" | "WATER"),
                        "unsupported injected phase",
                    )?;
                    w.phase = phase(r[1]).into();
                }
                w.injector = inj;
                w.resv = inj && r[mode] == "RESV";
                require(
                    !w.resv || w.phase == "WATER",
                    "RESV is supported only for water injectors",
                )?;
                w.bhp = num(field(r, bhp, if inj { "100000" } else { "14.7" }))?;
                let slot = match (inj, r[mode]) {
                    (true, "RATE") => 4,
                    (true, "RESV") => 5,
                    (false, "ORAT") => {
                        w.phase = "OIL".into();
                        3
                    }
                    (false, "GRAT") => {
                        w.phase = "GAS".into();
                        5
                    }
                    (_, "BHP") => bhp,
                    _ => {
                        return Err(
                            "expected ORAT/GRAT producer, RATE/RESV injector or BHP control".into(),
                        )
                    }
                };
                w.rate = if slot == bhp {
                    f64::INFINITY
                } else {
                    num(field(r, slot, ""))?
                };
                require(
                    (mode + 1..bhp).all(|i| i == slot || field(r, i, "").is_empty())
                        && (w.rate > 0. || (inj && w.rate == 0.))
                        && w.bhp > 0.,
                    "invalid or additional rate constraint",
                )?;
                self.changed = true;
            }
        }
        require(found, &format!("no matching well for '{pattern}'"))
    }

    fn advance(&mut self, days: f64) -> Parse<()> {
        require(
            days > 0. && (self.elapsed + days).is_finite(),
            "expected a positive timestep",
        )?;
        if self.d.tstep.is_empty() {
            self.d.wells = self.current.clone();
        } else if self.changed {
            self.d
                .controls
                .insert(self.d.tstep.len(), self.current.clone());
        }
        self.changed = false;
        self.d.tstep.push(days);
        self.elapsed += days;
        Ok(())
    }

    fn include(&mut self, path: &Path) -> Parse<()> {
        let canonical = path
            .canonicalize()
            .map_err(|e| format!("{}: {e}", path.display()))?;
        require(
            self.reading.len() < 64 && self.reading.insert(canonical.clone()),
            "recursive or too deeply nested INCLUDE",
        )?;
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        self.source(&text, path)?;
        self.reading.remove(&canonical);
        Ok(())
    }

    fn source(&mut self, text: &str, path: &Path) -> Parse<()> {
        let mut src = Input::new(text);
        while let Some((line, key)) = src.next().map_err(|e| format!("{}: {e}", path.display()))? {
            if key == "END" {
                break;
            }
            if self.summary
                && !matches!(
                    key,
                    "SCHEDULE" | "BPR" | "BGSAT" | "BWSAT" | "BOSAT" | "BRS" | "BRV"
                )
            {
                continue;
            }
            if key == "TITLE" {
                src.next()?.ok_or("missing TITLE")?;
                src.rest = "";
                continue;
            }
            self.parse(key, &mut src, path)
                .map_err(|e| format!("{}:{line}: {key}: {e}", path.display()))?;
        }
        Ok(())
    }

    fn parse(&mut self, key: &str, src: &mut Input<'_>, path: &Path) -> Parse<()> {
        if !self.seen.insert(key.to_string())
            && matches!(
                key,
                "DIMENS"
                    | "START"
                    | "PVTW"
                    | "ROCK"
                    | "DENSITY"
                    | "PVDG"
                    | "PVTG"
                    | "PVTO"
                    | "PVDO"
                    | "SWOF"
                    | "SGOF"
                    | "SLGOF"
                    | "SWFN"
                    | "SGFN"
                    | "SOF3"
                    | "EQUIL"
                    | "RSVD"
                    | "DRSDT"
                    | "TUNING"
            )
        {
            return Err("repeated definition or multiple regions unsupported".into());
        }
        match key {
            "SUMMARY" => self.summary = true,
            "SCHEDULE" => self.summary = false,
            "BPR" | "BGSAT" | "BWSAT" | "BOSAT" | "BRS" | "BRV" if self.summary => loop {
                let r = src.record()?;
                if r.is_empty() {
                    break;
                }
                require(r.len() == 3, "expected I J K")?;
                let (i, j, k) = (integer(r[0])?, integer(r[1])?, integer(r[2])?);
                let d = &mut self.d;
                require(
                    (1..=d.nx).contains(&i) && (1..=d.ny).contains(&j) && (1..=d.nz).contains(&k),
                    "summary block out of range",
                )?;
                let block = i + d.nx * ((j - 1) + d.ny * (k - 1));
                if !d.blocks.contains(&block) {
                    d.blocks.push(block);
                }
            },
            "RUNSPEC" | "GRID" | "PROPS" | "SOLUTION" | "EDIT" | "REGIONS" | "OIL" | "GAS"
            | "WATER" | "DISGAS" | "VAPOIL" | "FIELD" | "ECHO" | "NOECHO" | "UNIFIN"
            | "UNIFOUT" | "INIT" | "OLDTRAN" => {}
            "CPR" => require(src.record()?.is_empty(), "expected an empty CPR record")?,
            "NSTACK" => {
                let r = src.record()?;
                require(
                    r.len() <= 1 && integer(field(&r, 0, "10"))? > 0,
                    "expected a positive linear solver stack size",
                )?;
            }
            "START" => {
                require(self.d.tstep.is_empty(), "late START")?;
                self.start = Some(calendar_day(&src.record()?)?);
            }
            "WELLDIMS" | "GRIDFILE" | "MESSAGES" | "RPTSCHED" | "RPTRST" => {
                src.record()?;
                if key == "WELLDIMS" && src.clone().next()?.is_some_and(|x| x.1 == "/") {
                    src.next()?;
                }
            }
            "TUNING" => {
                require(
                    self.seen.contains("SCHEDULE") && self.d.tstep.is_empty(),
                    "TUNING is only supported before the first schedule interval",
                )?;
                self.d.tuning = tuning(src)?;
            }
            "NUMRES" | "EQLDIMS" | "TABDIMS" | "REGDIMS" => {
                let r = src.record()?;
                let n = if key == "TABDIMS" { 2 } else { 1 };
                for i in 0..n {
                    require(
                        integer(field(&r, i, "1"))? == 1,
                        "multiple regions unsupported",
                    )?;
                }
            }
            "GRIDOPTS" => {
                let r = src.record()?;
                require(
                    field(&r, 0, "NO") == "NO" && r.iter().skip(1).all(|s| s.is_empty()),
                    "nondefault GRIDOPTS unsupported",
                )?;
            }
            "INCLUDE" => {
                let r = src.record()?;
                require(r.len() == 1, "expected relative path")?;
                let mut name = r[0].to_owned();
                if let Some(alias) = name.strip_prefix('$') {
                    let (a, rest) = alias.split_once('/').ok_or("expected $alias/file")?;
                    name = format!("{}/{rest}", self.paths.get(a).ok_or("unknown PATHS alias")?);
                }
                require(Path::new(&name).is_relative(), "expected relative path")?;
                self.include(&path.parent().unwrap_or(Path::new(".")).join(name))?;
            }
            "DIMENS" => {
                let r = src.record()?;
                require(r.len() == 3, "expected NX NY NZ")?;
                let d = &mut self.d;
                (d.nx, d.ny, d.nz) = (integer(r[0])?, integer(r[1])?, integer(r[2])?);
                let n =
                    d.nx.checked_mul(d.ny)
                        .and_then(|a| a.checked_mul(d.nz))
                        .ok_or("grid dimensions overflow")?;
                require(
                    (1..=MAX_VALUES).contains(&n),
                    "expected between 1 and 32,000,000 grid cells",
                )?;
                d.actnum = vec![1.; n];
            }
            "BOX" => {
                require(self.bounds.is_none(), "nested BOX")?;
                self.bounds = Some(self.bounds(&src.record()?)?);
            }
            "ENDBOX" => {
                self.bounds.take().ok_or("unmatched ENDBOX")?;
            }
            "DX" | "DY" | "DZ" | "PORO" | "PERMX" | "PERMY" | "PERMZ" | "TOPS" | "ACTNUM"
            | "SWATINIT" | "PRESSURE" | "SGAS" | "SWAT" | "RS" => self.array(key, src)?,
            "PATHS" | "COPY" | "EQUALS" | "MULTIPLY" | "ADD" | "PVTO" | "PVTG" | "COMPDAT"
            | "WELSPECS" | "WCONPROD" | "WCONINJE" | "WPIMULT" => loop {
                let r = src.record()?;
                if r.is_empty() {
                    break;
                }
                match key {
                    "PATHS" => {
                        require(r.len() == 2, "expected alias and path")?;
                        self.paths.insert(r[0].to_string(), r[1].to_string());
                    }
                    "COPY" | "EQUALS" | "MULTIPLY" | "ADD" => self.operation(key, &r)?,
                    "PVTO" => {
                        require(
                            r.len() >= 4 && r.len() % 3 == 1,
                            "expected Rs and P/Bo/mu triples",
                        )?;
                        self.d.pvto.push(values(&r)?);
                    }
                    "PVTG" => {
                        require(
                            r.len() >= 4 && r.len() % 3 == 1,
                            "expected pressure and Rv/Bg/mu triples",
                        )?;
                        self.d.pvtg.push(values(&r)?);
                    }
                    _ => self.well(key, &r)?,
                }
            },
            "PVTW" => {
                let mut r = src.record()?;
                require(
                    (4..=5).contains(&r.len()),
                    "expected P, Bw, Cw, mu and optional viscosity coefficient",
                )?;
                r.resize(5, "");
                if r[4].is_empty() {
                    r[4] = "0"
                }
                self.d.pvtw = values(&r)?;
            }
            "ROCK" => self.d.rock = values(&src.record()?)?,
            "DENSITY" => self.d.density = values(&src.record()?)?,
            "PVDG" => self.d.pvdg = table(&src.record()?, 3)?,
            "PVDO" => self.d.pvdo = table(&src.record()?, 3)?,
            "SWOF" => self.d.swof = table(&src.record()?, 4)?,
            "SGOF" | "SLGOF" => {
                require(self.d.sgof.is_empty(), "cannot mix SGOF and SLGOF")?;
                self.d.sgof = table(&src.record()?, 4)?;
                if key == "SLGOF" {
                    self.d.sgof.reverse();
                    for r in &mut self.d.sgof {
                        r[0] = 1. - r[0];
                    }
                }
            }
            "SWFN" => self.swfn = table(&src.record()?, 3)?,
            "SGFN" => self.sgfn = table(&src.record()?, 3)?,
            "SOF3" => self.sof3 = table(&src.record()?, 3)?,
            "EQUIL" => {
                let mut r = src.record()?;
                require((6..=9).contains(&r.len()), "expected a single EQUIL record")?;
                r.resize(9, "");
                for s in &mut r[6..] {
                    if s.is_empty() {
                        *s = "0";
                    }
                }
                self.d.equil = values(&r)?;
            }
            "RSVD" => self.d.rsvd = table(&src.record()?, 2)?,
            "DRSDT" => {
                let r = src.record()?;
                require(
                    self.d.tstep.is_empty() && r.len() <= 2 && field(&r, 1, "ALL") == "ALL",
                    "expected initial DRSDT, ALL",
                )?;
                self.d.drsdt = num(field(&r, 0, ""))?;
                require(self.d.drsdt >= 0., "negative DRSDT")?;
            }
            "TSTEP" => {
                let row = src.record()?;
                require(!row.is_empty(), "empty TSTEP")?;
                for s in row {
                    self.advance(num(s)?)?;
                }
            }
            "DATES" => {
                let start = self.start.unwrap_or(calendar_day(&[])?);
                loop {
                    let row = src.record()?;
                    if row.is_empty() {
                        break;
                    }
                    require(
                        row.len() >= 3 && row[..3].iter().all(|s| !s.is_empty()),
                        "expected day month year",
                    )?;
                    self.advance(calendar_day(&row)? - start - self.elapsed)?;
                }
            }
            _ => return Err("unsupported keyword".into()),
        }
        Ok(())
    }

    fn fluids(&mut self) -> Parse<()> {
        let d = &mut self.d;
        let live = self.seen.contains("DISGAS");
        let wet = self.seen.contains("WATER");
        require(
            ["FIELD", "OIL", "GAS"]
                .iter()
                .all(|k| self.seen.contains(*k)),
            "expected FIELD units with OIL and GAS",
        )?;
        if !self.swfn.is_empty() || !self.sgfn.is_empty() || !self.sof3.is_empty() {
            require(
                !self.swfn.is_empty()
                    && !self.sgfn.is_empty()
                    && !self.sof3.is_empty()
                    && d.swof.is_empty()
                    && d.sgof.is_empty(),
                "expected SWFN, SGFN and SOF3 together",
            )?;
            d.swof = combine(&self.swfn, &self.sof3, 1., 1);
            d.sgof = combine(&self.sgfn, &self.sof3, 1. - self.swfn[0][0], 2);
        }
        if !wet {
            require(
                d.pvtw.is_empty()
                    && d.swof.is_empty()
                    && d.swat.is_empty()
                    && d.swatinit.is_empty()
                    && d.wells
                        .iter()
                        .chain(d.controls.values().flatten())
                        .all(|w| !w.injector || w.phase != "WATER"),
                "water input without WATER",
            )?;
            // Remove water from the three-component system by holding Sw=0
            // with zero mobility and a nonsingular, inert storage equation.
            d.pvtw = vec![1., 1., 0., 1., 0.];
            d.swof = vec![vec![0., 0., 1., 0.], vec![1., 0., 0., 0.]];
            if !d.pressure.is_empty() {
                d.swat = vec![0.; d.pressure.len()];
            }
        }
        require(
            d.swof.len() >= 2 && d.sgof.len() >= 2,
            "missing saturation functions",
        )?;
        require(
            d.swof
                .iter()
                .chain(&d.sgof)
                .all(|r| (0.0..=1.0).contains(&r[0]) && r[1] >= 0. && r[2] >= 0.)
                && d.swof.windows(2).all(|p| p[0][3] >= p[1][3]),
            "invalid saturation, relative permeability or Pcow",
        )?;
        require(
            d.pvtw.len() == 5 && d.pvtw[1] > 0. && d.pvtw[3] > 0.,
            "missing or invalid PVTW",
        )?;
        require(
            d.rock.len() == 2 && d.rock[1] >= 0.,
            "missing or invalid ROCK",
        )?;
        require(
            d.density.len() == 3 && d.density.iter().all(|v| *v > 0.),
            "missing or invalid DENSITY",
        )?;
        if self.seen.contains("VAPOIL") {
            require(live && wet && d.pvdg.is_empty() && d.pvtg.len()>=2
                && d.pvtg.last().unwrap().len()>=7 && d.pvtg.windows(2).all(|r|r[0][0]<r[1][0]),
                "VAPOIL requires DISGAS, WATER and increasing PVTG pressures with a final undersaturated branch")?;
            require(
                d.sgof.iter().all(|r| r[3] == 0.) && d.drsdt.is_infinite(),
                "VAPOIL requires zero oil-gas capillary pressure and no DRSDT",
            )?;
            for row in &d.pvtg {
                require(
                    row[0] > 0. && row[1] > 0.,
                    "PVTG needs positive pressure and saturated Rv",
                )?;
                let mut prev = f64::INFINITY;
                for r in row[1..].chunks_exact(3) {
                    require(
                        r[0] >= 0. && r[0] < prev && r[1] > 0. && r[2] > 0.,
                        "PVTG needs positive Bg and viscosity, with decreasing nonnegative Rv",
                    )?;
                    prev = r[0];
                }
            }
        } else {
            require(
                d.pvtg.is_empty() && d.pvdg.len() >= 2,
                "expected PVDG without VAPOIL",
            )?;
        }
        require(
            d.pvdg.iter().chain(&d.pvdo).all(|r| r[1] > 0. && r[2] > 0.),
            "missing or invalid PVDG/PVDO",
        )?;
        if live {
            require(
                d.pvdo.is_empty()
                    && d.pvto.len() >= 2
                    && d.pvto.last().unwrap().len() >= 7
                    && d.pvto
                        .windows(2)
                        .all(|p| p[0][0] < p[1][0] && p[0][1] < p[1][1]),
                "DISGAS requires increasing PVTO branches and a final undersaturated row",
            )?;
            for row in &d.pvto {
                let mut prev = f64::NEG_INFINITY;
                for r in row[1..].chunks_exact(3) {
                    require(
                        row[0] >= 0. && r[0] > prev && r[1] > 0. && r[2] > 0.,
                        "invalid PVTO data",
                    )?;
                    prev = r[0];
                }
            }
        } else {
            require(
                d.pvto.is_empty()
                    && !d.pvdo.is_empty()
                    && d.drsdt.is_infinite()
                    && d.rs.is_empty()
                    && d.rsvd.is_empty(),
                "expected PVDO and no dissolved gas without DISGAS",
            )?;
        }
        Ok(())
    }

    fn finish(mut self) -> Parse<Deck> {
        require(self.bounds.is_none(), "missing ENDBOX")?;
        require(
            self.seen.contains("SCHEDULE") && !self.d.tstep.is_empty(),
            "missing SCHEDULE or TSTEP",
        )?;
        require(!self.changed, "well control after final timestep")?;
        self.fluids()?;
        let d = &mut self.d;
        let live = !d.pvto.is_empty();
        let vap = !d.pvtg.is_empty();
        let layer = d.nx * d.ny;
        let n = layer * d.nz;
        require(
            n > 0
                && [
                    &d.dx, &d.dy, &d.dz, &d.tops, &d.poro, &d.permx, &d.permy, &d.permz,
                ]
                .iter()
                .all(|v| v.len() == n),
            "missing DIMENS, DX/DY/DZ, TOPS, PORO or PERMX/PERMY/PERMZ",
        )?;
        let explicit = d.equil.is_empty();
        if vap {
            let e = &d.equil;
            require(!explicit && e[0]==e[2] && e[0]==e[4] && e[3]==0. && e[6]==0.
                && d.rsvd.is_empty() && d.swatinit.is_empty(),
                "VAPOIL requires SPE3-style EQUIL with datum at both contacts and no RSVD or SWATINIT")?;
        }
        if explicit {
            require(
                d.rsvd.is_empty()
                    && d.swatinit.is_empty()
                    && d.pressure.len() == n
                    && d.sgas.len() == n
                    && d.swat.len() == n
                    && (!live || d.rs.len() == n),
                "explicit initialization requires PRESSURE, SWAT, SGAS and RS for live oil",
            )?;
        } else {
            require(
                d.pressure.is_empty() && d.sgas.is_empty() && d.swat.is_empty() && d.rs.is_empty(),
                "cannot mix EQUIL with explicit initial state",
            )?;
            let e = &d.equil;
            require(e[1]>0. && e[4]<=e[0] && e[0]<=e[2] && e[5]==0. && e[7]==0. && e[8]==0.,
                "expected EQUIL datum within the oil zone, zero gas contact pressure and center initialization")?;
            require(
                !live
                    || vap
                    || (e[6] == 1. && d.rsvd.len() >= 2 && d.rsvd.iter().all(|r| r[1] >= 0.)),
                "live oil EQUIL requires RSVD with item 7 = 1",
            )?;
        }
        let capillary = d.swof.iter().any(|r| r[3] != 0.);
        for i in 0..n {
            if d.tops[i].is_nan() && i >= layer {
                d.tops[i] = d.tops[i - layer] + d.dz[i - layer];
            }
            require(
                d.tops[i].is_finite() && d.dx[i] > 0. && d.dy[i] > 0. && d.dz[i] > 0.,
                "missing TOPS or invalid cell geometry",
            )?;
            if d.actnum[i] == 0. {
                continue;
            }
            if d.actnum[i] == 1. && d.poro[i] == 0. {
                d.actnum[i] = 0.;
                continue;
            }
            require(
                d.actnum[i] == 1.
                    && d.poro[i] > 0.
                    && d.poro[i] <= 1.
                    && d.permx[i] > 0.
                    && d.permy[i] > 0.
                    && d.permz[i] > 0.,
                "invalid ACTNUM, porosity or permeability in active cell",
            )?;
            if explicit {
                require(
                    d.pressure[i] > 0.
                        && d.sgas[i] >= 0.
                        && d.swat[i] >= 0.
                        && d.sgas[i] + d.swat[i] <= 1.
                        && (!live || d.rs[i] >= 0.),
                    "invalid explicit initial state",
                )?;
            } else if vap {
                require(
                    d.tops[i] + 0.5 * d.dz[i] < d.equil[4],
                    "VAPOIL requires all active cell centers above the initial gas-oil contact",
                )?;
            } else {
                require(
                    d.tops[i] + 0.5 * d.dz[i] >= d.equil[4],
                    "initial gas cap unsupported",
                )?;
                require(
                    self.seen.contains("WATER") || d.tops[i] + 0.5 * d.dz[i] <= d.equil[2],
                    "water contact intersects a model without WATER",
                )?;
                if let Some(&sw) = d.swatinit.get(i) {
                    require((0.0..=1.0).contains(&sw) && (!capillary || sw<=d.swof[0][0]),
                        "invalid SWATINIT or capillary scaling above connate saturation unsupported")?;
                }
            }
        }
        require(d.actnum.contains(&1.), "no active cells")?;
        for w in d.wells.iter_mut().chain(d.controls.values_mut().flatten()) {
            // Continuous COMPDAT ranges can cross inactive layers.
            w.cells.retain(|&i| d.actnum[i] == 1.);
            require(
                !w.cells.is_empty() && w.bhp > 0.,
                &format!("missing control or invalid completion for {}", w.name),
            )?;
            w.cells.sort_unstable();
            if w.depth < 0. {
                let c = w.cells[0];
                w.depth = d.tops[c] + 0.5 * d.dz[c];
            }
        }
        Ok(self.d)
    }
}

pub fn read_deck(path: &str) -> Result<Deck, String> {
    let mut parser = Parser::default();
    parser.d.drsdt = f64::INFINITY;
    parser.include(Path::new(path))?;
    parser.finish().map_err(|e| format!("{path}: {e}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = "
RUNSPEC
DIMENS
 2 1 2 /
FIELD
OIL
WATER
GAS
DISGAS
GRID
DX 4*100 /
DY 4*75 /
DZ 2*5 2*10 /
BOX 1 2 1 1 1 1 /
TOPS 500 505 /
ENDBOX
PORO 4*0.2 /
PERMX 4*20 /
COPY
 PERMX PERMY /
 PERMX PERMZ /
/
MULTIPLY
 PERMZ 1D-1 /
/
EQUALS
 ACTNUM 0 2 2 2* 2 2 /
/
PROPS
PVTW 15 1 0.00001 1 * /
ROCK 15 0.00001 /
DENSITY 45 62 0.05 /
PVTO
 0 15 1 1 /
 1 2000 1.2 0.9 3500 1.15 1.0 /
/
PVDG 15 150 0.01 5000 0.5 0.03 /
SWOF 0.1 0 1 0 1 1 0 0 /
SLGOF 0.1 1 0 0 1 0 1 0 /
SOLUTION
PRESSURE 4*3000 /
SWAT 4*0.1 /
SGAS 4*0 /
RS 4*1 /
SUMMARY
BPR
 1 1 1 /
 1 1 2 /
/
BGSAT
 1 1 2 /
/
SCHEDULE
WELSPECS
 'P1' G 1 1 1* OIL /
 'I' G 2 1 507 GAS /
/
COMPDAT
 'P1' 2* 1 2 OPEN 2* 0.5 /
 'I' 2* 1 1 OPEN * 3.5 0.75 /
/
WCONPROD
 'P*' OPEN ORAT 100 4* 500 /
/
WCONINJE
 'I' GAS OPEN RATE 450 * 4000 /
/
TSTEP 2*5 /
WCONPROD
 'P1' OPEN BHP 5* 1200 /
/
TSTEP 10 /
END
";

    fn parse(s: &str) -> Parse<Deck> {
        let mut p = Parser::default();
        p.d.drsdt = f64::INFINITY;
        p.source(s, Path::new("tiny.DATA"))?;
        p.finish()
    }

    #[test]
    fn geometry_controls_and_explicit_state() {
        let d = parse(SAMPLE).unwrap();
        assert_eq!(d.actnum, [1., 1., 1., 0.]);
        assert_eq!(d.tops, [500., 505., 505., 510.]);
        assert_eq!(d.permz, [2.; 4]);
        assert_eq!(d.sgas, [0.; 4]);
        assert_eq!(d.sgof[0], [0., 0., 1., 0.]);
        assert_eq!(d.blocks, [1, 3]);
        assert_eq!(d.tstep, [5., 5., 10.]);
        assert_eq!(d.wells[0].cells, [0, 2]);
        assert_eq!(d.wells[0].depth, 502.5);
        assert_eq!(d.wells[0].rate, 100.);
        assert_eq!(d.wells[1].wi, 3.5);
        assert!(d.controls[&2][0].rate.is_infinite());
        assert_eq!(d.controls[&2][0].bhp, 1200.);
        assert_eq!(d.controls[&2][1].rate, 450.);
    }

    #[test]
    fn first_bad_record_fails_with_context() {
        for (old, new, reason) in [
            ("4*100", "3*100", "expected 4 entries"),
            ("2*10", "999999999*10", "repeat count"),
            ("DY 4*75", "DY 4*NaN", "finite number"),
            ("'I' GAS OPEN RATE 450 * 4000", "'I'", "WCONINJE"),
            ("'P1' 2* 1 2", "'P1' 2* 1 3", "completion out of range"),
            ("WATER", "WATER\nVAPOIL", "VAPOIL"),
            ("3500 1.15 1.0", "", "PVTO"),
            ("5000 0.5 0.03", "15 0.5 0.03", "axis must increase"),
            ("TSTEP 10", "TSTEP -1", "positive timestep"),
            ("1 1 2 /\n/\nBGSAT", "1 1 3 /\n/\nBGSAT", "summary block"),
        ] {
            let err = parse(&SAMPLE.replace(old, new)).unwrap_err();
            assert!(err.contains(reason), "{old} -> {new} produced {err}");
        }
    }

    #[test]
    fn family_ii_preserves_oil_knots() {
        let phase = vec![vec![0., 0., 0.], vec![0.8, 1., 0.]];
        let oil = vec![vec![0., 0., 0.], vec![0.4, 0.2, 0.1], vec![0.8, 1., 1.]];
        let gas = combine(&phase, &oil, 0.8, 2);
        assert_eq!(gas[1], [0.4, 0.5, 0.1, 0.]);
    }

    #[test]
    fn wet_gas_requires_descending_rv_and_all_gas_start() {
        let s = SAMPLE
            .replace("DISGAS", "DISGAS\nVAPOIL")
            .replace(
                "PVDG 15 150 0.01 5000 0.5 0.03 /",
                "PVTG\n15 0.01 150 0.01 /\n5000 0.1 0.5 0.03 0 0.4 0.02 /\n/",
            )
            .replace(
                "PRESSURE 4*3000 /\nSWAT 4*0.1 /\nSGAS 4*0 /\nRS 4*1 /",
                "EQUIL 600 3000 600 0 600 0 0 0 0 /",
            )
            .replace("ORAT 100 4*", "GRAT 2* 500 2*")
            .replace("RATE 450", "RATE 0");
        let d = parse(&s).unwrap();
        assert_eq!(d.wells[0].phase, "GAS");
        assert_eq!(d.wells[0].rate, 500.);
        assert_eq!(d.wells[1].rate, 0.);
        assert_eq!(d.pvtg[1], [5000., 0.1, 0.5, 0.03, 0., 0.4, 0.02]);
        assert!(parse(&s.replace("0 0.4 0.02", "0.2 0.4 0.02")).is_err());
        assert!(parse(&s.replace("600", "505")).is_err());
        assert!(parse(&s.replace("VAPOIL", "")).is_err());
        assert!(parse(&s.replace("GRAT 2*", "GRAT 1 1*")).is_err());
    }

    #[test]
    fn leap_days_and_mixed_schedule() {
        let s = SAMPLE
            .replace("RUNSPEC", "RUNSPEC\nSTART 27 FEB 2000 /")
            .replace(
                "TSTEP 2*5 /",
                "TSTEP 0.5 /\nDATES\n1 MAR 2000 /\n1 MAR 2000 '12:00' /\n/",
            );
        let d = parse(&s).unwrap();
        assert_eq!(d.tstep, [0.5, 2.5, 0.5, 10.]);
        assert!(d.controls.contains_key(&3));
        assert!(calendar_day(&["29", "FEB", "1900"]).is_err());
        assert!(parse(&s.replace("12:00", "00:00")).is_err());
    }

    #[test]
    fn tuning_before_first_step() {
        let with_tuning =
            |args: &str| parse(&SAMPLE.replace("SCHEDULE", &format!("SCHEDULE\nTUNING\n{args}")));
        assert_eq!(with_tuning("/ / /").unwrap().tuning, None);
        assert_eq!(
            with_tuning("1* 30 / / 2* 8 /").unwrap().tuning,
            Some(Tuning {
                max_dt: 30.,
                max_linear: 8,
                ..Default::default()
            })
        );
        for args in [
            "4 2 5 / / /",
            "/ / 4 6 /",
            "/ / 2* 0 /",
            "/ 0.01 / /",
            "4* 1 / / /",
            "/ / /\nTUNING\n/ / /",
        ] {
            assert!(with_tuning(args).is_err(), "accepted {args}");
        }
        assert!(parse(&SAMPLE.replace("TSTEP 10", "TUNING\n2 / / /\nTSTEP 10")).is_err());
    }

    #[test]
    fn lexer_keeps_quoted_paths_and_wildcards() {
        let mut input = Input::new("'a/b--x' 'P*' 2* * 2*3 / -- comment");
        assert_eq!(
            input.record().unwrap(),
            ["a/b--x", "P*", "", "", "", "3", "3"]
        );
        assert!(Input::new("'incomplete").record().is_err());
        assert!(Input::new("1 2").record().is_err());
    }

    #[test]
    fn quarter_wells_with_inactive_layers_and_reservoir_rate() {
        let s = SAMPLE
            .replace("4*0.2", "0.2 1e-6 0 0.2")
            .replace("WCONINJE", "WPIMULT\n'P*' 0.25 5* /\n/\nWCONINJE")
            .replace("GAS OPEN RATE 450 *", "WAT OPEN RESV * 5000")
            .replace("SCHEDULE", "SCHEDULE\nTUNING\n0.1 5 / / 2* 40 * 12 /");
        let d = parse(&s).unwrap();
        assert_eq!(d.actnum, [1., 1., 0., 0.]);
        assert_eq!(d.wells[0].cells, [0]);
        assert_eq!(d.wells[0].mult, 0.25);
        assert_eq!(d.controls[&2][0].mult, 0.25);
        assert_eq!(d.wells[1].phase, "WATER");
        assert_eq!(d.wells[1].mult, 1.);
        assert_eq!(d.wells[1].rate, 5000.);
        assert!(d.wells[1].resv);
        assert_eq!(d.tuning.unwrap().max_linear, 40);
        assert!(parse(&s.replace("0.25 5*", "0.25 1 4*")).is_err());
        assert!(parse(&s.replace("WAT OPEN", "GAS OPEN")).is_err());
        assert!(parse(&s.replace("0.2 1e-6", "0 1e-6")).is_err());
    }

    #[test]
    #[ignore = "run python3 bench/fetch.py to install the pinned benchmark decks first"]
    fn opm_inputs() {
        let deck = |s: &str| read_deck(&format!(".data/{s}.DATA")).unwrap();
        let first = deck("spe1/SPE1CASE1");
        assert_eq!(first.drsdt, 0.);
        assert_eq!(first.tstep.iter().sum::<f64>(), 3650.);
        let second = deck("spe1/SPE1CASE2");
        assert!(second.drsdt.is_infinite());
        assert_eq!(second.blocks, [1, 300, 101, 201, 10, 110, 210, 100, 200]);
        for variant in ["SLGOF", "FAMII"] {
            let d = deck(&format!("spe1/SPE1CASE2_{variant}"));
            for row in &second.sgof {
                for col in [1, 2, 3] {
                    assert!((interp(&d.sgof, row[0], col) - row[col]).abs() < 1e-12);
                }
            }
        }
        assert_eq!(
            deck("spe1/SPE1CASE2_ACTNUM").actnum.iter().sum::<f64>(),
            278.
        );
        assert!(deck("spe1/SPE1CASE2_NOWELLS").wells.is_empty());
        assert_eq!(deck("spe1/SPE1CASE2_OILGAS").swof[0][0], 0.);
        for case in ["spe3/SPE3CASE1", "spe3/SPE3CASE2"] {
            let d = deck(case);
            assert_eq!(d.pvtg.len(), 9);
            assert!(d.pvdg.is_empty());
            assert_eq!(d.blocks, [304, 1, 81, 252, 73, 274]);
            assert_eq!(d.tstep.len(), 175);
            assert_eq!(d.wells[0].phase, "GAS");
            assert_eq!(d.wells[0].rate, 6200.);
            assert_eq!(d.controls[&115][1].rate, 0.);
            if case.ends_with('2') {
                assert_eq!(d.wells[1].rate, 5700.);
                assert_eq!(d.controls[&55][1].rate, 3700.);
            } else {
                assert_eq!(d.wells[1].rate, 4700.);
            }
        }
        let nine = deck("spe9/SPE9");
        assert_eq!(
            nine.tuning,
            Some(Tuning {
                initial_dt: 4.,
                max_dt: 60.,
                min_dt: 0.1,
                max_newton: 12,
                min_newton: 2,
                max_linear: 15
            })
        );
        assert_eq!(nine.wells.len(), 26);
        assert_eq!(nine.wells[0].cells.len(), 5);
        assert_eq!(nine.wells[1].rate, 1500.);
        assert_eq!(nine.controls[&30][1].rate, 100.);
        assert_eq!(nine.controls[&36][1].rate, 1500.);
        assert_eq!(nine.permz[100], 0.01 * nine.permx[100]);
        let ten = deck("spe10/SPE10-MOD01-01");
        assert!(ten.pvto.is_empty());
        assert_eq!(ten.wells[0].cells.len(), 20);
        assert_eq!(ten.tstep.len(), 800);
    }
}
