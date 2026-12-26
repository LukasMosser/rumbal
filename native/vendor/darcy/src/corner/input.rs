//! Day-zero Eclipse input. Share the tokenizer and run-length checks with the
//! time-dependent simulator, but keep metric arrays and regional PVT separate.
use crate::deck::{num, Input as Tokens};
use std::{collections::HashMap, path::Path};

type Result<T> = std::result::Result<T, String>;

#[derive(Default, Debug)]
pub struct Input {
    pub dims: [usize; 3],
    /// Global properties, plus COORD (per pillar) and ZCORN (per corner).
    pub arrays: HashMap<String, Vec<f64>>,
    /// Expanded records. An empty row separates tables, '*' denotes a default.
    pub keywords: HashMap<String, Vec<Vec<String>>>,
}

impl Input {
    pub fn field(&self, name: &str) -> Result<&[f64]> {
        self.arrays
            .get(name)
            .map(Vec::as_slice)
            .ok_or_else(|| format!("missing {name}"))
    }
    pub fn records(&self, name: &str) -> Result<&[Vec<String>]> {
        self.keywords
            .get(name)
            .map(Vec::as_slice)
            .ok_or_else(|| format!("missing {name}"))
    }
    /// Load a trusted deck, expanding INCLUDE relative to its parent directory.
    /// Only the static sections through SOLUTION are consumed.
    pub fn read(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let mut p = Parser::default();
        p.read(path, 0)?;
        if p.in_box {
            return Err("unterminated BOX".into());
        }
        let mut d = p.data;
        if !d.keywords.contains_key("METRIC") {
            return Err("corner-point initialization requires METRIC".into());
        }
        let n = cell_count(d.dims)?;
        for (name, value) in [
            ("ACTNUM", 1.),
            ("NTG", 1.),
            ("MULTZ", 1.),
            ("FLUXNUM", 1.),
            ("SATNUM", 1.),
            ("PVTNUM", 1.),
            ("EQLNUM", 1.),
        ] {
            d.arrays
                .entry(name.into())
                .or_insert_with(|| vec![value; n]);
        }
        Ok(d)
    }
}

fn cell_count(dims: [usize; 3]) -> Result<usize> {
    dims.into_iter()
        .try_fold(1usize, usize::checked_mul)
        .filter(|n| (1..=4_000_000).contains(n))
        .ok_or_else(|| "invalid or missing DIMENS".into())
}

fn index(word: &str) -> Result<usize> {
    word.parse::<usize>()
        .map_err(|_| format!("expected integer, got {word}"))
}

fn bounds(dims: [usize; 3], row: &[String]) -> Result<[(usize, usize); 3]> {
    if row.len() > 6 {
        return Err("too many range indices".into());
    }
    let mut out = [(0, 0); 3];
    for (i, n) in dims.into_iter().enumerate() {
        let get = |j, default| match row.get(j).map(String::as_str) {
            None | Some("*") => Ok(default),
            Some(v) => index(v),
        };
        let a = get(2 * i, 1)?;
        let b = get(2 * i + 1, n)?;
        if a == 0 || b < a || b > n {
            return Err(format!("invalid bounds {a}..{b} for axis of size {n}"));
        }
        out[i] = (a - 1, b);
    }
    Ok(out)
}

fn record(src: &mut Tokens<'_>) -> Result<Vec<String>> {
    let row = src.record()?;
    src.skip_annotation();
    Ok(row
        .into_iter()
        .map(|s| if s.is_empty() { "*".into() } else { s.into() })
        .collect())
}

#[derive(Default)]
struct Parser {
    data: Input,
    done: bool,
    in_box: bool,
}

impl Parser {
    fn read(&mut self, path: &Path, depth: usize) -> Result<()> {
        if depth > 32 {
            return Err("too many nested INCLUDE files".into());
        }
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut src = Tokens::new(&text);
        while !self.done {
            let Some((line, word)) = src.next()? else {
                break;
            };
            let key = word.to_ascii_uppercase();
            self.keyword(&key, &mut src, path, depth)
                .map_err(|e| format!("{}:{line} {key}: {e}", path.display()))?;
        }
        Ok(())
    }

    fn keyword(
        &mut self,
        key: &str,
        src: &mut Tokens<'_>,
        path: &Path,
        depth: usize,
    ) -> Result<()> {
        let mut rows = Vec::new();
        match key {
            "SUMMARY" | "SCHEDULE" | "END" => {
                self.done = true;
                return Ok(());
            }
            "INCLUDE" => {
                let file = record(src)?;
                if file.len() != 1 {
                    return Err("expected one include path".into());
                }
                return self.read(&path.with_file_name(&file[0]), depth + 1);
            }
            "RUNSPEC" | "GRID" | "PROPS" | "EDIT" | "REGIONS" | "SOLUTION" | "METRIC" | "OIL"
            | "GAS" | "WATER" | "DISGAS" | "VAPOIL" | "NEWTRAN" | "NOECHO" | "ECHO" | "INIT"
            | "UNIFIN" | "UNIFOUT" | "NOSIM" => {}
            "DIMENS" | "SPECGRID" => {
                let row = record(src)?;
                if row.len() < 3 {
                    return Err("expected three dimensions".into());
                }
                let dims = [index(&row[0])?, index(&row[1])?, index(&row[2])?];
                cell_count(dims)?;
                if self.data.dims != [0; 3] && dims != self.data.dims {
                    return Err("DIMENS and SPECGRID disagree".into());
                }
                if key == "SPECGRID"
                    && row
                        .get(4)
                        .is_some_and(|v| v != "*" && !v.eq_ignore_ascii_case("F"))
                {
                    return Err("radial or cylindrical grid is unsupported".into());
                }
                self.data.dims = dims;
                rows.push(row);
            }
            "BOX" => {
                let b = bounds(self.data.dims, &record(src)?)?;
                if self.in_box || b != self.data.dims.map(|n| (0, n)) {
                    return Err("only full-grid BOX is supported".into());
                }
                self.in_box = true;
            }
            "ENDBOX" => {
                if !self.in_box {
                    return Err("missing BOX".into());
                }
                self.in_box = false;
            }
            "COORD" | "ZCORN" | "ACTNUM" | "PORO" | "PERMX" | "PERMY" | "PERMZ" | "NTG"
            | "MULTZ" | "FLUXNUM" | "EQLNUM" | "FIPNUM" | "SATNUM" | "PVTNUM" | "SWATINIT"
            | "SWL" | "SWU" | "SGL" | "SGU" => {
                let n = cell_count(self.data.dims)?;
                let [nx, ny, _] = self.data.dims;
                let size = match key {
                    "COORD" => 6 * (nx + 1) * (ny + 1),
                    "ZCORN" => 8 * n,
                    _ => n,
                };
                let mut a = Vec::with_capacity(size);
                let count = src.runs(|start, count, s| {
                    if start + count > size {
                        return Err(format!("more than {size} values"));
                    }
                    let v = if s.is_empty() && matches!(key, "MULTZ" | "NTG" | "ACTNUM") {
                        1.
                    } else {
                        num(s)?
                    };
                    a.resize(start + count, v);
                    Ok(())
                })?;
                src.skip_annotation();
                if count != size {
                    return Err(format!("expected {size} values, got {count}"));
                }
                self.data.arrays.insert(key.into(), a);
                return Ok(());
            }
            "COPY" | "MULTIPLY" | "ADD" | "EQUALS" => {
                loop {
                    let row = record(src)?;
                    if row.is_empty() {
                        break;
                    }
                    self.edit(key, &row)?;
                }
                return Ok(());
            }
            "MULTREGT" | "MULTFLT" | "FAULTS" | "TRACER" | "THPRES" | "PVTO" | "PVTG" => {
                let tables = if matches!(key, "PVTO" | "PVTG") {
                    self.count("TABDIMS", 1)?
                } else {
                    1
                };
                for _ in 0..tables {
                    loop {
                        let r = record(src)?;
                        let end = r.is_empty();
                        rows.push(r);
                        if end {
                            break;
                        }
                    }
                }
            }
            "ROCK" | "PVTW" | "DENSITY" | "EQUIL" | "RSVD" | "SWOF" | "SGOF" => {
                let count = match key {
                    "EQUIL" | "RSVD" => self.count("EQLDIMS", 0)?,
                    "SWOF" | "SGOF" => self.count("TABDIMS", 0)?,
                    _ => self.count("TABDIMS", 1)?,
                };
                for _ in 0..count {
                    rows.push(record(src)?);
                }
            }
            "GRIDOPTS" | "ENDSCALE" | "SATOPTS" | "START" | "EQLDIMS" | "EQLOPTS" | "REGDIMS"
            | "TRACERS" | "WELLDIMS" | "TABDIMS" | "VFPIDIMS" | "VFPPDIMS" | "FAULTDIM"
            | "NSTACK" | "GRIDFILE" | "MAPAXES" | "MESSAGES" | "PINCH" | "MINPV" | "SCALECRS"
            | "EHYSTR" | "RPTPROPS" | "RPTRST" | "RPTSOL" => rows.push(record(src)?),
            _ if key.starts_with("TVDPF") => rows.push(record(src)?),
            _ => return Err("unsupported day-zero keyword".into()),
        }
        self.data
            .keywords
            .entry(key.into())
            .or_default()
            .extend(rows);
        Ok(())
    }
    fn count(&self, name: &str, i: usize) -> Result<usize> {
        match self
            .data
            .keywords
            .get(name)
            .and_then(|r| r.first())
            .and_then(|r| r.get(i))
            .map(String::as_str)
        {
            None | Some("*") => Ok(1),
            Some(v) => index(v),
        }
    }
    fn edit(&mut self, key: &str, row: &[String]) -> Result<()> {
        if row.len() < 2 {
            return Err("expected property and operand".into());
        }
        let n = cell_count(self.data.dims)?;
        let [nx, ny, _] = self.data.dims;
        let [(x0, x1), (y0, y1), (z0, z1)] = bounds(self.data.dims, &row[2..])?;
        let (source, target, value) = if key == "COPY" {
            let source = self.data.field(&row[0].to_ascii_uppercase())?;
            if source.len() != n {
                return Err("invalid COPY source".into());
            }
            (Some(source.to_vec()), row[1].to_ascii_uppercase(), 0.)
        } else {
            (None, row[0].to_ascii_uppercase(), num(&row[1])?)
        };
        if !matches!(
            target.as_str(),
            "MULTZ"
                | "PERMX"
                | "PERMY"
                | "PERMZ"
                | "PORO"
                | "NTG"
                | "ACTNUM"
                | "SATNUM"
                | "PVTNUM"
                | "IMBNUM"
                | "FIPNUM"
                | "EQLNUM"
                | "FLUXNUM"
                | "SWATINIT"
                | "SGU"
                | "SGL"
                | "SWL"
                | "SWU"
                | "SWCR"
                | "SGCR"
                | "SOWCR"
                | "SOGCR"
                | "ISWL"
                | "ISWU"
                | "ISGL"
                | "ISGU"
                | "ISGCR"
                | "ISWCR"
                | "ISOGCR"
                | "ISOWCR"
        ) {
            return Err(format!("unsupported property {target}"));
        }
        let default = match target.as_str() {
            "MULTZ" | "ACTNUM" | "NTG" => 1.,
            _ => f64::NAN,
        };
        let a = self
            .data
            .arrays
            .entry(target.clone())
            .or_insert_with(|| vec![default; n]);
        for k in z0..z1 {
            for j in y0..y1 {
                let start = nx * (j + ny * k);
                for (offset, entry) in a[start + x0..start + x1].iter_mut().enumerate() {
                    let i = start + x0 + offset;
                    *entry = match key {
                        "COPY" => source.as_ref().unwrap()[i],
                        "EQUALS" => value,
                        "ADD" => *entry + value,
                        "MULTIPLY" => *entry * value,
                        _ => unreachable!(),
                    };
                    if !entry.is_finite() {
                        return Err(format!("invalid or unset {target} at block {}", i + 1));
                    }
                }
            }
        }
        Ok(())
    }
}
