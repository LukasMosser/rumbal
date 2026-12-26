//! Three-point drainage endpoints and Carlson nonwetting scanning curves.
use super::{c, Input, D};
use crate::fluid::Table;

pub(super) fn options(input: &Input) -> Result<bool, String> {
    let arg = |key: &str, index: usize| {
        input
            .keywords
            .get(key)?
            .first()?
            .get(index)
            .map(String::as_str)
    };
    if arg("SCALECRS", 0) != Some("YES")
        || !matches!(arg("ENDSCALE", 0), None | Some("*" | "NODIR"))
        || !matches!(arg("ENDSCALE", 1), None | Some("*" | "REVERS"))
    {
        return Err("requires nondirectional reversible scaling with SCALECRS YES".into());
    }
    let enabled = input.keywords.get("SATOPTS").is_some_and(|rows| {
        rows.iter()
            .flatten()
            .any(|s| s.eq_ignore_ascii_case("HYSTER"))
    });
    if enabled && (arg("EHYSTR", 1) != Some("0") || arg("EHYSTR", 4) != Some("KR")) {
        return Err("requires relative-permeability-only Carlson hysteresis (EHYSTR 0 KR)".into());
    }
    Ok(enabled)
}

#[derive(Clone, Copy)]
pub(super) struct Ends {
    pub(super) swl: f64,
    pub(super) swcr: f64,
    pub(super) sowcr: f64,
    pub(super) sgcr: f64,
    pub(super) sogcr: f64,
}

impl Ends {
    fn water(self) -> [f64; 3] {
        [self.swcr, 1. - self.sowcr, 1.]
    }
    fn oil_water(self) -> [f64; 3] {
        [self.swl, self.swcr, 1. - self.sowcr]
    }
    fn gas(self) -> [f64; 3] {
        [self.sgcr, 1. - self.swl - self.sogcr, 1. - self.swl]
    }
    fn oil_gas(self) -> [f64; 3] {
        [0., self.sgcr, 1. - self.swl - self.sogcr]
    }
    fn valid(self) -> bool {
        [self.swl, self.swcr, self.sowcr, self.sgcr, self.sogcr]
            .iter()
            .all(|s| (0.0..=1.).contains(s))
            && self.swl <= self.swcr
            && self.swcr < 1. - self.sowcr
            && self.sgcr < 1. - self.swl - self.sogcr
    }
}

pub(super) struct Curves {
    pub(super) ow: Table<3>,
    pub(super) go: Table<3>,
    pub(super) ends: Ends,
}

impl Curves {
    pub(super) fn new(ow: &[Vec<f64>], go: &[Vec<f64>]) -> Result<Self, String> {
        let parse = |rows: &[Vec<f64>]| {
            if rows
                .windows(2)
                .any(|r| r[0][1] > r[1][1] || r[0][2] < r[1][2])
                || rows[0][1] != 0.
                || rows.last().unwrap()[2] != 0.
            {
                return Err(
                    "requires monotone relative permeability with zero residual endpoints"
                        .to_string(),
                );
            }
            let critical = rows.iter().rev().find(|r| r[1] == 0.).unwrap()[0];
            let oil = rows.iter().find(|r| r[2] == 0.).unwrap()[0];
            let curve = Table(rows.iter().map(|r| (r[0], [r[1], r[2], r[3]])).collect());
            Ok((critical, oil, curve))
        };
        if ow.last().unwrap()[0] != 1. || go[0][0] != 0. || go.last().unwrap()[0] != 1. - ow[0][0] {
            return Err("requires SWU=1, SGL=0 and SGU=1-SWL in the saturation tables".into());
        }
        let swl = ow[0][0];
        let (swcr, sow, ow) = parse(ow)?;
        let (sgcr, sog, go) = parse(go)?;
        let ends = Ends {
            swl,
            swcr,
            sowcr: 1. - sow,
            sgcr,
            sogcr: 1. - swl - sog,
        };
        if !ends.valid() {
            return Err("invalid unscaled saturation endpoints".into());
        }
        Ok(Self { ow, go, ends })
    }
}

fn map(v: D, from: [f64; 3], to: [f64; 3]) -> D {
    if v.0 <= from[0] {
        return c(to[0]);
    }
    if v.0 >= from[2] {
        return c(to[2]);
    }
    let i = usize::from(v.0 >= from[1]);
    c(to[i]) + (v - c(from[i])) * ((to[i + 1] - to[i]) / (from[i + 1] - from[i]))
}

// The Carlson shift is the distance between the two curves at fixed
// permeability, evaluated at the historical nonwetting saturation maximum.
fn inverse(t: &Table<3>, value: f64, col: usize) -> f64 {
    let ascending = col == 0;
    let j =
        t.0.partition_point(|(_, v)| {
            if ascending {
                v[col] < value
            } else {
                v[col] > value
            }
        })
        .clamp(1, t.0.len() - 1);
    let (x0, y0) = t.0[j - 1];
    let (x1, y1) = t.0[j];
    if y1[col] == y0[col] {
        return x0;
    }
    x0 + (x1 - x0) * ((value - y0[col]) / (y1[col] - y0[col])).clamp(0., 1.)
}

pub(super) struct Scaling {
    pub(super) drainage: usize,
    pub(super) imb: usize,
    pub(super) hysteresis: bool,
    pub(super) drain: Ends,
    pub(super) wet: Ends,
    pub(super) pcow_scale: f64,
    pub(super) oil_shift: f64,
    pub(super) gas_shift: f64,
}

impl Scaling {
    pub(super) fn new(
        input: &Input,
        i: usize,
        curves: &[Curves],
        pcow_scale: f64,
        hysteresis: bool,
    ) -> Result<Self, String> {
        let get = |key: &str| {
            input
                .arrays
                .get(key)
                .and_then(|v| v.get(i).copied())
                .filter(|v| v.is_finite())
        };
        let idx = |key: &str| {
            get(key)
                .filter(|&v| v >= 1. && v <= curves.len() as f64 && v.fract() == 0.)
                .map(|v| v as usize - 1)
                .ok_or_else(|| format!("invalid {key} at block {}", i + 1))
        };
        let drainage = idx("SATNUM")?;
        let imb = if hysteresis && input.arrays.contains_key("IMBNUM") {
            idx("IMBNUM")?
        } else {
            drainage
        };
        let a = curves[drainage].ends;
        let b = curves[imb].ends;
        let swl = get("SWL").unwrap_or(a.swl);
        let drain = Ends {
            swl,
            swcr: get("SWCR").unwrap_or(a.swcr.max(swl)),
            sowcr: get("SOWCR").unwrap_or(a.sowcr),
            sgcr: get("SGCR").unwrap_or(a.sgcr),
            sogcr: get("SOGCR").unwrap_or(a.sogcr),
        };
        let wet = Ends {
            swl: get("ISWL").unwrap_or(b.swl),
            swcr: get("ISWCR").unwrap_or(b.swcr),
            sowcr: get("ISOWCR").unwrap_or(b.sowcr),
            sgcr: get("ISGCR").unwrap_or(b.sgcr),
            sogcr: get("ISOGCR").unwrap_or(b.sogcr),
        };
        if !drain.valid()
            || (hysteresis
                && (!wet.valid()
                    || get("ISWU").is_some_and(|s| s != 1.)
                    || get("ISGL").is_some_and(|s| s != 0.)
                    || get("ISGU").is_some_and(|s| (s - (1. - wet.swl)).abs() > 1e-9)))
        {
            return Err(format!("invalid scaled endpoints in block {}", i + 1));
        }
        Ok(Self {
            drainage,
            imb,
            hysteresis,
            drain,
            wet,
            pcow_scale,
            oil_shift: 0.,
            gas_shift: 0.,
        })
    }
    pub(super) fn reverse(&mut self, curves: &[Curves], max_oil: f64, max_gas: f64) {
        if !self.hysteresis {
            return;
        }
        let d = &curves[self.drainage];
        let w = &curves[self.imb];
        let so = 1. - max_oil;
        let krow =
            d.ow.eval(map(c(so), self.drain.oil_water(), d.ends.oil_water()), true)[1].0;
        let kg =
            d.go.eval(map(c(max_gas), self.drain.gas(), d.ends.gas()), true)[0].0;
        let wet_oil = inverse(&w.ow, krow, 1);
        let wet_gas = inverse(&w.go, kg, 0);
        self.oil_shift = map(c(wet_oil), w.ends.oil_water(), self.wet.oil_water()).0 - so;
        self.gas_shift = map(c(wet_gas), w.ends.gas(), self.wet.gas()).0 - max_gas;
    }

    pub(super) fn eval(
        &self,
        curves: &[Curves],
        sw: D,
        sg: D,
        max_oil: f64,
        max_gas: f64,
    ) -> [D; 4] {
        let d = &curves[self.drainage];
        let w = &curves[self.imb];
        let sl = self.drain.swl;
        let pc_sw = c(d.ends.swl) + (sw - c(sl)) * ((1. - d.ends.swl) / (1. - sl));
        let pc = d.ow.eval(pc_sw, true)[2] * self.pcow_scale;
        let krw = d.ow.eval(map(sw, self.drain.water(), d.ends.water()), true)[0];
        let krg = if !self.hysteresis || sg.0 >= max_gas {
            d.go.eval(map(sg, self.drain.gas(), d.ends.gas()), true)[0]
        } else {
            w.go.eval(
                map(sg + c(self.gas_shift), self.wet.gas(), w.ends.gas()),
                true,
            )[0]
        };
        let excess = if sw.0 > sl { sw - c(sl) } else { c(0.) };
        let moving = excess + sg;
        let fluid = moving + c(sl);
        let krow = if !self.hysteresis || fluid.0 <= 1. - max_oil {
            d.ow.eval(map(fluid, self.drain.oil_water(), d.ends.oil_water()), true)[1]
        } else {
            w.ow.eval(
                map(
                    fluid + c(self.oil_shift),
                    self.wet.oil_water(),
                    w.ends.oil_water(),
                ),
                true,
            )[1]
        };
        let krog =
            d.go.eval(map(moving, self.drain.oil_gas(), d.ends.oil_gas()), true)[1];
        let avg = (krog + krow) * 0.5;
        let kro = if moving.0 <= 5e-6 {
            avg
        } else {
            let mix = (excess * krow + sg * krog) / moving;
            if moving.0 >= 1e-5 {
                mix
            } else {
                let weight = (moving - c(5e-6)) * 2e5;
                avg + weight * (mix - avg)
            }
        };
        [kro, krw, krg, pc]
    }
}
