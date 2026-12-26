//! One FIELD to SI boundary. Rates and integrated volumes are separate.
use darcy::coupling::{Step, WellFlow};
use rumbal::tank::Components;
use serde::Serialize;

pub const FT: f64 = 0.3048;
pub const PSI: f64 = 0.45359237 * 9.80665 / (0.0254 * 0.0254);
pub const DAY: f64 = 86400.;
pub const STB: f64 = 0.158987294928;
pub const MSCF: f64 = 28.316846592;
pub fn amount([o, w, g]: [f64; 3]) -> Components {
    Components {
        oil: o * STB,
        water: w * STB,
        gas: g * MSCF,
    }
}
pub fn rate(q: [f64; 3]) -> Components {
    amount(q) * (1. / DAY)
}

#[derive(Debug, Serialize)]
pub struct Block {
    pub block: usize,
    pub pressure_pa: f64,
    pub so: f64,
    pub sw: f64,
    pub sg: f64,
    pub rs: f64,
    pub rv: f64,
}
#[derive(Debug, Serialize)]
pub struct Reservoir {
    pub inventory_sm3: Components,
    pub blocks: Vec<Block>,
    pub field_pressure_pa: f64,
}

impl Reservoir {
    pub(crate) fn read(s: &Step) -> Result<Self, String> {
        let mut blocks = vec![];
        for &(block, p, sw, sg, rs, rv) in &s.report.blocks {
            if !p.is_finite()
                || p <= 0.
                || !(0.0..=1.0).contains(&sw)
                || !(0.0..=1.0).contains(&sg)
                || sw + sg > 1. + 1e-12
                || !rs.is_finite()
                || rs < 0.
                || !rv.is_finite()
                || rv < 0.
            {
                return Err(format!("invalid native block state at {block}"));
            }
            blocks.push(Block {
                block,
                pressure_pa: p * PSI,
                so: (1. - sw - sg).max(0.),
                sw,
                sg,
                rs: rs * MSCF / STB,
                rv: rv * STB / MSCF,
            });
        }
        let inventory_sm3 = amount(s.inventory);
        if inventory_sm3
            .values()
            .iter()
            .any(|&v| !v.is_finite() || v < -1e-9)
        {
            return Err("invalid Darcy inventory".into());
        }
        Ok(Self {
            inventory_sm3,
            blocks,
            field_pressure_pa: s.report.pressure * PSI,
        })
    }
}
#[derive(Debug, Serialize)]
pub struct Well {
    pub injector: bool,
    pub phase: String,
    pub bhp_pa: f64,
    pub rate_sm3_s: Components,
    pub volume_sm3: Components,
    pub completions: Vec<Completion>,
}
#[derive(Debug, Serialize)]
pub struct Completion {
    pub block: usize,
    pub head_pa: f64,
    pub connection_m3: f64,
    pub rate_sm3_s: Components,
    pub volume_sm3: Components,
}
impl From<&WellFlow> for Well {
    fn from(w: &WellFlow) -> Self {
        Self {
            injector: w.injector,
            phase: w.phase.clone(),
            bhp_pa: w.bhp * PSI,
            rate_sm3_s: rate(w.rate),
            volume_sm3: amount(w.volume),
            completions: w
                .completions
                .iter()
                .map(|c| Completion {
                    block: c.block,
                    head_pa: c.head * PSI,
                    connection_m3: c.wi * STB * 0.001 / (DAY * PSI),
                    rate_sm3_s: rate(c.rate),
                    volume_sm3: amount(c.volume),
                })
                .collect(),
        }
    }
}
