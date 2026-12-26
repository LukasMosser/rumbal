//! Metric corner-point grid and black-oil history simulation.
//! Logical indices are zero-based with I fastest. Geometry is in metres.

pub mod connections;
pub mod equil;
mod geometry;
pub mod history;
mod input;
pub(crate) mod properties;
mod wells;

pub use geometry::{Cell, Grid};
pub use input::Input;

pub use connections::Connection;
pub use equil::State;

/// Static reservoir model. Connections reference logical IDs, so that they
/// remain meaningful when the active cells are reordered for a linear solve.
pub struct Reservoir {
    pub input: Input,
    pub grid: Grid,
    pub connections: Vec<Connection>,
}

impl Reservoir {
    /// Read metric static sections and assemble the positive-transmissibility graph.
    pub fn read(path: impl AsRef<std::path::Path>) -> Result<Self, String> {
        let input = Input::read(path)?;
        let grid = Grid::build(&input)?;
        let connections = connections::build(&input, &grid)?;
        Ok(Self {
            input,
            grid,
            connections,
        })
    }

    /// Compute the phase state and component volumes in active-cell order.
    /// No history steps or well operations are performed.
    pub fn initialize(&self) -> Result<Vec<State>, String> {
        equil::initialize(&self.input, &self.grid)
    }
}

/// Day-zero totals, in standard cubic metres except where noted.
#[derive(Clone, Copy, Default, Debug)]
pub struct Inventory {
    pub liquid_oil: f64,
    pub vaporized_oil: f64,
    pub water: f64,
    pub free_gas: f64,
    pub dissolved_gas: f64,
    /// Pore volume with the rock pressure correction, reservoir m³.
    pub pore_volume: f64,
    /// Oil pressure weighted by hydrocarbon pore volume, bar absolute.
    /// The value is absent for a completely water-filled region.
    pub pressure: Option<f64>,
}

impl Inventory {
    pub fn sum<'a>(states: impl IntoIterator<Item = &'a State>) -> Self {
        let mut out = Self::default();
        let mut hpv = 0.;
        let mut weighted = 0.;
        for s in states {
            out.liquid_oil += s.oil;
            out.vaporized_oil += s.vaporized_oil;
            out.water += s.water;
            out.dissolved_gas += s.dissolved_gas;
            out.free_gas += s.free_gas;
            out.pore_volume += s.pore_volume;
            let w = s.pore_volume * (1. - s.sw);
            hpv += w;
            weighted += s.pressure * w;
        }
        if hpv > 0. {
            out.pressure = Some(weighted / hpv);
        }
        out
    }
}
