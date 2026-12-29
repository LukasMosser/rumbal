//! Reproducible production models. Pressures are absolute and quantities are SI.
//! All calculation paths are usable without the CLI or a filesystem.
//!
//! ```
//! use rumbal::{Case, Report};
//! let model: Case = serde_json::from_str(include_str!("../examples/network.json")).unwrap();
//! let Report::Network(report) = model.run().unwrap() else { unreachable!() };
//! let last = report.states.last().unwrap();
//! assert_eq!(last.time_s, 7.0 * 86400.0);
//! assert!(last.balance_error_m3.abs() < 1e-6);
//! ```
pub mod gas;
pub mod gathering;
pub mod history;
pub mod inventory;
pub mod liquid;
pub mod multiphase;
pub mod network;
pub mod oil;
pub mod optimizer;
pub mod production;
pub mod riser;
pub mod strict_json;
pub mod surface;
pub mod surge;
pub mod tank;
pub mod transient;

use serde::{Deserialize, Serialize};

pub const SCHEMA_VERSION: u32 = 1;

fn check_version(version: u32) -> Result<(), String> {
    if version == SCHEMA_VERSION {
        Ok(())
    } else {
        Err(format!(
            "unsupported schema_version {version}, expected {SCHEMA_VERSION}"
        ))
    }
}

fn positive(name: &str, value: f64) -> Result<(), String> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(format!("{name} must be finite and positive"))
    }
}

macro_rules! cases {
    ($($kind:ident($input:ty, $output:ty)),* $(,)?) => {
        /// The same tagged model accepted on standard input.
        #[derive(Debug, Serialize, Deserialize)]
        #[serde(tag = "kind", rename_all = "snake_case")]
        pub enum Case { $( $kind($input) ),* }

        #[derive(Debug, Serialize)]
        #[serde(tag = "kind", rename_all = "snake_case")]
        pub enum Report { $( $kind($output) ),* }

        impl Case {
            pub fn validate(&self) -> Result<(), String> {
                match self { $( Self::$kind(case) => case.validate() ),* }
            }

            pub fn run(&self) -> Result<Report, String> {
                match self { $( Self::$kind(case) => case.run().map(Report::$kind) ),* }
            }
        }
    };
}

cases! {
    Optimize(Box<optimizer::Optimize>,optimizer::OptimizeReport),
    HistoryMatch(history::HistoryMatch,history::MatchReport),
    MultiphaseSurface(surface::MultiphaseSurface,surface::SurfaceReport),
    Surface(surface::Surface,surface::SurfaceReport),
    Production(production::Production,production::ProductionReport),
    MultiphaseLift(multiphase::MultiphaseLift, multiphase::Traverse),
    Gathering(gathering::Gathering,gathering::GatheringReport),
    CompletionRates(production::CompletionRates,production::CompletionReport),
    ConnectedBlackOil(tank::connected::ConnectedBlackOil, tank::connected::ConnectedReport),
    BlackOil(tank::BlackOil, tank::TankReport),
    OilBalance(oil::OilBalance, oil::OilBalanceReport),
    Network(network::Network, network::NetworkReport),
    Gas(gas::Gas, gas::GasReport),
    GasHistory(gas::GasHistory, gas::GasHistoryReport),
    Lift(liquid::Lift, liquid::LiftReport),
    Well(liquid::Well, liquid::WellReport),
}
