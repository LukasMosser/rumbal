//! Implicit coupling between a black-oil reservoir and a gathering tree.
//!
//! Evaluate two operating decisions from the same accepted state.
//!
//! ```
//! use rumbal::Case;
//! let Case::Production(model) =
//!     serde_json::from_str(include_str!("../../examples/production.json")).unwrap()
//! else { unreachable!() };
//! let mut base = model.start().unwrap();
//! base.advance(&model.schedule[0]).unwrap();
//! let mut branch = base.clone();
//! let low = base.advance(&model.schedule[0]).unwrap();
//! let high = branch.advance(&model.schedule[1]).unwrap();
//! assert_eq!(low.time_s, high.time_s);
//! assert!(low.exported_sm3.oil > high.exported_sm3.oil);
//! ```

mod completion;
pub use completion::{Completion, CompletionRates, CompletionReport};
mod integrated;
pub use integrated::{
    Mode, Period, Production, ProductionReport, Simulator, Step, Well, PRESSURE_TOLERANCE_PA,
};
mod matching;
pub(crate) use matching::pressure_iteration;
pub use matching::{match_pressures, PressureMatch, PressureTrial};
