//! Fully implicit FIELD black oil and METRIC corner-point history simulation.
mod amg;
pub mod corner;
pub mod deck;
mod fluid;
mod linear;
mod model;
mod well;

pub use model::{coupling, simulate, Options, Report, Stats};

#[cfg(feature = "cuda")]
pub mod accelerated;

#[cfg(feature = "cuda")]
pub mod blackoil;
#[cfg(any(test, feature = "cuda"))]
mod gpu_aggregation;
#[cfg(any(test, feature = "cuda"))]
mod gpu_fluid;
pub mod output;
