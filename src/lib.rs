//! Cartesian, fully implicit black-oil simulation in FIELD units.
mod amg;
pub mod deck;
mod fluid;
mod linear;
mod model;
mod well;

pub use model::{simulate, Options, Report, Stats};

#[cfg(feature = "cuda")]
pub mod accelerated;

#[cfg(feature = "cuda")]
pub mod blackoil;
#[cfg(any(test, feature = "cuda"))]
mod gpu_aggregation;
#[cfg(any(test, feature = "cuda"))]
mod gpu_fluid;
pub mod output;
