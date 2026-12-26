//! Cartesian, fully implicit black-oil simulation in FIELD units.
pub mod deck;
mod fluid;
mod linear;
mod model;
mod well;

pub use model::{simulate, Options, Report, Stats};
