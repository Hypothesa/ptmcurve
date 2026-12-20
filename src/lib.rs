//! Smooth curves with honest uncertainty for sparse phosphoproteomics time series.
#![deny(missing_docs)]

pub mod error;
pub mod gp;
pub mod kernel;
mod linalg;

pub use error::{Error, Result};
