//! Smooth curves with honest uncertainty for sparse phosphoproteomics time series.
#![deny(missing_docs)]

#[cfg(feature = "bayes")]
pub mod bayes;
pub mod bundle;
pub mod data;
pub mod design;
pub mod error;
pub mod gp;
pub mod hyper;
pub mod ingest;
pub mod kernel;
mod linalg;
pub mod sdrf;
pub mod shapes;
pub mod smooth;

pub use error::{Error, Result};
