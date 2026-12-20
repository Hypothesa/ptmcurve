//! Smooth curves with honest uncertainty for sparse phosphoproteomics time series.
//!
//! Phosphoproteomics time courses usually have 2–3 time points per site.
//! `phospho-velocity` fits a Gaussian process to each (site, condition)
//! series. It reports the posterior mean, SD, full covariance and sample
//! curves on a time grid, and the time derivative (velocity) from the same
//! posterior. It never imputes, drops or alters observations silently, and
//! it says where an estimate rests on data and where on the prior.
//!
//! # Quick start
//!
//! ```no_run
//! use phospho_velocity::{bundle, data::Warp, design, ingest, smooth};
//! use std::path::Path;
//!
//! # fn main() -> phospho_velocity::Result<()> {
//! let path = Path::new("Phospho (STY)Sites.txt");
//! // 1. Detect the tool and read the canonical table (no configuration).
//! let ing = ingest::read(path)?;
//! // 2. Condition / replicate / time per sample: SDRF, a design table, or
//! //    unambiguous sample names; otherwise an error asking for a table.
//! let design = design::resolve(&ing.samples, path, Some(Path::new("design.csv")))?;
//! // 3. Group into series and smooth with pooled empirical-Bayes hyperparameters.
//! let ds = ingest::to_dataset(&ing, &design, "my-dataset", Warp::Identity)?;
//! let res = smooth::smooth(&ds, &smooth::SmoothOptions::default())?;
//! // 4. Plain CSV + metadata.json.
//! bundle::write_bundle("out", &ds, &res)?;
//! # Ok(()) }
//! ```
//!
//! The same pipeline is available as the `phospho-velocity` command (feature
//! `cli`): `inspect`, `convert` and `smooth`.
//!
//! # Guide
//!
//! * [`guide::model`]: the statistical model, end to end, with references;
//! * [`guide::limitations`]: what the numbers do and do not mean;
//! * [`guide::deviations`]: changes from the Python package and the bugs fixed.
//!
//! # Features
//!
//! | feature | default | adds |
//! |---|---|---|
//! | `xlsx` | yes | reading `.xlsx` / `.xls` / `.ods` (calamine) |
//! | `parquet` | yes | reading `.parquet` (arrow / parquet, pure Rust) |
//! | `bayes` | no | hierarchical full-Bayes mode, NUTS via `nuts-rs` (module `bayes`) |
//! | `cli` | no | the `phospho-velocity` binary (clap) |
#![deny(missing_docs)]
#![deny(rustdoc::broken_intra_doc_links)]

/// Long-form documentation.
pub mod guide {
    #[doc = include_str!("../docs/model.md")]
    pub mod model {}
    #[doc = include_str!("../docs/limitations.md")]
    pub mod limitations {}
    #[doc = include_str!("../docs/deviations.md")]
    pub mod deviations {}
}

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
