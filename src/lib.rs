//! Smooth curves with calibrated uncertainty for sparse PTM time series.
//!
//! PTM time courses usually have 2–3 time points per site. `ptmcurve` fits
//! a Gaussian process to each (site, condition) series and reports the
//! curve: posterior mean and SD on a time grid, optionally the full
//! covariance and sample curves, and flags saying where an estimate rests
//! on data and where on the prior. The time derivative (velocity) comes from
//! the same posterior, as a by-product. It never imputes, drops or alters
//! observations silently.
//!
//! Nothing in the model is specific to phosphorylation: any PTM site time
//! series works, given as the canonical long table
//! ([`data::Dataset::read_table`]). The automatic readers in [`ingest`]
//! currently recognise phospho site reports.
//!
//! # Quick start
//!
//! ```no_run
//! use ptmcurve::{bundle, data::Warp, design, ingest, smooth};
//! use std::path::Path;
//!
//! # fn main() -> ptmcurve::Result<()> {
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
//! The same pipeline is available as the `ptmcurve` command (feature
//! `cli`): `inspect`, `convert` and `smooth`. Long runs report progress
//! through [`progress::Progress`] ([`smooth::smooth_with_progress`]).
//! With feature `plot` (part of `cli`), `plot::plot_bundle` draws a bundle
//! as SVG, PDF and one self-contained HTML page with a live length-scale
//! slider; `ptmcurve smooth` writes these into every bundle.
//!
//! # Guide
//!
//! * [`guide::model`]: the statistical model, end to end, with references;
//! * [`guide::limitations`]: what the numbers do and do not mean;
//! * [`guide::validation`]: benchmarks on five public time courses, a
//!   synthetic study with known curves, interactive result pages, and the
//!   dataset references;
//! * [`guide::deviations`]: changes from the Python package and the bugs fixed;
//! * [`guide::statistics`]: the statistics written with every run (on by
//!   default), their assumptions, and the gate every change must pass.
//!
//! # Features
//!
//! | feature | default | adds |
//! |---|---|---|
//! | `xlsx` | yes | reading `.xlsx` / `.xls` / `.ods` (calamine) |
//! | `parquet` | yes | reading `.parquet` (arrow / parquet, pure Rust) |
//! | `bayes` | no | hierarchical full-Bayes mode, NUTS via `nuts-rs` (module `bayes`) |
//! | `plot` | no | figures of a bundle: SVG, PDF and an HTML page with a live length-scale slider (module `plot`, charton; Rust ≥ 1.92) |
//! | `cli` | no | the `ptmcurve` binary (clap, tracing-subscriber, indicatif; includes `plot`) |
#![doc(
    html_logo_url = "https://raw.githubusercontent.com/bibymaths/ptmcurve/main/docs/assets/brand/logo.svg",
    html_favicon_url = "https://raw.githubusercontent.com/bibymaths/ptmcurve/main/docs/assets/brand/favicon.svg"
)]
#![deny(missing_docs)]
#![deny(rustdoc::broken_intra_doc_links)]

/// Long-form documentation.
pub mod guide {
    #[doc = include_str!("../docs/model.md")]
    pub mod model {}
    #[doc = include_str!("../docs/limitations.md")]
    pub mod limitations {}
    #[doc = include_str!("../docs/validation.md")]
    pub mod validation {}
    #[doc = include_str!("../docs/deviations.md")]
    pub mod deviations {}
    #[doc = include_str!("../docs/statistics.md")]
    pub mod statistics {}
    #[doc = include_str!("../docs/bundle.md")]
    pub mod bundle {}
    #[doc = include_str!("../docs/chronosptm_input.md")]
    pub mod chronosptm_input {}
}

#[cfg(feature = "bayes")]
pub mod bayes;
pub mod bundle;
pub mod data;
pub mod design;
pub mod error;
pub mod gp;
pub mod hyper;
pub mod identifiers;
pub mod ingest;
pub mod kernel;
mod linalg;
pub mod noise;
pub mod pipeline;
#[cfg(feature = "plot")]
pub mod plot;
pub mod progress;
pub mod sdrf;
pub mod shapes;
pub mod smooth;
pub mod stats;

pub use error::{Error, Result};
