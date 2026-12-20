//! Progress reporting without dependencies.
//!
//! Long operations ([`crate::smooth::smooth_with_progress`],
//! [`crate::hyper::fit_pooled_with_progress`]) call a [`Progress`] with a
//! [`ProgressUpdate`]: the stage, units done, the total if known, and how
//! many units did not converge so far. Calls can come from several threads
//! at once and arrive often (once per series); implementations should be
//! cheap and do their own rate limiting. Any `Fn(&ProgressUpdate) + Sync`
//! closure is a `Progress`; [`NoProgress`] ignores everything.
//!
//! The library itself never draws anything: rendering (bars, JSON lines) is
//! the caller's choice; the `ptmcurve` binary uses `indicatif`.

use serde::Serialize;

/// What is running.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Stage {
    /// Grouping observations into series; no total.
    Setup,
    /// Pooled hyperparameter fit; one unit per start
    /// ([`crate::hyper::START_FACTORS`]); `non_converged` counts starts that
    /// did not converge.
    HyperFit,
    /// Per-series posterior; one unit per series.
    Smooth,
}

/// One progress report.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct ProgressUpdate {
    /// Stage.
    pub stage: Stage,
    /// Units finished in this stage.
    pub done: u64,
    /// Units in this stage, if known.
    pub total: Option<u64>,
    /// Units in this stage that did not converge (so far).
    pub non_converged: u64,
}

/// Receives progress reports.
pub trait Progress: Sync {
    /// Called on every change; must be cheap.
    fn update(&self, u: &ProgressUpdate);
}

impl<F: Fn(&ProgressUpdate) + Sync> Progress for F {
    fn update(&self, u: &ProgressUpdate) {
        self(u)
    }
}

/// Ignores all reports.
#[derive(Debug, Clone, Copy, Default)]
pub struct NoProgress;

impl Progress for NoProgress {
    fn update(&self, _: &ProgressUpdate) {}
}
