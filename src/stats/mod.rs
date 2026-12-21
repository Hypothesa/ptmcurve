//! Statistics on a smoothing run: on by default, additive output.
//!
//! Two kinds of output, never mixed (see [`crate::guide::statistics`]):
//!
//! * **type A**, p-values with a stated reference distribution: the
//!   site-level log-likelihood ratio ([`llr`]), calibrated by simulation;
//! * **type B**, posterior probabilities from the GP.
//!
//! Statistics never change the smoothing numbers: they are computed from a
//! finished [`SmoothResult`] at its pooled hyperparameters. They are
//! reported for the run's one kernel; the program never loops over kernels.

pub mod contrast;
pub mod llr;
pub mod special;

use std::collections::HashMap;
use std::time::Instant;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::data::{Dataset, SeriesKey};
use crate::error::{Error, Result};
use crate::kernel::KernelKind;
use crate::smooth::{CLOSED_FORM_STATS_DISABLED, ScaleMode, SmoothResult};

pub use contrast::ContrastStats;
pub use llr::{LlrTest, llr_null, llr_test};

/// Default number of null simulations per design pattern, \\(B\\).
pub const DEFAULT_N_SIM: usize = 9999;

/// Reason recorded when statistics are switched off by the caller.
pub const STATS_OPTED_OUT: &str = "disabled by --no-stats (StatsOptions::disabled())";

/// Reason recorded in hierarchical mode: there is no single pooled set of
/// hyperparameters to calibrate against.
pub const HIERARCHICAL_STATS_DISABLED: &str = "statistics not validated for hierarchical mode";

/// Options of [`compute`]. The default is **enabled**.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StatsOptions {
    /// Compute statistics at all.
    pub enabled: bool,
    /// Null simulations per design pattern, \\(B\\) (default [`DEFAULT_N_SIM`]).
    pub n_sim: usize,
    /// Seed of the null simulations (default 0; each pattern derives its own
    /// seed from this one and the pattern, so results do not depend on the
    /// thread schedule).
    pub seed: u64,
    /// Reference time of the contrasts (original units); `None` = each
    /// series' earliest observed time.
    pub ref_time: Option<f64>,
}

impl Default for StatsOptions {
    fn default() -> Self {
        Self {
            enabled: true,
            n_sim: DEFAULT_N_SIM,
            seed: 0,
            ref_time: None,
        }
    }
}

impl StatsOptions {
    /// Statistics switched off (`--no-stats`).
    pub fn disabled() -> Self {
        Self {
            enabled: false,
            ..Self::default()
        }
    }
}

/// Whether statistics were computed.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum StatsStatus {
    /// Computed.
    Enabled,
    /// Not computed, with the reason.
    Disabled {
        /// Why.
        reason: String,
    },
}

/// Statistics of one series (same order as [`SmoothResult::series`]).
#[derive(Debug, Clone, PartialEq)]
pub struct SeriesStats {
    /// Identifier.
    pub key: SeriesKey,
    /// Finite observations.
    pub n_obs: usize,
    /// Distinct observed times.
    pub n_distinct_times: usize,
    /// Within-time residual degrees of freedom \\(\sum_t (n_t - 1)\\).
    pub d_resid: usize,
    /// Exactly 2 distinct times: the test is computed but has little power.
    pub low_power: bool,
    /// Log-likelihood ratio, GP over null (type A); `None` with fewer than 2
    /// distinct times.
    pub llr: Option<f64>,
    /// Its simulated p-value.
    pub p_llr: Option<f64>,
}

/// Output of [`compute`].
#[derive(Debug, Clone)]
pub struct Stats {
    /// Computed or not, and why.
    pub status: StatsStatus,
    /// Options used.
    pub options: StatsOptions,
    /// Kernel of the run the statistics belong to.
    pub kernel: KernelKind,
    /// Distinct design patterns simulated.
    pub n_patterns: usize,
    /// Wall-clock time of [`compute`], seconds.
    pub runtime_s: f64,
    /// Per series; empty when disabled.
    pub series: Vec<SeriesStats>,
    /// Per series and distinct observed time (series with at least 2
    /// distinct times), in series then time order; empty when disabled.
    pub contrasts: Vec<ContrastStats>,
}

impl Stats {
    fn disabled(opts: &StatsOptions, res: &SmoothResult, reason: &str) -> Self {
        Self {
            status: StatsStatus::Disabled {
                reason: reason.to_string(),
            },
            options: opts.clone(),
            kernel: res.hyper.kernel,
            n_patterns: 0,
            runtime_s: 0.0,
            series: Vec::new(),
            contrasts: Vec::new(),
        }
    }

    /// Whether statistics were computed.
    pub fn is_enabled(&self) -> bool {
        self.status == StatsStatus::Enabled
    }
}

/// Compute the statistics of a finished run. `ds` must be the dataset `res`
/// was smoothed from.
///
/// Disabled (not an error) when `opts.enabled` is false, under
/// [`ScaleMode::ClosedForm`] ([`CLOSED_FORM_STATS_DISABLED`]) and in
/// hierarchical mode ([`HIERARCHICAL_STATS_DISABLED`]).
pub fn compute(ds: &Dataset, res: &SmoothResult, opts: &StatsOptions) -> Result<Stats> {
    let started = Instant::now();
    if !opts.enabled {
        return Ok(Stats::disabled(opts, res, STATS_OPTED_OUT));
    }
    if res.options.scale == ScaleMode::ClosedForm {
        return Ok(Stats::disabled(opts, res, CLOSED_FORM_STATS_DISABLED));
    }
    #[cfg(feature = "bayes")]
    if matches!(res.options.hyper, crate::smooth::HyperMode::Hierarchical(_)) {
        return Ok(Stats::disabled(opts, res, HIERARCHICAL_STATS_DISABLED));
    }
    if opts.n_sim == 0 {
        return Err(Error::InvalidInput(
            "statistics need at least one null simulation".into(),
        ));
    }
    let series = ds.series();
    if series.len() != res.series.len()
        || series.iter().zip(&res.series).any(|(a, b)| a.key != b.key)
    {
        return Err(Error::InvalidInput(
            "statistics: the dataset is not the one the result was smoothed from".into(),
        ));
    }

    // Group testable series by design pattern; the null of a pattern is
    // simulated once and dropped after its series are scored.
    let mut groups: HashMap<Vec<u64>, Vec<usize>> = HashMap::new();
    for (i, s) in series.iter().enumerate() {
        if s.n_distinct_times >= 2 {
            groups.entry(llr::pattern_key(&s.data)).or_default().push(i);
        }
    }
    let mut groups: Vec<Vec<usize>> = groups.into_values().collect();
    groups.sort_unstable(); // deterministic order (by first member)
    let n_patterns = groups.len();
    let tested: Vec<Vec<(usize, LlrTest)>> = groups
        .par_iter()
        .map(|members| {
            let nm = llr::NullModel::new(
                &series[members[0]].data,
                res.hyper,
                res.replicate_noise,
                res.mean_model,
                opts.n_sim,
                opts.seed,
            )?;
            Ok(members
                .iter()
                .map(|&i| {
                    let l = nm.llr(&series[i].data.y);
                    (
                        i,
                        LlrTest {
                            llr: l,
                            p: nm.p_value(l),
                        },
                    )
                })
                .collect())
        })
        .collect::<Result<_>>()?;
    let mut llr_of: Vec<Option<LlrTest>> = vec![None; series.len()];
    for (i, t) in tested.into_iter().flatten() {
        llr_of[i] = Some(t);
    }

    // Contrasts and velocity probabilities (type B).
    let per: Vec<Vec<ContrastStats>> = series
        .par_iter()
        .enumerate()
        .map(|(i, s)| {
            if s.n_distinct_times < 2 {
                return Ok(Vec::new());
            }
            contrast::series_contrasts(
                i,
                s,
                ds.meta.warp,
                res.hyper,
                res.replicate_noise,
                res.mean_model,
                opts.ref_time,
            )
        })
        .collect::<Result<_>>()?;
    let mut contrasts: Vec<ContrastStats> = per.into_iter().flatten().collect();
    // Bayesian FDR per condition (one family per condition).
    let mut fam: std::collections::BTreeMap<&str, Vec<usize>> = Default::default();
    for (k, c) in contrasts.iter().enumerate() {
        fam.entry(series[c.series].key.condition.as_str())
            .or_default()
            .push(k);
    }
    for idx in fam.values() {
        contrast::bayes_fdr(&mut contrasts, idx);
    }

    let out = series
        .iter()
        .zip(llr_of)
        .map(|(s, t)| SeriesStats {
            key: s.key.clone(),
            n_obs: s.data.len(),
            n_distinct_times: s.n_distinct_times,
            d_resid: d_resid(&s.times),
            low_power: s.n_distinct_times == 2,
            llr: t.map(|t| t.llr),
            p_llr: t.map(|t| t.p),
        })
        .collect();
    Ok(Stats {
        status: StatsStatus::Enabled,
        options: opts.clone(),
        kernel: res.hyper.kernel,
        n_patterns,
        runtime_s: started.elapsed().as_secs_f64(),
        series: out,
        contrasts,
    })
}

/// \\(\sum_t (n_t - 1)\\) over the distinct values of sorted `times`.
pub(crate) fn d_resid(times: &[f64]) -> usize {
    let mut d = 0;
    for w in times.windows(2) {
        if w[0] == w[1] {
            d += 1;
        }
    }
    d
}
