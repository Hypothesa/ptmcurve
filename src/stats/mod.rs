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
pub mod moderated;
pub mod multiple;
pub mod special;

use std::collections::HashMap;
use std::time::Instant;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::data::{Dataset, SeriesKey};
use crate::error::{Error, Result};
use crate::kernel::KernelKind;
use crate::smooth::{
    CLOSED_FORM_STATS_DISABLED, NoiseMode, PER_SERIES_NOISE_STATS_DISABLED, ScaleMode, SmoothResult,
};

pub use contrast::ContrastStats;
pub use llr::{LlrNull, LlrTest, llr_null, llr_test};
pub use moderated::{VariancePrior, fit_prior};
pub use multiple::Diagnostics;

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
    /// Within-time residual degrees of freedom \\(d_g = \sum_t (b_t - 1)\\),
    /// \\(b_t\\) biological units at time \\(t\\) (technical repeats averaged).
    pub d_resid: usize,
    /// Residual variance \\(s_g^2\\) of the unit means (`None` when \\(d_g = 0\\)).
    pub s2_resid: Option<f64>,
    /// Exactly 2 distinct times: the test is computed but has little power.
    pub low_power: bool,
    /// Log-likelihood ratio, GP over null (type A); `None` with fewer than 2
    /// distinct times.
    pub llr: Option<f64>,
    /// Its simulated p-value.
    pub p_llr: Option<f64>,
    /// BH q-value of `p_llr` within its condition.
    pub q_llr: Option<f64>,
    /// Moderated F for equal means at all distinct times (type A), where
    /// the variance prior is available.
    pub mod_f: Option<f64>,
    /// Its degrees of freedom \\((r, d_0 + d_g)\\).
    pub mod_f_df: Option<(f64, f64)>,
    /// Its p-value.
    pub p_mod_f: Option<f64>,
    /// BH q-value of `p_mod_f` within its condition.
    pub q_mod_f: Option<f64>,
}

/// The moderated t / F: estimated variance prior, or not available (no
/// series with within-time replicates).
#[derive(Debug, Clone, PartialEq)]
pub enum Moderated {
    /// No series with \\(d_g > 0\\) (at least 2 needed): no moderated t or F.
    NotAvailable,
    /// The variance prior (a diagnostic of the GP's pooled-noise assumption,
    /// which corresponds to \\(d_0 = \infty\\); never fed into the GP).
    Estimated(VariancePrior),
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
    /// Moderated t / F prior, or not available.
    pub moderated: Moderated,
    /// Calibration diagnostics per test and condition.
    pub diagnostics: Vec<Diagnostics>,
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
            moderated: Moderated::NotAvailable,
            diagnostics: Vec::new(),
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
/// [`ScaleMode::ClosedForm`] ([`CLOSED_FORM_STATS_DISABLED`]), under
/// [`NoiseMode::PerSeries`] ([`PER_SERIES_NOISE_STATS_DISABLED`]) and in
/// hierarchical mode ([`HIERARCHICAL_STATS_DISABLED`]).
pub fn compute(ds: &Dataset, res: &SmoothResult, opts: &StatsOptions) -> Result<Stats> {
    let started = Instant::now();
    if !opts.enabled {
        return Ok(Stats::disabled(opts, res, STATS_OPTED_OUT));
    }
    if res.options.scale == ScaleMode::ClosedForm {
        return Ok(Stats::disabled(opts, res, CLOSED_FORM_STATS_DISABLED));
    }
    if res.options.noise == NoiseMode::PerSeries {
        return Ok(Stats::disabled(opts, res, PER_SERIES_NOISE_STATS_DISABLED));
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
            let nm = llr::LlrNull::new(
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
                // kept, so that a reader of contrasts.csv sees the same series
                // with and without statistics: one row, statistics empty
                return Ok(s
                    .t_first()
                    .map(|t| contrast::too_small(i, t, opts.ref_time))
                    .into_iter()
                    .collect());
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

    // Moderated t and F (type A), only with within-time replicates.
    let cells: Vec<moderated::Cells> = series.iter().map(moderated::Cells::of).collect();
    let resid: Vec<(f64, usize)> = cells.iter().map(|c| c.residual()).collect();
    let prior = {
        let s2: Vec<f64> = resid.iter().map(|r| r.0).collect();
        let df: Vec<f64> = resid.iter().map(|r| r.1 as f64).collect();
        moderated::fit_prior(&s2, &df)
    };
    let mut mod_f = vec![None; series.len()];
    if let Some(pr) = &prior {
        for (i, s) in series.iter().enumerate() {
            if s.n_distinct_times < 2 {
                continue;
            }
            let (s2p, df) = moderated::posterior_var(pr, resid[i].0, resid[i].1);
            mod_f[i] = moderated::moderated_f(&cells[i], s2p, df);
        }
        for c in &mut contrasts {
            if c.is_ref {
                continue;
            }
            let (s2p, df) = moderated::posterior_var(pr, resid[c.series].0, resid[c.series].1);
            if let Some((t, nu, p)) =
                moderated::moderated_t(&cells[c.series], c.time, c.ref_time, s2p, df)
            {
                c.mod_t = Some(t);
                c.mod_t_df = Some(nu);
                c.p_mod_t = Some(p);
            }
        }
    }

    let out = series
        .iter()
        .zip(llr_of)
        .enumerate()
        .map(|(i, (s, t))| SeriesStats {
            key: s.key.clone(),
            n_obs: s.data.len(),
            n_distinct_times: s.n_distinct_times,
            d_resid: resid[i].1,
            s2_resid: (resid[i].1 > 0).then_some(resid[i].0),
            low_power: s.n_distinct_times == 2,
            llr: t.map(|t| t.llr),
            p_llr: t.map(|t| t.p),
            q_llr: None,
            mod_f: mod_f[i].map(|m| m.0),
            mod_f_df: mod_f[i].map(|m| (m.1, m.2)),
            p_mod_f: mod_f[i].map(|m| m.3),
            q_mod_f: None,
        })
        .collect();
    let mut out: Vec<SeriesStats> = out;

    // BH q-values and diagnostics, one family per condition and test.
    let mut conds: Vec<&str> = series.iter().map(|s| s.key.condition.as_str()).collect();
    conds.sort_unstable();
    conds.dedup();
    let mut diagnostics = Vec::new();
    for cond in conds {
        let fam: Vec<usize> = (0..out.len())
            .filter(|&i| out[i].key.condition == cond)
            .collect();
        for test in ["llr", "mod_f"] {
            let get = |s: &SeriesStats| if test == "llr" { s.p_llr } else { s.p_mod_f };
            let idx: Vec<usize> = fam
                .iter()
                .copied()
                .filter(|&i| get(&out[i]).is_some())
                .collect();
            if idx.is_empty() {
                continue;
            }
            let p: Vec<f64> = idx.iter().map(|&i| get(&out[i]).unwrap()).collect();
            let q = multiple::bh(&p);
            for (&i, &qi) in idx.iter().zip(&q) {
                if test == "llr" {
                    out[i].q_llr = Some(qi);
                } else {
                    out[i].q_mod_f = Some(qi);
                }
            }
            diagnostics.push(multiple::diagnose(test, cond, &p, &q));
        }
        let idx: Vec<usize> = (0..contrasts.len())
            .filter(|&k| {
                contrasts[k].p_mod_t.is_some() && series[contrasts[k].series].key.condition == cond
            })
            .collect();
        if !idx.is_empty() {
            let p: Vec<f64> = idx.iter().map(|&k| contrasts[k].p_mod_t.unwrap()).collect();
            let q = multiple::bh(&p);
            for (&k, &qk) in idx.iter().zip(&q) {
                contrasts[k].q_mod_t = Some(qk);
            }
            diagnostics.push(multiple::diagnose("mod_t", cond, &p, &q));
        }
    }
    Ok(Stats {
        status: StatsStatus::Enabled,
        options: opts.clone(),
        kernel: res.hyper.kernel,
        n_patterns,
        runtime_s: started.elapsed().as_secs_f64(),
        moderated: prior.map_or(Moderated::NotAvailable, Moderated::Estimated),
        diagnostics,
        series: out,
        contrasts,
    })
}
