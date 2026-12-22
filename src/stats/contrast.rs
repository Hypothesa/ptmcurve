//! Contrasts \\(f(t) - f(t_{\rm ref})\\) and the sign of the velocity at the
//! observed times (type B: posterior probabilities from the GP at the pooled
//! hyperparameters).
//!
//! Mean and SD come from the full posterior covariance of
//! \\((f(t), f(t_{\rm ref}))\\), including the term of the integrated constant
//! mean. \\(P(\cdot > 0) = \Phi(m/s)\\); the interval is \\(m \pm 1.96\,s\\). The
//! velocity probability is pointwise, from the velocity mean and SD at each
//! observed time.

use crate::data::{Series, Warp};
use crate::error::Result;
use crate::gp::{GpPosterior, Hyper, MeanModel, ReplicateNoise};

use super::special::normal_cdf;

/// \\(z_{0.975}\\).
pub const Z975: f64 = 1.959_963_984_540_054;

/// One row of `contrasts.csv`: a series at one of its distinct observed times.
#[derive(Debug, Clone, PartialEq)]
pub struct ContrastStats {
    /// Index into [`crate::stats::Stats::series`].
    pub series: usize,
    /// Observed time (original units).
    pub time: f64,
    /// Reference time of the contrast.
    pub ref_time: f64,
    /// This row is the reference time itself (no contrast).
    pub is_ref: bool,
    /// Posterior mean of \\(f(t) - f(t_{\rm ref})\\); `None` at the reference
    /// time and when the reference lies outside the series' observed range.
    pub mean: Option<f64>,
    /// Its posterior SD.
    pub sd: Option<f64>,
    /// \\(P(f(t) - f(t_{\rm ref}) > 0)\\).
    pub p_gt0: Option<f64>,
    /// \\(P(f(t) - f(t_{\rm ref}) < 0)\\).
    pub p_lt0: Option<f64>,
    /// Lower end of the central 95 % interval.
    pub lo95: Option<f64>,
    /// Upper end.
    pub hi95: Option<f64>,
    /// Bayesian FDR of this contrast within its family (see
    /// [`crate::stats`]); depends on the pooled prior being right.
    pub bfdr: Option<f64>,
    /// Pointwise \\(P(df/dt > 0)\\) at this time; NaN for a series with one
    /// observed time.
    pub p_velocity_gt0: f64,
    /// Moderated t statistic of \\(\bar y_t - \bar y_{\rm ref}\\) (type A),
    /// where replicates exist.
    pub mod_t: Option<f64>,
    /// Its degrees of freedom \\(d_0 + d_g\\) (infinite when \\(d_0 = \infty\\)).
    pub mod_t_df: Option<f64>,
    /// Two-sided p-value of the moderated t.
    pub p_mod_t: Option<f64>,
    /// Its BH q-value.
    pub q_mod_t: Option<f64>,
}

fn prob_gt0(m: f64, s: f64) -> f64 {
    if s > 0.0 {
        normal_cdf(m / s)
    } else if m > 0.0 {
        1.0
    } else if m < 0.0 {
        0.0
    } else {
        0.5
    }
}

/// Distinct values of sorted `times`.
pub(crate) fn distinct(times: &[f64]) -> Vec<f64> {
    let mut d = times.to_vec();
    d.dedup();
    d
}

/// The row of a series with one observed time `t`: no curve, so every
/// statistic is empty (`p_velocity_gt0` is NaN).
pub(crate) fn too_small(idx: usize, t: f64, ref_time: Option<f64>) -> ContrastStats {
    let t_ref = ref_time.unwrap_or(t);
    ContrastStats {
        series: idx,
        time: t,
        ref_time: t_ref,
        is_ref: (t - t_ref).abs() <= 1e-9,
        mean: None,
        sd: None,
        p_gt0: None,
        p_lt0: None,
        lo95: None,
        hi95: None,
        bfdr: None,
        p_velocity_gt0: f64::NAN,
        mod_t: None,
        mod_t_df: None,
        p_mod_t: None,
        q_mod_t: None,
    }
}

/// Contrasts and velocity probabilities of one series.
#[allow(clippy::too_many_arguments)]
pub(crate) fn series_contrasts(
    idx: usize,
    s: &Series,
    warp: Warp,
    hyper: Hyper,
    rep: ReplicateNoise,
    mean: MeanModel,
    ref_time: Option<f64>,
) -> Result<Vec<ContrastStats>> {
    let times = distinct(&s.times);
    let (lo, hi) = (times[0], times[times.len() - 1]);
    let t_ref = ref_time.unwrap_or(lo);
    let tol = 1e-9 * (hi - lo).abs().max(1.0);
    let in_range = t_ref >= lo - tol && t_ref <= hi + tol;
    let mut u: Vec<f64> = times.iter().map(|&t| warp.apply(t)).collect();
    u.push(warp.apply(t_ref));
    let post = GpPosterior::fit_rep(&s.data, hyper, rep, mean)?;
    let p = post.predict(&u);
    let r = times.len();
    Ok(times
        .iter()
        .enumerate()
        .map(|(j, &t)| {
            let is_ref = (t - t_ref).abs() <= tol;
            let (mut m, mut sd) = (None, None);
            if in_range && !is_ref {
                let mm = p.f_mean[j] - p.f_mean[r];
                let v = p.f_cov[(j, j)] + p.f_cov[(r, r)] - 2.0 * p.f_cov[(j, r)];
                m = Some(mm);
                sd = Some(v.max(0.0).sqrt());
            }
            let gt = m.zip(sd).map(|(m, s)| prob_gt0(m, s));
            let lt = m.zip(sd).map(|(m, s)| prob_gt0(-m, s));
            // g'(t) > 0, so the sign of df/dt is that of df/du.
            let pv = prob_gt0(p.v_mean[j], p.v_var[j].max(0.0).sqrt());
            ContrastStats {
                series: idx,
                time: t,
                ref_time: t_ref,
                is_ref,
                mean: m,
                sd,
                p_gt0: gt,
                p_lt0: lt,
                lo95: m.zip(sd).map(|(m, s)| m - Z975 * s),
                hi95: m.zip(sd).map(|(m, s)| m + Z975 * s),
                bfdr: None,
                p_velocity_gt0: pv,
                mod_t: None,
                mod_t_df: None,
                p_mod_t: None,
                q_mod_t: None,
            }
        })
        .collect())
}

/// Bayesian FDR within one family: sort by \\(pd = \max(P_{>0}, P_{<0})\\),
/// descending, and give each contrast the running mean of \\(1 - pd\\) over
/// the contrasts ranked at or above it. Ties keep their input order.
pub(crate) fn bayes_fdr(rows: &mut [ContrastStats], family: &[usize]) {
    let mut order: Vec<(usize, f64)> = family
        .iter()
        .filter_map(|&i| {
            let r = &rows[i];
            r.p_gt0.zip(r.p_lt0).map(|(a, b)| (i, a.max(b)))
        })
        .collect();
    order.sort_by(|a, b| b.1.total_cmp(&a.1));
    let mut sum = 0.0;
    for (k, (i, pd)) in order.into_iter().enumerate() {
        sum += 1.0 - pd;
        rows[i].bfdr = Some(sum / (k + 1) as f64);
    }
}
