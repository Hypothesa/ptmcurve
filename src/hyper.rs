//! Empirical-Bayes hyperparameters pooled across all series of a dataset.
//!
//! With 2–3 points per series, one series cannot identify a length-scale or a
//! signal variance. All series of a dataset share
//! \\(\theta = (\log\ell, \log\sigma_f^2, \log\sigma_n^2)\\), chosen to maximise
//!
//! \\[ \sum_s \log p(y_s \mid \theta) + \log p(\theta) \\]
//!
//! (type-II maximum likelihood / MAP-II). \\(\log p(\theta)\\) is an optional
//! independent Normal prior on each log-hyperparameter ([`HyperPrior`]). The
//! objective is optimised with L-BFGS (`argmin`) using the analytic gradient
//! from [`crate::gp::log_marginal_likelihood`]; the sum over series runs in
//! parallel with `rayon`.
//!
//! # Replicate-noise levels
//!
//! When series carry biological / technical unit labels
//! ([`crate::gp::SeriesData::bio`], [`crate::gp::SeriesData::tech`]), the
//! pooled fit also estimates \\(\log\sigma_b^2\\) and \\(\log\sigma_e^2\\)
//! ([`crate::gp::ReplicateNoise`]), each only if the data identify it
//! ([`ReplicateLevels::detect`]): \\(\sigma_b^2\\) needs a biological unit with
//! two or more measurements and a time with two or more biological units;
//! \\(\sigma_e^2\\) needs a technical unit with two or more measurements and a
//! biological unit with two or more technical units. An unidentified level is
//! fixed at 0. Both get flat priors on the log scale.

use argmin::core::{CostFunction, Executor, Gradient, State};
use argmin::solver::linesearch::condition::ArmijoCondition;
use argmin::solver::linesearch::{BacktrackingLineSearch, MoreThuenteLineSearch};
use argmin::solver::quasinewton::LBFGS;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};
use crate::gp::{Hyper, MeanModel, ReplicateNoise, SeriesData, log_marginal_likelihood_rep};
use crate::kernel::KernelKind;

/// Independent Normal priors on \\((\log\ell, \log\sigma_f^2, \log\sigma_n^2)\\),
/// each given as `(mean, sd)`; `None` means flat.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct HyperPrior {
    /// Prior on \\(\log\ell\\).
    pub log_length_scale: Option<(f64, f64)>,
    /// Prior on \\(\log\sigma_f^2\\).
    pub log_signal_var: Option<(f64, f64)>,
    /// Prior on \\(\log\sigma_n^2\\).
    pub log_noise_var: Option<(f64, f64)>,
}

impl HyperPrior {
    fn terms(&self) -> [Option<(f64, f64)>; 3] {
        [
            self.log_length_scale,
            self.log_signal_var,
            self.log_noise_var,
        ]
    }

    /// Log density (up to a constant) and its gradient.
    pub fn log_density(&self, p: &[f64]) -> (f64, [f64; 3]) {
        let mut v = 0.0;
        let mut g = [0.0; 3];
        for (j, t) in self.terms().iter().enumerate() {
            if let Some((m, s)) = *t {
                let z = (p[j] - m) / s;
                v -= 0.5 * z * z;
                g[j] -= z / s;
            }
        }
        (v, g)
    }
}

/// Which replicate-noise levels a set of series identifies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct ReplicateLevels {
    /// Estimate \\(\sigma_b^2\\).
    pub bio: bool,
    /// Estimate \\(\sigma_e^2\\).
    pub tech: bool,
}

impl ReplicateLevels {
    /// Identifiable levels (see the module docs).
    pub fn detect(series: &[&SeriesData]) -> Self {
        use std::collections::{BTreeMap, BTreeSet};
        let mut out = Self::default();
        for s in series {
            if !out.bio && !s.bio.is_empty() {
                let mut size: BTreeMap<u32, usize> = BTreeMap::new();
                let mut per_time: BTreeMap<u64, BTreeSet<u32>> = BTreeMap::new();
                for (i, &b) in s.bio.iter().enumerate() {
                    *size.entry(b).or_default() += 1;
                    per_time.entry(s.u[i].to_bits()).or_default().insert(b);
                }
                out.bio = size.values().any(|&n| n >= 2) && per_time.values().any(|b| b.len() >= 2);
            }
            if !out.tech && !s.tech.is_empty() && !s.bio.is_empty() {
                let mut size: BTreeMap<u32, usize> = BTreeMap::new();
                let mut per_bio: BTreeMap<u32, BTreeSet<u32>> = BTreeMap::new();
                for (i, &e) in s.tech.iter().enumerate() {
                    *size.entry(e).or_default() += 1;
                    per_bio.entry(s.bio[i]).or_default().insert(e);
                }
                out.tech = size.values().any(|&n| n >= 2) && per_bio.values().any(|e| e.len() >= 2);
            }
            if out.bio && out.tech {
                break;
            }
        }
        out
    }

    fn count(self) -> usize {
        usize::from(self.bio) + usize::from(self.tech)
    }

    fn unpack(self, p: &[f64]) -> ReplicateNoise {
        let mut k = 3;
        let mut take = |on: bool| {
            if on {
                k += 1;
                p[k - 1].exp()
            } else {
                0.0
            }
        };
        ReplicateNoise {
            bio_var: take(self.bio),
            tech_var: take(self.tech),
        }
    }

    fn pack(self, r: ReplicateNoise, out: &mut Vec<f64>) {
        if self.bio {
            out.push(r.bio_var.ln());
        }
        if self.tech {
            out.push(r.tech_var.ln());
        }
    }
}

/// Result of a pooled hyperparameter fit.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HyperFit {
    /// Fitted hyperparameters.
    pub hyper: Hyper,
    /// Starting point.
    pub initial: Hyper,
    /// Prior used.
    pub prior: HyperPrior,
    /// Objective at the optimum: summed log marginal likelihood + log prior.
    pub log_objective: f64,
    /// L-BFGS iterations.
    pub iterations: u64,
    /// Number of series contributing to the objective.
    pub n_series: usize,
    /// Termination reason reported by the optimiser (the last run).
    pub termination: String,
    /// Whether the fit converged: the gradient norm at the optimum is at most
    /// [`GRAD_TOL`] (a stop on a small change in cost alone does not count).
    /// [`fit_pooled`] returns an error instead of an unconverged fit.
    #[serde(default)]
    pub converged: bool,
    /// Euclidean norm of the gradient of the per-series objective at the
    /// optimum (log-hyperparameter scale).
    #[serde(default)]
    pub grad_norm: f64,
    /// Line searches used, in order (`more_thuente`, then `backtracking` if
    /// the first did not converge).
    #[serde(default)]
    pub line_searches: Vec<String>,
    /// Every start tried ([`fit_pooled`] keeps the converged one with the
    /// lowest cost).
    #[serde(default)]
    pub starts: Vec<FitStart>,
    /// Fitted replicate-noise variances (0 for levels not estimated).
    #[serde(default)]
    pub replicate_noise: ReplicateNoise,
    /// Which replicate-noise levels were estimated.
    #[serde(default)]
    pub replicate_levels: ReplicateLevels,
}

struct Objective<'a> {
    series: &'a [&'a SeriesData],
    kernel: KernelKind,
    mean: MeanModel,
    prior: HyperPrior,
    levels: ReplicateLevels,
}

impl Objective<'_> {
    /// Negative log objective and gradient, divided by the number of series
    /// so that L-BFGS's first step is O(1) whatever the dataset size.
    fn eval(&self, p: &[f64]) -> (f64, Vec<f64>) {
        let dim = 3 + self.levels.count();
        if p.iter().any(|v| !v.is_finite() || v.abs() > 50.0) {
            return (f64::INFINITY, vec![0.0; dim]);
        }
        let h = Hyper::from_log(self.kernel, p);
        let r = self.levels.unpack(p);
        // Terms in parallel, summed in series order: the result does not
        // depend on the thread schedule.
        let terms: Result<Vec<(f64, [f64; 5])>> = self
            .series
            .par_iter()
            .map(|s| log_marginal_likelihood_rep(s, h, r, self.mean))
            .collect();
        let (v, g) = match terms {
            Ok(t) => t.iter().fold((0.0, [0.0; 5]), |acc, (v, g)| {
                (acc.0 + v, std::array::from_fn(|j| acc.1[j] + g[j]))
            }),
            Err(_) => (f64::NEG_INFINITY, [0.0; 5]),
        };
        let (pv, pg) = self.prior.log_density(p);
        let n = self.series.len() as f64;
        let mut grad: Vec<f64> = (0..3).map(|j| -(g[j] + pg[j]) / n).collect();
        if self.levels.bio {
            grad.push(-g[3] / n);
        }
        if self.levels.tech {
            grad.push(-g[4] / n);
        }
        (-(v + pv) / n, grad)
    }
}

impl CostFunction for Objective<'_> {
    type Param = Vec<f64>;
    type Output = f64;
    fn cost(&self, p: &Self::Param) -> std::result::Result<f64, argmin::core::Error> {
        Ok(self.eval(p).0)
    }
}

impl Gradient for Objective<'_> {
    type Param = Vec<f64>;
    type Gradient = Vec<f64>;
    fn gradient(&self, p: &Self::Param) -> std::result::Result<Vec<f64>, argmin::core::Error> {
        Ok(self.eval(p).1)
    }
}

/// Data-driven starting point and a default weak prior.
///
/// * \\(\sigma_f^2\\): median within-series variance (about the series mean for
///   [`MeanModel::Constant`], about 0 for [`MeanModel::Zero`]).
/// * \\(\ell\\): half the median observed span (warped time).
/// * \\(\sigma_n^2\\): pooled variance between replicates at the same time, if
///   any; else \\(0.1\,\sigma_f^2\\).
///
/// The default prior is \\(\log\ell \sim \mathcal N(\log(\text{median span}/2),\ 1)\\),
/// flat on the variances. It only matters where the likelihood is flat, e.g.
/// \\(\ell\\) far beyond the observed span when series have 2–3 points.
///
/// The same rule is used for every `kernel`: all kernels in
/// [`crate::kernel`] scale the lag as \\(\sqrt{2\nu}\,|d|/\ell\\) (SE as the
/// \\(\nu\to\infty\\) limit), so \\(\ell\\) has a comparable meaning, but the
/// fitted values are not interchangeable and are stored with the kernel.
pub fn initial_guess(
    series: &[&SeriesData],
    mean: MeanModel,
    kernel: KernelKind,
) -> (Hyper, HyperPrior) {
    let mut vars = Vec::new();
    let mut spans = Vec::new();
    let mut rep_ss = 0.0;
    let mut rep_df = 0usize;
    for s in series {
        if s.len() >= 2 {
            let c = match mean {
                MeanModel::Constant => s.y.iter().sum::<f64>() / s.len() as f64,
                MeanModel::Zero => 0.0,
            };
            vars.push(s.y.iter().map(|y| (y - c) * (y - c)).sum::<f64>() / s.len() as f64);
            let (lo, hi) =
                s.u.iter()
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &u| {
                        (a.min(u), b.max(u))
                    });
            if hi > lo {
                spans.push(hi - lo);
            }
        }
        // replicate groups: equal u (series data are sorted by time)
        let mut i = 0;
        while i < s.len() {
            let mut j = i + 1;
            while j < s.len() && s.u[j] == s.u[i] {
                j += 1;
            }
            if j - i >= 2 {
                let m = s.y[i..j].iter().sum::<f64>() / (j - i) as f64;
                rep_ss += s.y[i..j].iter().map(|y| (y - m) * (y - m)).sum::<f64>();
                rep_df += j - i - 1;
            }
            i = j;
        }
    }
    let sv = median(&mut vars).unwrap_or(1.0).max(1e-6);
    let span = median(&mut spans).unwrap_or(1.0).max(1e-6);
    let nv = if rep_df > 0 {
        (rep_ss / rep_df as f64).max(1e-6 * sv)
    } else {
        0.1 * sv
    };
    let init = Hyper {
        length_scale: 0.5 * span,
        signal_var: sv,
        noise_var: nv,
        kernel,
    };
    let prior = HyperPrior {
        log_length_scale: Some(((0.5 * span).ln(), 1.0)),
        log_signal_var: None,
        log_noise_var: None,
    };
    (init, prior)
}

fn median(v: &mut [f64]) -> Option<f64> {
    if v.is_empty() {
        return None;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    Some(if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    })
}

/// Gradient-norm threshold for [`HyperFit::converged`].
pub const GRAD_TOL: f64 = 1e-4;

/// Multipliers of the initial length-scale used as starts by [`fit_pooled`].
pub const START_FACTORS: [f64; 3] = [1.0, 0.1, 10.0];

/// One start of [`fit_pooled`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FitStart {
    /// Initial length-scale of this start.
    pub start_length_scale: f64,
    /// Length-scale reached.
    pub length_scale: f64,
    /// Negative log posterior reached (lower is better).
    pub cost: f64,
    /// Gradient norm reached.
    pub grad_norm: f64,
    /// `grad_norm <= GRAD_TOL`.
    pub converged: bool,
    /// L-BFGS iterations over both line searches.
    pub iterations: u64,
}

struct StartResult {
    start_length_scale: f64,
    length_scale: f64,
    cost: f64,
    grad_norm: f64,
    converged: bool,
    iterations: u64,
    line_searches: Vec<String>,
    termination: String,
    param: Vec<f64>,
}

impl From<&StartResult> for FitStart {
    fn from(r: &StartResult) -> Self {
        FitStart {
            start_length_scale: r.start_length_scale,
            length_scale: r.length_scale,
            cost: r.cost,
            grad_norm: r.grad_norm,
            converged: r.converged,
            iterations: r.iterations,
        }
    }
}

/// One L-BFGS run with the given line search; returns (best, iterations,
/// termination).
macro_rules! lbfgs_run {
    ($obj:expr, $ls:expr, $p0:expr, $iters:expr) => {{
        let solver = LBFGS::new($ls, 7)
            .with_tolerance_grad(1e-6)
            // A stop on a small change in cost only ends the run early;
            // convergence is judged on the gradient (`HyperFit::converged`).
            .and_then(|s| s.with_tolerance_cost(1e-12))
            .map_err(|e| Error::Optimisation(e.to_string()))?;
        let res = Executor::new($obj, solver)
            .configure(|st| st.param($p0.clone()).max_iters($iters))
            .run()
            .map_err(|e| Error::Optimisation(e.to_string()))?;
        let st = res.state();
        (
            st.get_best_param().cloned().unwrap_or_else(|| $p0.clone()),
            st.get_iter(),
            st.get_termination_reason().cloned(),
        )
    }};
}

/// Fit pooled hyperparameters by L-BFGS from `init`.
///
/// L-BFGS is run from the initial length-scale times each of
/// [`START_FACTORS`]. Each run uses the Moré–Thuente line search first; if it
/// stops without converging (e.g. a trial step leaves the region where the
/// objective is finite, which Moré–Thuente cannot recover from), L-BFGS is
/// restarted from the best point with a backtracking (Armijo) line search.
/// The converged run with the lowest cost is returned; if no run converged,
/// the result is an error, never the starting values.
pub fn fit_pooled(
    series: &[&SeriesData],
    mean: MeanModel,
    init: Hyper,
    prior: HyperPrior,
    max_iters: u64,
) -> Result<HyperFit> {
    fit_pooled_with_progress(
        series,
        mean,
        init,
        prior,
        max_iters,
        &crate::progress::NoProgress,
    )
}

/// [`fit_pooled`], reporting one [`crate::progress::Stage::HyperFit`] unit
/// per finished start.
pub fn fit_pooled_with_progress(
    series: &[&SeriesData],
    mean: MeanModel,
    init: Hyper,
    prior: HyperPrior,
    max_iters: u64,
    progress: &dyn crate::progress::Progress,
) -> Result<HyperFit> {
    use crate::progress::{ProgressUpdate, Stage};
    let report = |done: usize, bad: usize| {
        progress.update(&ProgressUpdate {
            stage: Stage::HyperFit,
            done: done as u64,
            total: Some(START_FACTORS.len() as u64),
            non_converged: bad as u64,
        })
    };
    report(0, 0);
    let usable: Vec<&SeriesData> = series
        .iter()
        .copied()
        .filter(|s| s.len() > usize::from(mean == MeanModel::Constant))
        .collect();
    if usable.is_empty() {
        return Err(Error::Optimisation(
            "no series with enough observations".into(),
        ));
    }
    let levels = ReplicateLevels::detect(&usable);
    let obj = Objective {
        series: &usable,
        kernel: init.kernel,
        mean,
        prior,
        levels,
    };
    let mut p0 = init.to_log().to_vec();
    // Start each estimated level at a third of the initial noise, and the
    // residual at the remainder.
    let init_rep = ReplicateNoise {
        bio_var: if levels.bio {
            init.noise_var / 3.0
        } else {
            0.0
        },
        tech_var: if levels.tech {
            init.noise_var / 3.0
        } else {
            0.0
        },
    };
    if levels.count() > 0 {
        p0[2] = (init.noise_var / (1.0 + levels.count() as f64)).ln();
        levels.pack(init_rep, &mut p0);
    }
    let (c0, _) = obj.eval(&p0);
    if !c0.is_finite() {
        return Err(Error::Optimisation(
            "objective is not finite at the initial point".into(),
        ));
    }
    let mk = || Objective {
        series: &usable,
        kernel: init.kernel,
        mean,
        prior,
        levels,
    };
    let grad_norm = |p: &[f64]| -> f64 { mk().eval(p).1.iter().map(|g| g * g).sum::<f64>().sqrt() };
    let ok = |g: f64| g <= GRAD_TOL;
    // One start: Moré–Thuente, then backtracking from the best point if
    // that did not converge.
    let run = |start: Vec<f64>| -> Result<StartResult> {
        let mut line_searches = vec!["more_thuente".to_string()];
        let (mut best, mut iterations, mut term) =
            lbfgs_run!(mk(), MoreThuenteLineSearch::new(), start, max_iters);
        if !ok(grad_norm(&best)) {
            let ls = BacktrackingLineSearch::new(
                ArmijoCondition::new(1e-4).map_err(|e| Error::Optimisation(e.to_string()))?,
            );
            let restart = best.clone();
            let (b2, i2, t2) = lbfgs_run!(mk(), ls, restart, max_iters);
            line_searches.push("backtracking".into());
            if mk().eval(&b2).0 <= mk().eval(&best).0 {
                best = b2;
            }
            iterations += i2;
            term = t2;
        }
        let gn = grad_norm(&best);
        Ok(StartResult {
            start_length_scale: start[0].exp(),
            length_scale: best[0].exp(),
            cost: mk().eval(&best).0 * usable.len() as f64,
            grad_norm: gn,
            converged: ok(gn),
            iterations,
            line_searches,
            termination: term
                .as_ref()
                .map(|r| format!("{r:?}"))
                .unwrap_or_else(|| "unknown".into()),
            param: best,
        })
    };
    // The pooled likelihood of sparse series can have several optima (e.g.
    // ℓ below the sampling interval, treating points as unrelated, and ℓ
    // beyond the span, a smooth trend), and which one a single run reaches
    // depends on its path. Start from ℓ × {1, 1/10, 10}; keep the converged
    // result with the lowest cost.
    let mut starts = Vec::new();
    for f in START_FACTORS {
        let mut p = p0.clone();
        p[0] += f.ln();
        if !mk().eval(&p).0.is_finite() {
            continue;
        }
        let r = run(p)?;
        if !r.converged {
            tracing::warn!(
                start = r.start_length_scale,
                gn = r.grad_norm,
                "start did not converge"
            );
        }
        starts.push(r);
        report(starts.len(), starts.iter().filter(|r| !r.converged).count());
    }
    let Some(win) = starts
        .iter()
        .filter(|r| r.converged)
        .min_by(|a, b| a.cost.total_cmp(&b.cost))
    else {
        return Err(Error::Optimisation(format!(
            "pooled hyperparameter fit did not converge from any of {} starts \
             (gradient-norm threshold {GRAD_TOL:e}): {}; the starting values are not used",
            starts.len(),
            starts
                .iter()
                .map(|r| format!(
                    "start ℓ {:.4} → ℓ {:.4}, {} iterations, line searches {:?}, last termination {}, gradient norm {:.3e}",
                    r.start_length_scale, r.length_scale, r.iterations, r.line_searches, r.termination, r.grad_norm
                ))
                .collect::<Vec<_>>()
                .join("; ")
        )));
    };
    let best = win.param.clone();
    let gn = win.grad_norm;
    let iterations = starts.iter().map(|r| r.iterations).sum();
    let termination = win.termination.clone();
    let line_searches = win.line_searches.clone();
    let start_log: Vec<FitStart> = starts.iter().map(FitStart::from).collect();
    let obj = mk();
    let (cost, _) = obj.eval(&best);
    let cost = cost * usable.len() as f64;
    Ok(HyperFit {
        hyper: Hyper::from_log(init.kernel, &best),
        initial: init,
        prior,
        log_objective: -cost,
        iterations,
        n_series: usable.len(),
        termination,
        converged: true,
        grad_norm: gn,
        line_searches,
        starts: start_log,
        replicate_noise: levels.unpack(&best),
        replicate_levels: levels,
    })
}
