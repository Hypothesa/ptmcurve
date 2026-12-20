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
use argmin::solver::linesearch::MoreThuenteLineSearch;
use argmin::solver::quasinewton::LBFGS;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};
use crate::gp::{Hyper, MeanModel, ReplicateNoise, SeriesData, log_marginal_likelihood_rep};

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
    /// Termination reason reported by the optimiser.
    pub termination: String,
    /// Fitted replicate-noise variances (0 for levels not estimated).
    #[serde(default)]
    pub replicate_noise: ReplicateNoise,
    /// Which replicate-noise levels were estimated.
    #[serde(default)]
    pub replicate_levels: ReplicateLevels,
}

struct Objective<'a> {
    series: &'a [&'a SeriesData],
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
        let h = Hyper::from_log(p);
        let r = self.levels.unpack(p);
        let add = |a: [f64; 5], b: [f64; 5]| std::array::from_fn(|j| a[j] + b[j]);
        let (v, g) = self
            .series
            .par_iter()
            .map(|s| log_marginal_likelihood_rep(s, h, r, self.mean))
            .try_fold(
                || (0.0, [0.0; 5]),
                |acc, res| res.map(|(v, g)| (acc.0 + v, add(acc.1, g))),
            )
            .try_reduce(|| (0.0, [0.0; 5]), |a, b| Ok((a.0 + b.0, add(a.1, b.1))))
            .unwrap_or((f64::NEG_INFINITY, [0.0; 5]));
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
pub fn initial_guess(series: &[&SeriesData], mean: MeanModel) -> (Hyper, HyperPrior) {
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

/// Fit pooled hyperparameters by L-BFGS from `init`.
pub fn fit_pooled(
    series: &[&SeriesData],
    mean: MeanModel,
    init: Hyper,
    prior: HyperPrior,
    max_iters: u64,
) -> Result<HyperFit> {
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
    let ls = MoreThuenteLineSearch::new();
    let solver = LBFGS::new(ls, 7)
        .with_tolerance_grad(1e-6)
        .and_then(|s| s.with_tolerance_cost(1e-12))
        .map_err(|e| Error::Optimisation(e.to_string()))?;
    let res = Executor::new(obj, solver)
        .configure(|st| st.param(p0.clone()).max_iters(max_iters))
        .run()
        .map_err(|e| Error::Optimisation(e.to_string()))?;
    let st = res.state();
    let best = st.get_best_param().cloned().unwrap_or(p0);
    let obj = Objective {
        series: &usable,
        mean,
        prior,
        levels,
    };
    let (cost, _) = obj.eval(&best);
    let cost = cost * usable.len() as f64;
    Ok(HyperFit {
        hyper: Hyper::from_log(&best),
        initial: init,
        prior,
        log_objective: -cost,
        iterations: st.get_iter(),
        n_series: usable.len(),
        termination: st
            .get_termination_reason()
            .map(|r| format!("{r:?}"))
            .unwrap_or_else(|| "unknown".into()),
        replicate_noise: levels.unpack(&best),
        replicate_levels: levels,
    })
}
