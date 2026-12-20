//! Full-Bayes hierarchical mode (feature `bayes`): NUTS via `nuts-rs`.
//!
//! Each series \\(s\\) gets its own length-scale and signal variance, partially
//! pooled through a hierarchical prior; the extra noise variance is shared:
//!
//! \\[ \log\ell_s = \mu_\ell + \tau_\ell z_{\ell,s},\quad
//!     \log\sigma^2_{f,s} = \mu_\sigma + \tau_\sigma z_{\sigma,s},\quad
//!     z_{\cdot,s}\sim\mathcal N(0,1) \\]
//!
//! (non-centred), with
//! \\(\mu_\ell \sim \mathcal N(m_\ell, 1)\\),
//! \\(\mu_\sigma \sim \mathcal N(m_\sigma, 2^2)\\),
//! \\(\tau_\ell, \tau_\sigma \sim \text{Half-Normal}(0.5)\\),
//! \\(\log\sigma_n^2 \sim \mathcal N(m_n, 2^2)\\), where \\(m_\ell, m_\sigma, m_n\\)
//! are the data-driven starting values of [`crate::hyper::initial_guess`]. The
//! GP for each series is integrated out exactly (its log marginal likelihood
//! and analytic gradient, [`crate::gp::log_marginal_likelihood`]), so NUTS only
//! samples the \\(2S + 5\\) hyperparameters.
//!
//! Curves are averaged over retained draws with the law of total variance:
//! \\(\mathbb E\[f\] = \mathbb E_\theta\[\mathbb E\[f\mid\theta\]\]\\),
//! \\(\operatorname{Cov}\[f\] = \mathbb E_\theta\[\operatorname{Cov}\[f\mid\theta\]\] + \operatorname{Cov}_\theta\[\mathbb E\[f\mid\theta\]\]\\)
//! (the same combination as `BayesianPhosphositeModel.posterior_velocity` in
//! the Python package, extended to the full covariance).

use nuts_rs::{
    Chain, CpuLogpFunc, CpuMath, CpuMathError, DiagNutsSettings, HasDims, LogpError, Settings,
};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};
use crate::gp::{Hyper, MeanModel, SeriesData, log_marginal_likelihood};
use crate::hyper::initial_guess;
use crate::kernel::KernelKind;

/// Sampler options.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BayesOptions {
    /// Tuning (warm-up) iterations per chain.
    pub num_tune: u64,
    /// Post-warm-up draws per chain.
    pub num_draws: u64,
    /// Number of chains (run one after another; each log density is
    /// parallel over series).
    pub num_chains: u64,
    /// Maximum NUTS tree depth.
    pub maxdepth: u64,
    /// Draws retained (evenly thinned over all chains) for curve averaging.
    pub keep_draws: usize,
    /// Seed; chain `c` uses `seed + c`.
    pub seed: u64,
}

impl Default for BayesOptions {
    fn default() -> Self {
        Self {
            num_tune: 500,
            num_draws: 500,
            num_chains: 4,
            maxdepth: 8,
            keep_draws: 100,
            seed: 0,
        }
    }
}

/// Names of the global parameters, in position order.
pub const GLOBAL_NAMES: [&str; 5] = [
    "mu_log_length_scale",
    "log_tau_length_scale",
    "mu_log_signal_var",
    "log_tau_signal_var",
    "log_noise_var",
];

/// Result of hierarchical sampling.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BayesFit {
    /// Options used.
    pub options: BayesOptions,
    /// Retained draws: `draws[d][s]` is series `s`'s hyperparameters in draw `d`.
    #[serde(skip)]
    pub draws: Vec<Vec<Hyper>>,
    /// Posterior mean of each global parameter.
    pub global_mean: [f64; 5],
    /// Posterior SD of each global parameter.
    pub global_sd: [f64; 5],
    /// Split-R̂ of each global parameter (Gelman et al., BDA3 §11.4).
    pub rhat: [f64; 5],
    /// Divergent transitions after warm-up, over all chains.
    pub divergences: u64,
    /// Number of series sampled.
    pub n_series: usize,
}

#[derive(Debug, thiserror::Error)]
#[error("{0}")]
struct HierLogpError(String);

impl LogpError for HierLogpError {
    fn is_recoverable(&self) -> bool {
        true
    }
}

#[derive(Clone)]
struct HierModel {
    series: Vec<SeriesData>,
    kernel: KernelKind,
    mean: MeanModel,
    m: [f64; 3],
}

const HALF_NORMAL_SCALE: f64 = 0.5;

impl HasDims for HierModel {
    fn dim_sizes(&self) -> std::collections::HashMap<String, u64> {
        std::collections::HashMap::from([(
            "unconstrained_parameter".to_string(),
            (5 + 2 * self.series.len()) as u64,
        )])
    }
}

impl HierModel {
    fn unpack(&self, x: &[f64], s: usize) -> Hyper {
        let n = self.series.len();
        Hyper {
            length_scale: (x[0] + x[1].exp() * x[5 + s]).exp(),
            signal_var: (x[2] + x[3].exp() * x[5 + n + s]).exp(),
            noise_var: x[4].exp(),
            kernel: self.kernel,
        }
    }

    fn logp_grad(&self, x: &[f64], grad: &mut [f64]) -> std::result::Result<f64, HierLogpError> {
        let n = self.series.len();
        if x.iter().any(|v| !v.is_finite() || v.abs() > 60.0) {
            return Err(HierLogpError("position out of range".into()));
        }
        let (tl, ts) = (x[1].exp(), x[3].exp());
        let per: Vec<(f64, [f64; 3])> = (0..n)
            .into_par_iter()
            .map(|s| log_marginal_likelihood(&self.series[s], self.unpack(x, s), self.mean))
            .collect::<Result<_>>()
            .map_err(|e| HierLogpError(e.to_string()))?;
        grad.iter_mut().for_each(|g| *g = 0.0);
        let mut lp = 0.0;
        for (s, (v, g)) in per.iter().enumerate() {
            let (zl, zs) = (x[5 + s], x[5 + n + s]);
            lp += v - 0.5 * (zl * zl + zs * zs);
            grad[0] += g[0];
            grad[1] += g[0] * tl * zl;
            grad[2] += g[1];
            grad[3] += g[1] * ts * zs;
            grad[4] += g[2];
            grad[5 + s] = g[0] * tl - zl;
            grad[5 + n + s] = g[1] * ts - zs;
        }
        // μ priors
        let d0 = x[0] - self.m[0];
        lp -= 0.5 * d0 * d0;
        grad[0] -= d0;
        let d2 = (x[2] - self.m[1]) / 2.0;
        lp -= 0.5 * d2 * d2;
        grad[2] -= d2 / 2.0;
        let d4 = (x[4] - self.m[2]) / 2.0;
        lp -= 0.5 * d4 * d4;
        grad[4] -= d4 / 2.0;
        // Half-normal on τ, parameterised by η = log τ (with Jacobian):
        // log p(η) = −τ²/(2c²) + η
        for (j, t) in [(1usize, tl), (3, ts)] {
            let c2 = HALF_NORMAL_SCALE * HALF_NORMAL_SCALE;
            lp += -t * t / (2.0 * c2) + x[j];
            grad[j] += -t * t / c2 + 1.0;
        }
        Ok(lp)
    }
}

impl CpuLogpFunc for HierModel {
    type LogpError = HierLogpError;
    type FlowParameters = ();
    type ExpandedVector = Vec<f64>;

    fn dim(&self) -> usize {
        5 + 2 * self.series.len()
    }

    fn logp(
        &mut self,
        position: &[f64],
        gradient: &mut [f64],
    ) -> std::result::Result<f64, Self::LogpError> {
        self.logp_grad(position, gradient)
    }

    fn expand_vector<R: Rng + ?Sized>(
        &mut self,
        _rng: &mut R,
        array: &[f64],
    ) -> std::result::Result<Vec<f64>, CpuMathError> {
        Ok(array.to_vec())
    }
}

/// Split-R̂ for one scalar across chains (BDA3 §11.4).
fn split_rhat(chains: &[Vec<f64>]) -> f64 {
    let halves: Vec<&[f64]> = chains
        .iter()
        .flat_map(|c| {
            let h = c.len() / 2;
            [&c[..h], &c[h..2 * h]]
        })
        .filter(|h| h.len() >= 2)
        .collect();
    let m = halves.len();
    if m < 2 {
        return f64::NAN;
    }
    let n = halves[0].len() as f64;
    let means: Vec<f64> = halves
        .iter()
        .map(|h| h.iter().sum::<f64>() / h.len() as f64)
        .collect();
    let grand = means.iter().sum::<f64>() / m as f64;
    let b = n / (m as f64 - 1.0) * means.iter().map(|x| (x - grand).powi(2)).sum::<f64>();
    let w = halves
        .iter()
        .zip(&means)
        .map(|(h, mu)| h.iter().map(|x| (x - mu).powi(2)).sum::<f64>() / (h.len() as f64 - 1.0))
        .sum::<f64>()
        / m as f64;
    let var = (n - 1.0) / n * w + b / n;
    (var / w).sqrt()
}

/// Sample the hierarchical posterior for `series`.
pub fn fit_hierarchical(
    series: &[&SeriesData],
    mean: MeanModel,
    kernel: KernelKind,
    opts: &BayesOptions,
) -> Result<BayesFit> {
    if series.is_empty() {
        return Err(Error::Optimisation("no series to sample".into()));
    }
    let (init, _) = initial_guess(series, mean, kernel);
    let m = init.to_log();
    let model = HierModel {
        series: series.iter().map(|s| (*s).clone()).collect(),
        kernel,
        mean,
        m,
    };
    let n = series.len();
    let dim = 5 + 2 * n;
    let settings = DiagNutsSettings {
        num_tune: opts.num_tune,
        num_draws: opts.num_draws,
        maxdepth: opts.maxdepth,
        ..Default::default()
    };

    let mut all: Vec<Vec<Box<[f64]>>> = Vec::new();
    let mut divergences = 0;
    for c in 0..opts.num_chains {
        let mut rng = StdRng::seed_from_u64(opts.seed.wrapping_add(c));
        let math = CpuMath::new(model.clone());
        let mut chain = settings
            .new_chain(c, math, &mut rng)
            .map_err(|e| Error::Optimisation(format!("nuts-rs: {e}")))?;
        let mut x0 = vec![0.0; dim];
        x0[0] = m[0] + 0.1 * (c as f64 - 1.5);
        x0[1] = (0.3f64).ln();
        x0[2] = m[1];
        x0[3] = (0.3f64).ln();
        x0[4] = m[2];
        chain
            .set_position(&x0)
            .map_err(|e| Error::Optimisation(format!("nuts-rs init: {e}")))?;
        let mut kept = Vec::with_capacity(opts.num_draws as usize);
        for _ in 0..(opts.num_tune + opts.num_draws) {
            let (draw, prog) = chain
                .draw()
                .map_err(|e| Error::Optimisation(format!("nuts-rs: {e}")))?;
            if !prog.tuning {
                divergences += u64::from(prog.diverging);
                kept.push(draw);
            }
        }
        tracing::info!(chain = c, draws = kept.len(), "chain finished");
        all.push(kept);
    }

    let mut global_mean = [0.0; 5];
    let mut global_sd = [0.0; 5];
    let mut rhat = [0.0; 5];
    for j in 0..5 {
        let per: Vec<Vec<f64>> = all
            .iter()
            .map(|c| c.iter().map(|d| d[j]).collect())
            .collect();
        let flat: Vec<f64> = per.iter().flatten().copied().collect();
        let mu = flat.iter().sum::<f64>() / flat.len() as f64;
        global_mean[j] = mu;
        global_sd[j] = (flat.iter().map(|x| (x - mu).powi(2)).sum::<f64>()
            / (flat.len() as f64 - 1.0).max(1.0))
        .sqrt();
        rhat[j] = split_rhat(&per);
    }
    let flat: Vec<&Box<[f64]>> = all.iter().flatten().collect();
    let k = opts.keep_draws.clamp(1, flat.len());
    let draws = (0..k)
        .map(|i| {
            let x = &flat[i * flat.len() / k];
            (0..n).map(|s| model.unpack(x, s)).collect()
        })
        .collect();
    Ok(BayesFit {
        options: opts.clone(),
        draws,
        global_mean,
        global_sd,
        rhat,
        divergences,
        n_series: n,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hierarchical_gradient_matches_finite_differences() {
        let series = vec![
            SeriesData {
                u: vec![0.0, 15.0, 60.0],
                y: vec![20.0, 21.0, 20.4],
                obs_var: vec![0.0; 3],
                ..Default::default()
            },
            SeriesData {
                u: vec![0.0, 15.0, 60.0, 60.0],
                y: vec![18.0, 18.5, 17.0, 17.2],
                obs_var: vec![0.01; 4],
                ..Default::default()
            },
        ];
        let model = HierModel {
            series,
            kernel: KernelKind::default(),
            mean: MeanModel::Constant,
            m: [3.0, 0.0, -2.0],
        };
        let x = vec![3.1, -0.7, 0.2, -1.1, -2.5, 0.3, -0.4, 0.8, -1.2];
        let mut g = vec![0.0; x.len()];
        model.logp_grad(&x, &mut g).unwrap();
        for j in 0..x.len() {
            let e = 1e-6;
            let mut xp = x.clone();
            xp[j] += e;
            let mut xm = x.clone();
            xm[j] -= e;
            let mut tmp = vec![0.0; x.len()];
            let fd = (model.logp_grad(&xp, &mut tmp).unwrap()
                - model.logp_grad(&xm, &mut tmp).unwrap())
                / (2.0 * e);
            assert!(
                (g[j] - fd).abs() < 1e-5 * (1.0 + fd.abs()),
                "param {j}: {} vs {fd}",
                g[j]
            );
        }
    }

    #[test]
    fn split_rhat_is_one_for_identical_iid_chains() {
        let mut rng = StdRng::seed_from_u64(1);
        let chains: Vec<Vec<f64>> = (0..4)
            .map(|_| {
                (0..1000)
                    .map(|_| {
                        rand_distr::Distribution::sample(&rand_distr::StandardNormal, &mut rng)
                    })
                    .collect()
            })
            .collect();
        let r = split_rhat(&chains);
        assert!((r - 1.0).abs() < 0.01, "{r}");
    }
}
