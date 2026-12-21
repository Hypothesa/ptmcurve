//! Site-level log-likelihood ratio, calibrated by parametric simulation from
//! the null (type A).
//!
//! With \\(K_1\\) the GP covariance at the pooled hyperparameters and
//! \\(K_0\\) the noise-only covariance (same \\(\sigma_n^2\\), known variances
//! and replicate terms, no curve), and \\(P_j\\), \\(\ell_j = \log|K_j| + p\log a_j\\)
//! as in [`crate::gp::log_marginal_likelihood_rep`],
//!
//! \\[ \mathrm{llr}(y) = \log p(y\mid\mathrm{GP}) - \log p(y\mid\mathrm{null})
//! = c + \tfrac12\, y^\top (P_0 - P_1)\, y,\qquad c = \tfrac12(\ell_0 - \ell_1). \\]
//!
//! The \\((n-p)\log 2\pi\\) terms cancel, and so does the constant of the
//! flat prior on the baseline (same parameter, same measure in both models).
//! Under the null, \\(y = \beta\mathbf 1 + L_0 z\\) with \\(z \sim \mathcal N(0, I)\\);
//! \\(P_j\mathbf 1 = 0\\) for the constant mean, so the statistic does not depend
//! on \\(\beta\\), and \\(\mathrm{llr} = c + \tfrac12 \sum_i \lambda_i w_i^2\\)
//! with \\(\lambda\\) the eigenvalues of \\(L_0^\top(P_0 - P_1)L_0\\) and
//! \\(w \sim \mathcal N(0, I)\\). Each simulated draw is therefore an exact
//! draw of the statistic under the null, at \\(O(n)\\) cost.
//!
//! The null depends on the series only through its design pattern (warped
//! times, known variances, replicate labels), so it is simulated once per
//! pattern with a seed derived from the run seed and the pattern, and shared
//! by every series with that pattern.

use faer::{Mat, Side};
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rand_distr::StandardNormal;

use crate::error::{Error, Result};
use crate::gp::{Hyper, MeanModel, ReplicateNoise, SeriesData, train_cov};
use crate::linalg::{cholesky_jitter, solve_lower, solve_lower_transpose};

/// Outcome of one log-likelihood-ratio test.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LlrTest {
    /// Observed log-likelihood ratio (GP over null).
    pub llr: f64,
    /// Simulated p-value \\((1 + \\#\\{\mathrm{llr}_{\rm sim} \ge \mathrm{llr}\\})/(B + 1)\\).
    pub p: f64,
}

/// Key of a series' design pattern: warped times, known variances,
/// biological and technical labels.
pub(crate) fn pattern_key(s: &SeriesData) -> Vec<u64> {
    let mut k = Vec::with_capacity(4 * s.len() + 3);
    k.extend(s.u.iter().map(|v| v.to_bits()));
    k.push(u64::MAX);
    k.extend(s.obs_var.iter().map(|v| v.to_bits()));
    k.push(u64::MAX);
    k.extend(s.bio.iter().map(|&b| b as u64));
    k.push(u64::MAX);
    k.extend(s.tech.iter().map(|&b| b as u64));
    k
}

/// Seed of a pattern's simulation: FNV-1a over the key, mixed with the run
/// seed by the SplitMix64 finaliser. Platform-independent.
pub(crate) fn pattern_seed(seed: u64, key: &[u64]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for w in key {
        for b in w.to_le_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    let mut z = h ^ seed.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// \\(P\\) and \\(\log|K| + p\log a\\) of a covariance, with its Cholesky factor.
fn restricted(k: &Mat<f64>, mean: MeanModel, scale: f64) -> Result<(Mat<f64>, f64, Mat<f64>)> {
    let n = k.nrows();
    let (l, _) = cholesky_jitter(k, scale)?;
    let mut p = Mat::<f64>::identity(n, n);
    solve_lower(l.as_ref(), &mut p);
    solve_lower_transpose(l.as_ref(), &mut p);
    let mut ld: f64 = (0..n).map(|i| 2.0 * l[(i, i)].ln()).sum();
    if mean == MeanModel::Constant {
        let kh: Vec<f64> = (0..n).map(|i| (0..n).map(|j| p[(i, j)]).sum()).collect();
        let a: f64 = kh.iter().sum();
        for i in 0..n {
            for j in 0..n {
                p[(i, j)] -= kh[i] * kh[j] / a;
            }
        }
        ld += a.ln();
    }
    Ok((p, ld, l))
}

/// The statistic of one design pattern and its simulated null: the unit
/// [`crate::stats::compute`] caches and shares between the series of a
/// pattern.
#[derive(Debug, Clone)]
pub struct LlrNull {
    c: f64,
    /// \\(P_0 - P_1\\).
    m: Mat<f64>,
    /// Simulated statistics, sorted ascending.
    sims: Vec<f64>,
}

impl LlrNull {
    /// Build the statistic for the design pattern of `s` (its values are
    /// not used) and simulate `n_sim` null draws with the pattern's seed,
    /// derived from `seed` and the pattern. `hyper` and `rep` are the pooled
    /// values.
    pub fn new(
        s: &SeriesData,
        hyper: Hyper,
        rep: ReplicateNoise,
        mean: MeanModel,
        n_sim: usize,
        seed: u64,
    ) -> Result<Self> {
        let n = s.len();
        if n <= usize::from(mean == MeanModel::Constant) {
            return Err(Error::InvalidInput(
                "llr: too few observations for the mean model".into(),
            ));
        }
        let noise = hyper.noise_var + rep.bio_var + rep.tech_var;
        let k1 = train_cov(s, &hyper, &rep);
        let h0 = Hyper {
            signal_var: 0.0,
            ..hyper
        };
        let k0 = train_cov(s, &h0, &rep);
        let (p1, ld1, _) = restricted(&k1, mean, hyper.signal_var + noise)?;
        let (p0, ld0, l0) = restricted(&k0, mean, noise)?;
        let c = 0.5 * (ld0 - ld1);
        let m = Mat::from_fn(n, n, |i, j| p0[(i, j)] - p1[(i, j)]);
        // A = L0ᵀ M L0 (symmetric).
        let ml = Mat::from_fn(n, n, |i, j| {
            (0..n).map(|k| m[(i, k)] * l0[(k, j)]).sum::<f64>()
        });
        let a = Mat::from_fn(n, n, |i, j| {
            if i >= j {
                (0..n).map(|k| l0[(k, i)] * ml[(k, j)]).sum::<f64>()
            } else {
                0.0
            }
        });
        let lam = a
            .self_adjoint_eigenvalues(Side::Lower)
            .map_err(|e| Error::InvalidInput(format!("llr: eigenvalues failed: {e:?}")))?;
        let mut rng = StdRng::seed_from_u64(pattern_seed(seed, &pattern_key(s)));
        let mut sims: Vec<f64> = (0..n_sim)
            .map(|_| {
                let q: f64 = lam
                    .iter()
                    .map(|&l| {
                        let w: f64 = rng.sample(StandardNormal);
                        l * w * w
                    })
                    .sum();
                c + 0.5 * q
            })
            .collect();
        sims.sort_by(f64::total_cmp);
        Ok(Self { c, m, sims })
    }

    /// Statistic of observations `y` (in the pattern's order).
    pub fn llr(&self, y: &[f64]) -> f64 {
        let n = y.len();
        let mut q = 0.0;
        for i in 0..n {
            let mut r = 0.0;
            for j in 0..n {
                r += self.m[(i, j)] * y[j];
            }
            q += y[i] * r;
        }
        self.c + 0.5 * q
    }

    /// Simulated upper-tail p-value of `llr`.
    pub fn p_value(&self, llr: f64) -> f64 {
        let below = self.sims.partition_point(|&v| v < llr);
        let ge = self.sims.len() - below;
        (1 + ge) as f64 / (self.sims.len() + 1) as f64
    }

    /// The sorted simulated null statistics.
    pub fn sims(&self) -> &[f64] {
        &self.sims
    }
}

/// Log-likelihood-ratio test of one series, without the cache: the
/// reference for the cached path of [`crate::stats::compute`], which gives
/// the same result for the same `seed`.
///
/// `hyper` and `rep` are the pooled values (not refitted per simulation).
pub fn llr_test(
    s: &SeriesData,
    hyper: Hyper,
    rep: ReplicateNoise,
    mean: MeanModel,
    n_sim: usize,
    seed: u64,
) -> Result<LlrTest> {
    let nm = LlrNull::new(s, hyper, rep, mean, n_sim, seed)?;
    let llr = nm.llr(&s.y);
    Ok(LlrTest {
        llr,
        p: nm.p_value(llr),
    })
}

/// The simulated null statistics of the design pattern of `s`, sorted
/// ascending (uncached; see [`llr_test`]).
pub fn llr_null(
    s: &SeriesData,
    hyper: Hyper,
    rep: ReplicateNoise,
    mean: MeanModel,
    n_sim: usize,
    seed: u64,
) -> Result<Vec<f64>> {
    Ok(LlrNull::new(s, hyper, rep, mean, n_sim, seed)?
        .sims()
        .to_vec())
}
