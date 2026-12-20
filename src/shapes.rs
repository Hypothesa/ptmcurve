//! Parametric shape families with Bayesian model averaging, as a comparison
//! to (not a replacement for) the GP.
//!
//! With \\(\tau > 0\\) a time constant and \\(t_0\\) the first observed time of the series,
//! \\(x = (t - t_0)/\tau\\):
//!
//! | family | \\(f(t)\\) |
//! |---|---|
//! | `constant` | \\(a\\) |
//! | `saturating` (monotone) | \\(a + b\,(1 - e^{-x})\\) |
//! | `transient` (single peak at \\(x=1\\)) | \\(a + b\,x\,e^{1-x}\\) |
//!
//! Each model is linear in \\(w=(a,b)\\) given \\(\tau\\). With a Gaussian prior
//! \\(w\sim\mathcal N(\mu_0, S_0)\\) and Gaussian noise \\(\mathcal N(0, \sigma_n^2 + s_i^2)\\)
//! the evidence \\(p(y\mid F,\tau) = \mathcal N(y;\ \Phi\mu_0,\ \Phi S_0\Phi^\top + N)\\) and
//! the posterior over \\(w\\) are exact. \\(\tau\\) is integrated over a log-spaced
//! grid (uniform prior on the grid), families get equal prior weight, and
//! predictions are mixed over \\((F, \tau)\\) by the law of total variance.
//!
//! The impulse model of Chechik & Koller (2009, J Comput Biol 16:279–290,
//! doi:10.1089/cmb.2008.13TT) is **not** implemented: it is not linear in its
//! level parameters and has more parameters than the 2–3 points per series this
//! package targets.

use faer::Mat;
use serde::{Deserialize, Serialize};

use crate::error::Result;
use crate::linalg::{cholesky_jitter, col, solve_lower};

/// A parametric family.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Family {
    /// \\(a\\).
    Constant,
    /// \\(a + b(1 - e^{-x})\\).
    Saturating,
    /// \\(a + b\,x\,e^{1-x}\\).
    Transient,
}

/// All families, in output order.
pub const FAMILIES: [Family; 3] = [Family::Constant, Family::Saturating, Family::Transient];

impl Family {
    /// Basis \\(\phi(t)\\) and its time derivative \\(\phi'(t)\\).
    fn basis(self, dt: f64, tau: f64) -> ([f64; 2], [f64; 2]) {
        let x = dt / tau;
        match self {
            Family::Constant => ([1.0, 0.0], [0.0, 0.0]),
            Family::Saturating => ([1.0, 1.0 - (-x).exp()], [0.0, (-x).exp() / tau]),
            Family::Transient => (
                [1.0, x * (1.0 - x).exp()],
                [0.0, (1.0 - x) * (1.0 - x).exp() / tau],
            ),
        }
    }
}

/// Prior and noise settings for [`fit_shapes`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ShapeOptions {
    /// Prior mean of the level \\(a\\).
    pub level_mean: f64,
    /// Prior SD of the level \\(a\\).
    pub level_sd: f64,
    /// Prior SD of the amplitude \\(b\\) (mean 0).
    pub amplitude_sd: f64,
    /// Extra noise variance \\(\sigma_n^2\\) (e.g. from the pooled GP fit).
    pub noise_var: f64,
    /// \\(\tau\\) grid, in time units.
    pub tau_grid: Vec<f64>,
}

/// Model-averaged prediction.
#[derive(Debug, Clone)]
pub struct ShapePrediction {
    /// Posterior probability of each family in [`FAMILIES`] order.
    pub family_weights: [f64; 3],
    /// Mean curve.
    pub mean: Vec<f64>,
    /// SD of the curve.
    pub sd: Vec<f64>,
    /// Mean of \\(df/dt\\).
    pub velocity_mean: Vec<f64>,
    /// SD of \\(df/dt\\).
    pub velocity_sd: Vec<f64>,
    /// Log evidence of each family (τ integrated out).
    pub log_evidence: [f64; 3],
}

/// Log-spaced grid of `n` values from `lo` to `hi`.
pub fn log_grid(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    (0..n)
        .map(|i| (lo.ln() + (hi / lo).ln() * i as f64 / (n.max(2) - 1) as f64).exp())
        .collect()
}

struct Component {
    log_ev: f64,
    family: usize,
    mean: Vec<f64>,
    var: Vec<f64>,
    vmean: Vec<f64>,
    vvar: Vec<f64>,
}

/// Fit all families to one series and predict at `x` (original time units).
/// `t`, `y`, `obs_var` are the finite observations.
pub fn fit_shapes(
    t: &[f64],
    y: &[f64],
    obs_var: &[f64],
    x: &[f64],
    o: &ShapeOptions,
) -> Result<ShapePrediction> {
    let n = t.len();
    let t0 = t.iter().copied().fold(f64::INFINITY, f64::min);
    let mu0 = [o.level_mean, 0.0];
    let s0 = [o.level_sd * o.level_sd, o.amplitude_sd * o.amplitude_sd];
    let mut comps = Vec::new();
    for (fi, fam) in FAMILIES.iter().enumerate() {
        let taus: &[f64] = if *fam == Family::Constant {
            &[1.0]
        } else {
            &o.tau_grid
        };
        let lw = -(taus.len() as f64).ln();
        for &tau in taus {
            let phi: Vec<[f64; 2]> = t.iter().map(|&ti| fam.basis(ti - t0, tau).0).collect();
            // C = Φ S0 Φᵀ + N
            let c = Mat::from_fn(n, n, |i, j| {
                let v = phi[i][0] * s0[0] * phi[j][0] + phi[i][1] * s0[1] * phi[j][1];
                if i == j {
                    v + o.noise_var + obs_var[i]
                } else {
                    v
                }
            });
            let (l, _) = cholesky_jitter(&c, o.noise_var + s0[0])?;
            let r: Vec<f64> = (0..n)
                .map(|i| y[i] - phi[i][0] * mu0[0] - phi[i][1] * mu0[1])
                .collect();
            let mut z = col(&r);
            solve_lower(l.as_ref(), &mut z);
            let quad: f64 = (0..n).map(|i| z[(i, 0)] * z[(i, 0)]).sum();
            let logdet: f64 = (0..n).map(|i| 2.0 * l[(i, i)].ln()).sum();
            let log_ev =
                -0.5 * quad - 0.5 * logdet - 0.5 * n as f64 * (2.0 * std::f64::consts::PI).ln()
                    + lw;
            // Posterior of w: m = μ0 + S0 Φᵀ C⁻¹ r, P = S0 − S0 Φᵀ C⁻¹ Φ S0.
            // With A = L⁻¹ Φ S0 (n×2): m = μ0 + Aᵀ z, P = S0 − Aᵀ A.
            let mut a = Mat::from_fn(n, 2, |i, k| phi[i][k] * s0[k]);
            solve_lower(l.as_ref(), &mut a);
            let m = [
                mu0[0] + (0..n).map(|i| a[(i, 0)] * z[(i, 0)]).sum::<f64>(),
                mu0[1] + (0..n).map(|i| a[(i, 1)] * z[(i, 0)]).sum::<f64>(),
            ];
            let ata = |p: usize, q: usize| (0..n).map(|i| a[(i, p)] * a[(i, q)]).sum::<f64>();
            let pc = [
                [s0[0] - ata(0, 0), -ata(0, 1)],
                [-ata(1, 0), s0[1] - ata(1, 1)],
            ];
            let quadf = |u: [f64; 2]| {
                u[0] * u[0] * pc[0][0] + 2.0 * u[0] * u[1] * pc[0][1] + u[1] * u[1] * pc[1][1]
            };
            let (mut mean, mut var, mut vmean, mut vvar) = (vec![], vec![], vec![], vec![]);
            for &xj in x {
                let (p, dp) = fam.basis(xj - t0, tau);
                mean.push(p[0] * m[0] + p[1] * m[1]);
                var.push(quadf(p).max(0.0));
                vmean.push(dp[0] * m[0] + dp[1] * m[1]);
                vvar.push(quadf(dp).max(0.0));
            }
            comps.push(Component {
                log_ev,
                family: fi,
                mean,
                var,
                vmean,
                vvar,
            });
        }
    }
    // weights: equal family prior, τ prior already in log_ev via lw
    let mut log_fam = [f64::NEG_INFINITY; 3];
    for c in &comps {
        log_fam[c.family] = logaddexp(log_fam[c.family], c.log_ev);
    }
    let lmax = comps
        .iter()
        .map(|c| c.log_ev)
        .fold(f64::NEG_INFINITY, f64::max);
    let w: Vec<f64> = comps.iter().map(|c| (c.log_ev - lmax).exp()).collect();
    let wsum: f64 = w.iter().sum();
    let m = x.len();
    let (mut mean, mut m2, mut vmean, mut vm2) =
        (vec![0.0; m], vec![0.0; m], vec![0.0; m], vec![0.0; m]);
    let mut fw = [0.0; 3];
    for (c, wi) in comps.iter().zip(&w) {
        let wi = wi / wsum;
        fw[c.family] += wi;
        for j in 0..m {
            mean[j] += wi * c.mean[j];
            m2[j] += wi * (c.var[j] + c.mean[j] * c.mean[j]);
            vmean[j] += wi * c.vmean[j];
            vm2[j] += wi * (c.vvar[j] + c.vmean[j] * c.vmean[j]);
        }
    }
    Ok(ShapePrediction {
        family_weights: fw,
        sd: (0..m)
            .map(|j| (m2[j] - mean[j] * mean[j]).max(0.0).sqrt())
            .collect(),
        velocity_sd: (0..m)
            .map(|j| (vm2[j] - vmean[j] * vmean[j]).max(0.0).sqrt())
            .collect(),
        mean,
        velocity_mean: vmean,
        log_evidence: log_fam,
    })
}

fn logaddexp(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    let m = a.max(b);
    m + ((a - m).exp() + (b - m).exp()).ln()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn opts() -> ShapeOptions {
        ShapeOptions {
            level_mean: 0.0,
            level_sd: 10.0,
            amplitude_sd: 3.0,
            noise_var: 0.01,
            tau_grid: log_grid(1.0, 200.0, 30),
        }
    }

    #[test]
    fn prefers_saturating_for_saturating_data() {
        let t = [0.0, 5.0, 10.0, 20.0, 40.0, 80.0];
        let y: Vec<f64> = t
            .iter()
            .map(|&t: &f64| 1.0 + 2.0 * (1.0 - (-t / 10.0).exp()))
            .collect();
        let p = fit_shapes(&t, &y, &[0.0; 6], &[0.0, 40.0], &opts()).unwrap();
        assert!(p.family_weights[1] > 0.6, "{:?}", p.family_weights);
        assert!((p.mean[1] - y[4]).abs() < 0.2);
    }

    #[test]
    fn prefers_transient_for_transient_data() {
        let t = [0.0, 5.0, 10.0, 20.0, 40.0, 80.0];
        let y: Vec<f64> = t
            .iter()
            .map(|&t: &f64| 2.0 * (t / 10.0) * (1.0 - t / 10.0).exp())
            .collect();
        let p = fit_shapes(&t, &y, &[0.0; 6], &[10.0], &opts()).unwrap();
        assert!(p.family_weights[2] > 0.6, "{:?}", p.family_weights);
    }

    #[test]
    fn velocity_is_derivative_of_mean_for_one_component() {
        let o = ShapeOptions {
            tau_grid: vec![12.0],
            ..opts()
        };
        let t = [0.0, 15.0, 60.0];
        let y = [0.0, 1.0, 0.3];
        let e = 1e-5;
        let p = fit_shapes(&t, &y, &[0.0; 3], &[30.0 - e, 30.0, 30.0 + e], &o).unwrap();
        // mixture of families: derivative of the mixture mean equals mixture of derivatives
        let fd = (p.mean[2] - p.mean[0]) / (2.0 * e);
        assert!((p.velocity_mean[1] - fd).abs() < 1e-6);
    }
}
