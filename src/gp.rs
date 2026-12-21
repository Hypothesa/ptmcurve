//! Exact GP regression for one series, with the curve and its derivative
//! taken from the **same** posterior.
//!
//! # Model
//!
//! For one (site, condition) series with inputs \\(u_i\\) (time after the
//! optional warp), observations \\(y_i\\) and known per-observation variances
//! \\(s_i^2\\) (zero if none were given):
//!
//! \\[ y_i = \beta\,h + f(u_i) + \varepsilon_i,\qquad f \sim \mathcal{GP}(0, k_\theta),\qquad
//! \varepsilon_i \sim \mathcal N(0,\ \sigma_n^2 + s_i^2). \\]
//!
//! The noise *variances* add: the total observation SD is
//! \\(\sqrt{\sigma_n^2 + s_i^2}\\).
//!
//! [`MeanModel::Zero`] fixes \\(\beta = 0\\). [`MeanModel::Constant`] puts a flat
//! (improper) prior on a constant baseline \\(\beta\\) and integrates it out
//! (Rasmussen & Williams 2006, §2.7, eqs. 2.41–2.45). With \\(K = K_\theta(U,U) +
//! \mathrm{diag}(\sigma_n^2 + s_i^2)\\), \\(\mathbf 1\\) the vector of ones and
//! \\(a = \mathbf 1^\top K^{-1}\mathbf 1\\):
//!
//! * \\(\hat\beta = \mathbf 1^\top K^{-1} y / a\\), \\(\alpha = K^{-1}(y - \hat\beta\mathbf 1)\\);
//! * mean \\(\bar f(x) = \hat\beta + k(U,x)^\top\alpha\\);
//! * covariance \\(k(x,x') - k(U,x)^\top K^{-1}k(U,x') + R(x)R(x')/a\\) with
//!   \\(R(x) = 1 - \mathbf 1^\top K^{-1}k(U,x)\\).
//!
//! The velocity is the derivative of the same posterior: mean
//! \\(\partial_{x}\bar f(x) = \partial_{t'}k(U,x)^\top \alpha\\) and variance
//! \\(\partial^2 k(x,x) - \partial_{t'}k^\top K^{-1}\partial_{t'}k + R'(x)^2/a\\), where
//! \\(R'(x) = -\mathbf 1^\top K^{-1}\partial_{t'}k(U,x)\\) (the constant has zero
//! derivative). So the velocity mean is exactly the derivative of the
//! reported curve mean (tested in `tests/gp_properties.rs`).
//!
//! # Marginal likelihood
//!
//! With \\(P = K^{-1}\\) (zero mean) or \\(P = K^{-1} - K^{-1}\mathbf 1\mathbf 1^\top K^{-1}/a\\)
//! (constant mean, R&W eq. 2.45), and \\(p\\) the number of mean parameters,
//!
//! \\[ \log p(y\mid\theta) = -\tfrac12 y^\top P y - \tfrac12\log|K| - \tfrac p2 \log a - \tfrac{n-p}2\log 2\pi, \\]
//!
//! \\[ \frac{\partial \log p}{\partial\theta_j} = \tfrac12 \alpha^\top \dot K_j\alpha - \tfrac12\operatorname{tr}(P\dot K_j),
//! \qquad \alpha = P y. \\]
//!
//! Gradients are with respect to \\((\log\ell, \log\sigma_f^2, \log\sigma_n^2)\\).
//!
//! # Nested replicate noise
//!
//! When each time point was stimulated and harvested separately, the
//! biological replicates at different times are different cultures, and
//! several technical measurements (e.g. enrichments, then injections) are
//! taken of each. The measurements are then not independent: with \\(b(i)\\)
//! the biological unit (time, replicate) of observation \\(i\\) and \\(e(i)\\)
//! its technical unit (time, replicate, technical replicate),
//!
//! \\[ y_i = \beta h + f(u_i) + \eta_{b(i)} + \zeta_{e(i)} + \varepsilon_i,\qquad
//! \eta \sim \mathcal N(0, \sigma_b^2),\ \zeta \sim \mathcal N(0, \sigma_e^2), \\]
//!
//! so \\(K_{ij}\\) gains \\(\sigma_b^2\,[b(i)=b(j)] + \sigma_e^2\,[e(i)=e(j)]\\)
//! ([`ReplicateNoise`], group labels in [`SeriesData::bio`] and
//! [`SeriesData::tech`]). The residual \\(\sigma_n^2\\) is then the
//! lowest level (injection). The latent curve \\(f\\) and its derivative are
//! predicted without the replicate effects. With empty group labels or zero
//! variances the model is exactly the independent-noise model above.

use faer::Mat;
use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};
use crate::kernel::{AnyKernel, KernelKind};
use crate::linalg::{cholesky_jitter, col, gemm, solve_lower, solve_lower_transpose};

const LN_2PI: f64 = 1.837_877_066_409_345_3;

/// GP hyperparameters, shared or pooled across the series of a dataset.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Hyper {
    /// Length-scale \\(\ell\\) in warped-time units. Not comparable across
    /// kernels: always read it together with [`Hyper::kernel`].
    pub length_scale: f64,
    /// Signal variance \\(\sigma_f^2\\).
    pub signal_var: f64,
    /// Extra homoscedastic noise variance \\(\sigma_n^2\\), added to any
    /// per-observation variance.
    pub noise_var: f64,
    /// Kernel family: a run-level setting, never fitted. Absent in bundles
    /// written before ptmcurve 0.4 (= Matérn 5/2).
    #[serde(default)]
    pub kernel: KernelKind,
}

impl Hyper {
    /// The kernel these hyperparameters define.
    pub fn kernel(&self) -> AnyKernel {
        self.kernel.with(self.length_scale, self.signal_var)
    }

    /// Hyperparameters on the log scale: \\((\log\ell, \log\sigma_f^2, \log\sigma_n^2)\\).
    pub fn to_log(&self) -> [f64; 3] {
        [
            self.length_scale.ln(),
            self.signal_var.ln(),
            self.noise_var.ln(),
        ]
    }

    /// Inverse of [`Hyper::to_log`], for kernel `kernel`.
    pub fn from_log(kernel: KernelKind, p: &[f64]) -> Self {
        Self {
            length_scale: p[0].exp(),
            signal_var: p[1].exp(),
            noise_var: p[2].exp(),
            kernel,
        }
    }
}

/// Variances of nested replicate effects (see the module docs).
///
/// Both default to 0, which is the independent-noise model.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct ReplicateNoise {
    /// \\(\sigma_b^2\\): shared by all measurements of one biological unit.
    pub bio_var: f64,
    /// \\(\sigma_e^2\\): shared by all measurements of one technical unit
    /// within a biological unit.
    pub tech_var: f64,
}

/// How the series baseline is modelled.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MeanModel {
    /// Zero prior mean: values are already relative (log-ratios, log fold changes).
    Zero,
    /// Unknown constant baseline with a flat prior, integrated out
    /// (R&W §2.7). Use for absolute log intensities.
    Constant,
}

impl MeanModel {
    fn n_params(self) -> usize {
        match self {
            MeanModel::Zero => 0,
            MeanModel::Constant => 1,
        }
    }
}

/// Observations of one series, already filtered to finite values.
///
/// `obs_var[i]` is the known measurement variance \\(s_i^2\\) of `y[i]`
/// (use 0.0 if unknown); `u[i]` is the (warped) time.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SeriesData {
    /// Inputs (time after warp).
    pub u: Vec<f64>,
    /// Observed values.
    pub y: Vec<f64>,
    /// Known per-observation variance \\(s_i^2\\).
    pub obs_var: Vec<f64>,
    /// Biological-unit label of each observation, or empty for none.
    /// Observations with equal labels share an effect of variance
    /// [`ReplicateNoise::bio_var`].
    pub bio: Vec<u32>,
    /// Technical-unit label of each observation, or empty for none
    /// ([`ReplicateNoise::tech_var`]).
    pub tech: Vec<u32>,
}

impl SeriesData {
    /// Number of observations.
    pub fn len(&self) -> usize {
        self.y.len()
    }

    /// Whether the series has no observations.
    pub fn is_empty(&self) -> bool {
        self.y.is_empty()
    }

    fn check(&self) -> Result<()> {
        if self.u.len() != self.y.len() || self.y.len() != self.obs_var.len() {
            return Err(Error::InvalidInput(
                "u, y and obs_var must have the same length".into(),
            ));
        }
        if self
            .u
            .iter()
            .chain(&self.y)
            .chain(&self.obs_var)
            .any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput(
                "SeriesData must contain only finite values".into(),
            ));
        }
        if self.obs_var.iter().any(|&v| v < 0.0) {
            return Err(Error::InvalidInput("obs_var must be non-negative".into()));
        }
        for (name, g) in [("bio", &self.bio), ("tech", &self.tech)] {
            if !g.is_empty() && g.len() != self.y.len() {
                return Err(Error::InvalidInput(format!(
                    "{name} labels must be empty or one per observation"
                )));
            }
        }
        Ok(())
    }

    fn same_bio(&self, i: usize, j: usize) -> bool {
        !self.bio.is_empty() && self.bio[i] == self.bio[j]
    }

    fn same_tech(&self, i: usize, j: usize) -> bool {
        !self.tech.is_empty() && self.tech[i] == self.tech[j]
    }
}

/// Training covariance \\(K = K_\theta(U,U) + \sigma_b^2 B + \sigma_e^2 E + \mathrm{diag}(\sigma_n^2 + s_i^2)\\).
pub(crate) fn train_cov(s: &SeriesData, h: &Hyper, r: &ReplicateNoise) -> Mat<f64> {
    let k = h.kernel();
    let n = s.len();
    Mat::from_fn(n, n, |i, j| {
        let mut v = k.k(s.u[i] - s.u[j]);
        if s.same_bio(i, j) {
            v += r.bio_var;
        }
        if s.same_tech(i, j) {
            v += r.tech_var;
        }
        if i == j {
            v + h.noise_var + s.obs_var[i]
        } else {
            v
        }
    })
}

/// Posterior of one series, conditioned once and reused for any number of
/// predictions (one Cholesky per series).
#[derive(Debug, Clone)]
pub struct GpPosterior {
    hyper: Hyper,
    rep: ReplicateNoise,
    mean: MeanModel,
    u: Vec<f64>,
    /// Lower Cholesky factor of K.
    l: Mat<f64>,
    /// \\(\alpha = P y\\).
    alpha: Vec<f64>,
    /// \\(L^{-1}\mathbf 1\\) (constant mean only).
    w: Vec<f64>,
    /// \\(a = \mathbf 1^\top K^{-1}\mathbf 1\\) (constant mean only).
    a: f64,
    beta: f64,
    jitter: f64,
}

/// Posterior summaries on a set of prediction inputs.
#[derive(Debug, Clone)]
pub struct Prediction {
    /// Posterior mean of the curve.
    pub f_mean: Vec<f64>,
    /// Full posterior covariance of the curve (m×m).
    pub f_cov: Mat<f64>,
    /// Posterior mean of the derivative \\(df/du\\).
    pub v_mean: Vec<f64>,
    /// Posterior variance of the derivative \\(df/du\\).
    pub v_var: Vec<f64>,
}

impl GpPosterior {
    /// Condition the GP on one series.
    ///
    /// ```
    /// use ptmcurve::gp::{GpPosterior, Hyper, MeanModel, SeriesData};
    /// let s = SeriesData { u: vec![0.0, 15.0, 60.0], y: vec![20.0, 21.0, 20.5], obs_var: vec![0.0; 3], ..Default::default() };
    /// let h = Hyper { length_scale: 20.0, signal_var: 1.0, noise_var: 0.05, kernel: Default::default() };
    /// let post = GpPosterior::fit(&s, h, MeanModel::Constant).unwrap();
    /// let p = post.predict(&[0.0, 30.0]);
    /// assert!(p.f_mean[0] > 19.0 && p.f_mean[0] < 21.0); // not pulled toward 0
    /// ```
    pub fn fit(s: &SeriesData, hyper: Hyper, mean: MeanModel) -> Result<Self> {
        Self::fit_rep(s, hyper, ReplicateNoise::default(), mean)
    }

    /// [`GpPosterior::fit`] with nested replicate noise (see the module docs).
    pub fn fit_rep(
        s: &SeriesData,
        hyper: Hyper,
        rep: ReplicateNoise,
        mean: MeanModel,
    ) -> Result<Self> {
        s.check()?;
        let n = s.len();
        if n == 0 {
            return Err(Error::InvalidInput("empty series".into()));
        }
        let k = train_cov(s, &hyper, &rep);
        let (l, jitter) = cholesky_jitter(
            &k,
            hyper.signal_var + hyper.noise_var + rep.bio_var + rep.tech_var,
        )?;
        let mut z = col(&s.y);
        solve_lower(l.as_ref(), &mut z); // z = L⁻¹ y
        let (w, a, beta) = match mean {
            MeanModel::Zero => (Vec::new(), 0.0, 0.0),
            MeanModel::Constant => {
                let mut wm = Mat::<f64>::from_fn(n, 1, |_, _| 1.0);
                solve_lower(l.as_ref(), &mut wm); // w = L⁻¹ 1
                let w: Vec<f64> = (0..n).map(|i| wm[(i, 0)]).collect();
                let a: f64 = w.iter().map(|x| x * x).sum();
                let wz: f64 = (0..n).map(|i| w[i] * z[(i, 0)]).sum();
                (w, a, wz / a)
            }
        };
        // α = K⁻¹(y − β̂ 1) = L⁻ᵀ (z − β̂ w)
        let mut r = Mat::from_fn(n, 1, |i, _| {
            z[(i, 0)]
                - if mean == MeanModel::Constant {
                    beta * w[i]
                } else {
                    0.0
                }
        });
        solve_lower_transpose(l.as_ref(), &mut r);
        let alpha = (0..n).map(|i| r[(i, 0)]).collect();
        Ok(Self {
            hyper,
            rep,
            mean,
            u: s.u.clone(),
            l,
            alpha,
            w,
            a,
            beta,
            jitter,
        })
    }

    /// Hyperparameters used.
    pub fn hyper(&self) -> Hyper {
        self.hyper
    }

    /// Replicate-noise variances used.
    pub fn replicate_noise(&self) -> ReplicateNoise {
        self.rep
    }

    /// Mean model used.
    pub fn mean_model(&self) -> MeanModel {
        self.mean
    }

    /// Estimated baseline \\(\hat\beta\\) (0 for [`MeanModel::Zero`]).
    pub fn baseline(&self) -> f64 {
        self.beta
    }

    /// Diagonal jitter that had to be added to factor \\(K\\) (usually 0).
    pub fn jitter(&self) -> f64 {
        self.jitter
    }

    /// Posterior mean, full covariance, velocity mean and velocity variance at `x`.
    pub fn predict(&self, x: &[f64]) -> Prediction {
        let k = self.hyper.kernel();
        let n = self.u.len();
        let m = x.len();
        // Cross-covariances: cov(f(U), f(x)) and cov(f(U), f'(x)) = ∂k/∂t'(U, x).
        let mut v = Mat::from_fn(n, m, |i, j| k.k(self.u[i] - x[j]));
        let mut vd = Mat::from_fn(n, m, |i, j| k.dk_dtp(self.u[i] - x[j]));
        let f_mean0: Vec<f64> = (0..m)
            .map(|j| (0..n).map(|i| v[(i, j)] * self.alpha[i]).sum::<f64>() + self.beta)
            .collect();
        let v_mean: Vec<f64> = (0..m)
            .map(|j| (0..n).map(|i| vd[(i, j)] * self.alpha[i]).sum())
            .collect();
        solve_lower(self.l.as_ref(), &mut v); // V = L⁻¹ k(U,x)
        solve_lower(self.l.as_ref(), &mut vd); // Vd = L⁻¹ ∂k(U,x)
        let mut f_cov = Mat::from_fn(m, m, |i, j| k.k(x[i] - x[j]));
        gemm(&mut f_cov, true, v.transpose(), v.as_ref(), -1.0);
        let d0 = k.derivative_var();
        let mut v_var: Vec<f64> = (0..m)
            .map(|j| d0 - (0..n).map(|i| vd[(i, j)] * vd[(i, j)]).sum::<f64>())
            .collect();
        if self.mean == MeanModel::Constant {
            let rf: Vec<f64> = (0..m)
                .map(|j| 1.0 - (0..n).map(|i| self.w[i] * v[(i, j)]).sum::<f64>())
                .collect();
            for j in 0..m {
                for i in 0..m {
                    f_cov[(i, j)] += rf[i] * rf[j] / self.a;
                }
                let rd: f64 = -(0..n).map(|i| self.w[i] * vd[(i, j)]).sum::<f64>();
                v_var[j] += rd * rd / self.a;
            }
        }
        for vv in &mut v_var {
            *vv = vv.max(0.0);
        }
        // Symmetrise against round-off.
        for j in 0..m {
            for i in 0..j {
                let s = 0.5 * (f_cov[(i, j)] + f_cov[(j, i)]);
                f_cov[(i, j)] = s;
                f_cov[(j, i)] = s;
            }
        }
        Prediction {
            f_mean: f_mean0,
            f_cov,
            v_mean,
            v_var,
        }
    }
}

/// Closed-form signal variance of one series with every noise term held at
/// a fixed ratio to it (the opt-in `closed_form` scale mode,
/// [`crate::smooth::ScaleMode`]).
///
/// With \\(\eta_n = \sigma_n^2/\sigma_f^2\\), \\(\eta_b = \sigma_b^2/\sigma_f^2\\) and
/// \\(\eta_e = \sigma_e^2/\sigma_f^2\\) taken from `hyper` and `rep` (the pooled
/// fit), the covariance is \\(K = s^2 K_\eta\\) with
/// \\(K_\eta = R + \eta_n I + \eta_b B + \eta_e E\\), \\(R\\) the kernel's
/// correlation matrix. Then \\(\log|K| = n\log s^2 + \log|K_\eta|\\),
/// \\(y^\top P y = Q/s^2\\) with \\(Q = y^\top P_\eta y\\), and for the
/// constant mean \\(\log a = \log a_\eta - \log s^2\\), so
///
/// \\[ \log p(y\mid s^2) = -\frac{Q}{2s^2} - \frac{n-p}{2}\log s^2 + \text{const},
/// \qquad \hat s^2 = \frac{Q}{n-p}, \\]
///
/// with \\(p\\) the number of mean parameters: \\(\hat s^2 = y^\top K_\eta^{-1}y/n\\)
/// for [`MeanModel::Zero`] and \\(\hat s^2 = (y-\hat\beta\mathbf 1)^\top
/// K_\eta^{-1}(y-\hat\beta\mathbf 1)/(n-1)\\) for [`MeanModel::Constant`]
/// (\\(\hat\beta\\) does not depend on \\(s^2\\)). This is the exact maximiser of
/// [`log_marginal_likelihood_rep`] over \\(s^2\\) at fixed ratios.
///
/// Known per-observation variances are absolute, not proportional to
/// \\(s^2\\), so a series with any `obs_var > 0` is an error. A series with
/// \\(n \le p\\) has no information on \\(s^2\\) and is an error too.
pub fn closed_form_signal_var(
    s: &SeriesData,
    hyper: Hyper,
    rep: ReplicateNoise,
    mean: MeanModel,
) -> Result<f64> {
    s.check()?;
    if s.obs_var.iter().any(|&v| v > 0.0) {
        return Err(Error::InvalidInput(
            "the closed_form scale needs every noise term proportional to the signal variance; \
             this series has known per-observation variances (sigma), which are absolute: \
             use --scale ml"
                .into(),
        ));
    }
    let n = s.len();
    let p = mean.n_params();
    if n <= p {
        return Err(Error::InvalidInput(format!(
            "closed_form scale: {n} observation(s) leave no information on the signal variance"
        )));
    }
    let sf = hyper.signal_var;
    let unit = Hyper {
        signal_var: 1.0,
        noise_var: hyper.noise_var / sf,
        ..hyper
    };
    let urep = ReplicateNoise {
        bio_var: rep.bio_var / sf,
        tech_var: rep.tech_var / sf,
    };
    let k = train_cov(s, &unit, &urep);
    let (l, _) = cholesky_jitter(&k, 1.0 + unit.noise_var + urep.bio_var + urep.tech_var)?;
    let mut z = col(&s.y);
    solve_lower(l.as_ref(), &mut z); // z = L⁻¹ y
    let zz: f64 = (0..n).map(|i| z[(i, 0)] * z[(i, 0)]).sum();
    let q = match mean {
        MeanModel::Zero => zz,
        MeanModel::Constant => {
            let mut w = Mat::<f64>::from_fn(n, 1, |_, _| 1.0);
            solve_lower(l.as_ref(), &mut w); // w = L⁻¹ 1
            let a: f64 = (0..n).map(|i| w[(i, 0)] * w[(i, 0)]).sum();
            let wz: f64 = (0..n).map(|i| w[(i, 0)] * z[(i, 0)]).sum();
            zz - wz * wz / a
        }
    };
    Ok(q.max(0.0) / (n - p) as f64)
}

/// Log marginal likelihood of one series and its gradient with respect to
/// \\((\log\ell, \log\sigma_f^2, \log\sigma_n^2)\\). See the module docs.
pub fn log_marginal_likelihood(
    s: &SeriesData,
    hyper: Hyper,
    mean: MeanModel,
) -> Result<(f64, [f64; 3])> {
    let (v, g) = log_marginal_likelihood_rep(s, hyper, ReplicateNoise::default(), mean)?;
    Ok((v, [g[0], g[1], g[2]]))
}

/// [`log_marginal_likelihood`] with nested replicate noise. The gradient is
/// with respect to \\((\log\ell, \log\sigma_f^2, \log\sigma_n^2,
/// \log\sigma_b^2, \log\sigma_e^2)\\); the last two are 0 when the series
/// has no labels for that level.
pub fn log_marginal_likelihood_rep(
    s: &SeriesData,
    hyper: Hyper,
    rep: ReplicateNoise,
    mean: MeanModel,
) -> Result<(f64, [f64; 5])> {
    s.check()?;
    let n = s.len();
    let p = mean.n_params();
    if n <= p {
        // No information left after integrating out the mean.
        return Ok((0.0, [0.0; 5]));
    }
    let kmat = train_cov(s, &hyper, &rep);
    let (l, _) = cholesky_jitter(
        &kmat,
        hyper.signal_var + hyper.noise_var + rep.bio_var + rep.tech_var,
    )?;
    // K⁻¹ = L⁻ᵀ L⁻¹
    let mut kinv = Mat::<f64>::identity(n, n);
    solve_lower(l.as_ref(), &mut kinv);
    solve_lower_transpose(l.as_ref(), &mut kinv);
    let mut pm = kinv.clone();
    let mut logdet: f64 = (0..n).map(|i| 2.0 * l[(i, i)].ln()).sum();
    if mean == MeanModel::Constant {
        let kh: Vec<f64> = (0..n).map(|i| (0..n).map(|j| kinv[(i, j)]).sum()).collect();
        let a: f64 = kh.iter().sum();
        for i in 0..n {
            for j in 0..n {
                pm[(i, j)] -= kh[i] * kh[j] / a;
            }
        }
        logdet += a.ln();
    }
    let alpha: Vec<f64> = (0..n)
        .map(|i| (0..n).map(|j| pm[(i, j)] * s.y[j]).sum())
        .collect();
    let ypy: f64 = (0..n).map(|i| alpha[i] * s.y[i]).sum();
    let value = -0.5 * ypy - 0.5 * logdet - 0.5 * (n - p) as f64 * LN_2PI;

    let k = hyper.kernel();
    let mut g = [0.0; 5];
    for i in 0..n {
        for j in 0..n {
            let d = s.u[i] - s.u[j];
            let wij = alpha[i] * alpha[j] - pm[(i, j)];
            g[0] += wij * k.dk_dlog_length_scale(d);
            g[1] += wij * k.k(d);
            if s.same_bio(i, j) {
                g[3] += wij * rep.bio_var;
            }
            if s.same_tech(i, j) {
                g[4] += wij * rep.tech_var;
            }
        }
        g[2] += (alpha[i] * alpha[i] - pm[(i, i)]) * hyper.noise_var;
    }
    for gi in &mut g {
        *gi *= 0.5;
    }
    Ok((value, g))
}
