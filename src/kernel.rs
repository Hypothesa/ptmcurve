//! Matérn 5/2 covariance kernel and its analytic derivatives.
//!
//! With signed lag \\(d = t - t'\\) and \\(r = |d|/\ell\\),
//!
//! \\[ k(t,t') = \sigma_f^2 \left(1 + \sqrt5\, r + \tfrac53 r^2\right) e^{-\sqrt5 r}. \\]
//!
//! The process is twice mean-square differentiable (Rasmussen & Williams 2006,
//! §4.2.1: a Matérn process with \\(\nu = 5/2\\) is \\(k\\)-times MS
//! differentiable iff \\(k < \nu\\)), so the derivative process \\(f'\\) exists
//! and has covariance \\(\partial^2 k / \partial t\,\partial t'\\).
//!
//! | quantity | formula |
//! |---|---|
//! | \\(\partial k/\partial t\\) | \\(-\sigma_f^2 \frac{5 d}{3\ell^2}(1+\sqrt5 r)e^{-\sqrt5 r}\\) |
//! | \\(\partial k/\partial t'\\) | \\(-\partial k/\partial t\\) |
//! | \\(\partial^2 k/\partial t\,\partial t'\\) | \\(\sigma_f^2\frac{5}{3\ell^2}(1+\sqrt5 r-5r^2)e^{-\sqrt5 r}\\) |
//! | \\(\partial k/\partial \log\ell\\) | \\(\sigma_f^2 \frac53 r^2 (1+\sqrt5 r) e^{-\sqrt5 r}\\) |
//! | \\(\partial k/\partial \log\sigma_f^2\\) | \\(k\\) |
//!
//! These are ported from `GPDerivative` in the Python reference and agree with
//! it to ≤1e-10 relative error (see `tests/parity.rs`).

const SQRT5: f64 = 2.236_067_977_499_79;

/// Matérn 5/2 kernel with length-scale \\(\ell\\) and signal variance \\(\sigma_f^2\\).
///
/// ```
/// use phospho_velocity::kernel::Matern52;
/// let k = Matern52::new(10.0, 2.0);
/// assert_eq!(k.k(0.0), 2.0);
/// // ∂k/∂t vanishes at zero lag
/// assert_eq!(k.dk_dt(0.0), 0.0);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Matern52 {
    /// Length-scale \\(\ell > 0\\), in (warped) time units.
    pub length_scale: f64,
    /// Signal variance \\(\sigma_f^2 > 0\\).
    pub signal_var: f64,
}

impl Matern52 {
    /// Create a kernel.
    pub fn new(length_scale: f64, signal_var: f64) -> Self {
        Self {
            length_scale,
            signal_var,
        }
    }

    /// \\(k(t,t')\\) as a function of the signed lag \\(d = t - t'\\).
    #[inline]
    pub fn k(&self, d: f64) -> f64 {
        let r = d.abs() / self.length_scale;
        self.signal_var * (1.0 + SQRT5 * r + (5.0 / 3.0) * r * r) * (-SQRT5 * r).exp()
    }

    /// \\(\partial k/\partial t\\) at signed lag \\(d = t - t'\\).
    #[inline]
    pub fn dk_dt(&self, d: f64) -> f64 {
        let l = self.length_scale;
        let r = d.abs() / l;
        -self.signal_var * (5.0 * d / (3.0 * l * l)) * (1.0 + SQRT5 * r) * (-SQRT5 * r).exp()
    }

    /// \\(\partial k/\partial t'\\) at signed lag \\(d = t - t'\\); equals \\(-\partial k/\partial t\\).
    #[inline]
    pub fn dk_dtp(&self, d: f64) -> f64 {
        -self.dk_dt(d)
    }

    /// Mixed partial \\(\partial^2 k/\partial t\,\partial t'\\) at lag \\(d\\):
    /// the covariance of the derivative process.
    #[inline]
    pub fn d2k_dtdtp(&self, d: f64) -> f64 {
        let l = self.length_scale;
        let r = d.abs() / l;
        self.signal_var
            * (5.0 / (3.0 * l * l))
            * (1.0 + SQRT5 * r - 5.0 * r * r)
            * (-SQRT5 * r).exp()
    }

    /// \\(\partial k/\partial \log\ell\\) at lag \\(d\\) (for marginal-likelihood gradients).
    #[inline]
    pub fn dk_dlog_length_scale(&self, d: f64) -> f64 {
        let r = d.abs() / self.length_scale;
        self.signal_var * (5.0 / 3.0) * r * r * (1.0 + SQRT5 * r) * (-SQRT5 * r).exp()
    }

    /// Variance of the derivative process, \\(\operatorname{Var} f'(t) = \frac{5\sigma_f^2}{3\ell^2}\\).
    #[inline]
    pub fn derivative_var(&self) -> f64 {
        self.d2k_dtdtp(0.0)
    }
}
