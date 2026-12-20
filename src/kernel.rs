//! Stationary covariance kernels and their analytic derivatives.
//!
//! A kernel is chosen once per run ([`KernelKind`], CLI `--kernel`) and is
//! never fitted per series; its length-scale \\(\ell\\) and signal variance
//! \\(\sigma_f^2\\) are the pooled hyperparameters ([`crate::gp::Hyper`]).
//! Every kernel is a function of the signed lag \\(d = t - t'\\) on the
//! (warped) time axis, \\(k(t,t') = \varphi(d)\\), and implements [`Kernel`]:
//!
//! | quantity | as a function of \\(\varphi\\) | used for |
//! |---|---|---|
//! | [`Kernel::k`] | \\(\varphi(d)\\) | curve covariance |
//! | [`Kernel::dk_dt`] | \\(\varphi'(d)\\) | — |
//! | [`Kernel::dk_dtp`] | \\(-\varphi'(d)\\) | cov(f(t), f'(t')): velocity mean |
//! | [`Kernel::d2k_dtdtp`] | \\(-\varphi''(d)\\) | cov(f'(t), f'(t')): velocity variance |
//! | [`Kernel::d4k_dt2dtp2`] | \\(\varphi''''(d)\\) | cov(f''(t), f''(t')): acceleration (error if f'' does not exist) |
//! | [`Kernel::dk_dlog_length_scale`] | \\(\partial\varphi/\partial\log\ell\\) | marginal-likelihood gradient |
//! | \\(\partial k/\partial\log\sigma_f^2\\) | \\(\varphi(d)\\) | marginal-likelihood gradient |
//!
//! A Matérn process with smoothness \\(\nu\\) is \\(m\\) times mean-square
//! differentiable iff \\(m < \nu\\) (Rasmussen & Williams 2006, §4.2.1), and
//! the derivative process \\(f^{(m)}\\) has covariance
//! \\(\partial^{2m}k/\partial t^m\partial t'^m\\). [`Kernel::DIFF_ORDER`] is
//! that \\(m\\); a request for a higher derivative is an
//! [`Error::NotDifferentiable`], never NaN.
//!
//! # Adding a kernel
//!
//! Write one type that implements [`Kernel`] and add one line to the
//! `kernels!` list at the end of this module: [`KernelKind`] (CLI, bundle)
//! and the dispatching [`AnyKernel`] are generated from that list.
//!
//! # Matérn 5/2 (the default)
//!
//! With \\(r = |d|/\ell\\),
//!
//! \\[ k(t,t') = \sigma_f^2 \left(1 + \sqrt5\, r + \tfrac53 r^2\right) e^{-\sqrt5 r}. \\]
//!
//! Twice mean-square differentiable (\\(\nu = 5/2\\)).
//!
//! | quantity | formula |
//! |---|---|
//! | \\(\partial k/\partial t\\) | \\(-\sigma_f^2 \frac{5 d}{3\ell^2}(1+\sqrt5 r)e^{-\sqrt5 r}\\) |
//! | \\(\partial k/\partial t'\\) | \\(-\partial k/\partial t\\) |
//! | \\(\partial^2 k/\partial t\,\partial t'\\) | \\(\sigma_f^2\frac{5}{3\ell^2}(1+\sqrt5 r-5r^2)e^{-\sqrt5 r}\\) |
//! | \\(\partial^4 k/\partial t^2\partial t'^2\\) | \\(\sigma_f^2\frac{25}{3\ell^4}(3-5\sqrt5 r+5r^2)e^{-\sqrt5 r}\\) |
//! | \\(\partial k/\partial \log\ell\\) | \\(\sigma_f^2 \frac53 r^2 (1+\sqrt5 r) e^{-\sqrt5 r}\\) |
//! | \\(\partial k/\partial \log\sigma_f^2\\) | \\(k\\) |
//!
//! These are ported from `GPDerivative` in the Python package (≤ 0.2) and
//! agree with it to ≤1e-10 relative error (see `tests/parity.rs`).

use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};

const SQRT5: f64 = 2.236_067_977_499_79;

/// A stationary covariance kernel \\(k(t,t') = \varphi(t - t')\\) with
/// length-scale \\(\ell\\) and signal variance \\(\sigma_f^2\\). See the module docs.
pub trait Kernel: Copy {
    /// Name used on the command line and in bundles.
    const NAME: &'static str;
    /// Human-readable label for help texts, figures and reports.
    const LABEL: &'static str;
    /// Number of mean-square derivatives of the process (`u32::MAX` for infinitely many).
    const DIFF_ORDER: u32;

    /// Create a kernel.
    fn new(length_scale: f64, signal_var: f64) -> Self;

    /// \\(k(t,t')\\) as a function of the signed lag \\(d = t - t'\\).
    fn k(&self, d: f64) -> f64;

    /// \\(\partial k/\partial t\\) at signed lag \\(d = t - t'\\).
    fn dk_dt(&self, d: f64) -> f64;

    /// \\(\partial k/\partial t'\\) at signed lag \\(d = t - t'\\); equals \\(-\partial k/\partial t\\).
    #[inline]
    fn dk_dtp(&self, d: f64) -> f64 {
        -self.dk_dt(d)
    }

    /// Mixed partial \\(\partial^2 k/\partial t\,\partial t'\\) at lag \\(d\\):
    /// the covariance of the derivative process.
    fn d2k_dtdtp(&self, d: f64) -> f64;

    /// \\(\partial^4 k/\partial t^2\partial t'^2\\) at lag \\(d\\): the covariance
    /// of the second-derivative (acceleration) process, or
    /// [`Error::NotDifferentiable`] if the process has no second derivative.
    fn d4k_dt2dtp2(&self, d: f64) -> Result<f64>;

    /// \\(\partial k/\partial \log\ell\\) at lag \\(d\\) (for marginal-likelihood gradients).
    fn dk_dlog_length_scale(&self, d: f64) -> f64;

    /// \\(\partial k/\partial \log\sigma_f^2\\) at lag \\(d\\); equals \\(k\\).
    #[inline]
    fn dk_dlog_signal_var(&self, d: f64) -> f64 {
        self.k(d)
    }

    /// Variance of the derivative process, \\(\operatorname{Var} f'(t)\\).
    #[inline]
    fn derivative_var(&self) -> f64 {
        self.d2k_dtdtp(0.0)
    }
}

/// The error for a derivative of order `order` that kernel `name` lacks.
#[allow(dead_code)] // used by kernels without a second derivative
fn not_differentiable(name: &'static str, order: u32, has: u32) -> Error {
    Error::NotDifferentiable {
        kernel: name,
        order,
        available: has,
    }
}

/// Matérn 5/2 kernel with length-scale \\(\ell\\) and signal variance \\(\sigma_f^2\\).
///
/// ```
/// use ptmcurve::kernel::{Kernel, Matern52};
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

impl Kernel for Matern52 {
    const NAME: &'static str = "matern52";
    const LABEL: &'static str = "Matérn 5/2";
    const DIFF_ORDER: u32 = 2;

    fn new(length_scale: f64, signal_var: f64) -> Self {
        Self {
            length_scale,
            signal_var,
        }
    }

    #[inline]
    fn k(&self, d: f64) -> f64 {
        let r = d.abs() / self.length_scale;
        self.signal_var * (1.0 + SQRT5 * r + (5.0 / 3.0) * r * r) * (-SQRT5 * r).exp()
    }

    #[inline]
    fn dk_dt(&self, d: f64) -> f64 {
        let l = self.length_scale;
        let r = d.abs() / l;
        -self.signal_var * (5.0 * d / (3.0 * l * l)) * (1.0 + SQRT5 * r) * (-SQRT5 * r).exp()
    }

    #[inline]
    fn d2k_dtdtp(&self, d: f64) -> f64 {
        let l = self.length_scale;
        let r = d.abs() / l;
        self.signal_var
            * (5.0 / (3.0 * l * l))
            * (1.0 + SQRT5 * r - 5.0 * r * r)
            * (-SQRT5 * r).exp()
    }

    #[inline]
    fn d4k_dt2dtp2(&self, d: f64) -> Result<f64> {
        let l = self.length_scale;
        let r = d.abs() / l;
        Ok(self.signal_var
            * (25.0 / (3.0 * l.powi(4)))
            * (3.0 - 5.0 * SQRT5 * r + 5.0 * r * r)
            * (-SQRT5 * r).exp())
    }

    #[inline]
    fn dk_dlog_length_scale(&self, d: f64) -> f64 {
        let r = d.abs() / self.length_scale;
        self.signal_var * (5.0 / 3.0) * r * r * (1.0 + SQRT5 * r) * (-SQRT5 * r).exp()
    }
}

/// Generates [`KernelKind`] and [`AnyKernel`] from the list of kernel types.
macro_rules! kernels {
    ($( $(#[$attr:meta])* $variant:ident => $ty:ident, $name:literal ),+ $(,)?) => {
        /// Which kernel a run uses: a run-level setting, never fitted per series.
        ///
        /// Serialised (bundles) and parsed (CLI) by [`Kernel::NAME`]; a bundle
        /// without a kernel is Matérn 5/2.
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
        pub enum KernelKind {
            $( $(#[$attr])* #[serde(rename = $name)] $variant, )+
        }

        /// A kernel of any kind, dispatching to the concrete type.
        #[derive(Debug, Clone, Copy, PartialEq)]
        pub enum AnyKernel {
            $( #[doc = concat!("[`", stringify!($ty), "`].")] $variant($ty), )+
        }

        impl KernelKind {
            /// Every kind, in the order of the list.
            pub const ALL: &'static [KernelKind] = &[$( KernelKind::$variant ),+];

            /// Name used on the command line and in bundles.
            pub fn name(self) -> &'static str {
                match self { $( KernelKind::$variant => <$ty as Kernel>::NAME, )+ }
            }

            /// Human-readable label.
            pub fn label(self) -> &'static str {
                match self { $( KernelKind::$variant => <$ty as Kernel>::LABEL, )+ }
            }

            /// Number of mean-square derivatives of the process.
            pub fn diff_order(self) -> u32 {
                match self { $( KernelKind::$variant => <$ty as Kernel>::DIFF_ORDER, )+ }
            }

            /// The kernel with these parameters.
            pub fn with(self, length_scale: f64, signal_var: f64) -> AnyKernel {
                match self {
                    $( KernelKind::$variant => AnyKernel::$variant(<$ty as Kernel>::new(length_scale, signal_var)), )+
                }
            }
        }

        impl AnyKernel {
            /// Its kind.
            pub fn kind(&self) -> KernelKind {
                match self { $( AnyKernel::$variant(_) => KernelKind::$variant, )+ }
            }
            /// [`Kernel::k`].
            #[inline]
            pub fn k(&self, d: f64) -> f64 {
                match self { $( AnyKernel::$variant(k) => k.k(d), )+ }
            }
            /// [`Kernel::dk_dt`].
            #[inline]
            pub fn dk_dt(&self, d: f64) -> f64 {
                match self { $( AnyKernel::$variant(k) => k.dk_dt(d), )+ }
            }
            /// [`Kernel::dk_dtp`].
            #[inline]
            pub fn dk_dtp(&self, d: f64) -> f64 {
                match self { $( AnyKernel::$variant(k) => k.dk_dtp(d), )+ }
            }
            /// [`Kernel::d2k_dtdtp`].
            #[inline]
            pub fn d2k_dtdtp(&self, d: f64) -> f64 {
                match self { $( AnyKernel::$variant(k) => k.d2k_dtdtp(d), )+ }
            }
            /// [`Kernel::d4k_dt2dtp2`].
            #[inline]
            pub fn d4k_dt2dtp2(&self, d: f64) -> Result<f64> {
                match self { $( AnyKernel::$variant(k) => k.d4k_dt2dtp2(d), )+ }
            }
            /// [`Kernel::dk_dlog_length_scale`].
            #[inline]
            pub fn dk_dlog_length_scale(&self, d: f64) -> f64 {
                match self { $( AnyKernel::$variant(k) => k.dk_dlog_length_scale(d), )+ }
            }
            /// [`Kernel::dk_dlog_signal_var`].
            #[inline]
            pub fn dk_dlog_signal_var(&self, d: f64) -> f64 {
                match self { $( AnyKernel::$variant(k) => k.dk_dlog_signal_var(d), )+ }
            }
            /// [`Kernel::derivative_var`].
            #[inline]
            pub fn derivative_var(&self) -> f64 {
                match self { $( AnyKernel::$variant(k) => k.derivative_var(), )+ }
            }
        }

        // The serde/CLI name in the list must be the type's Kernel::NAME.
        $( const _: () = assert!(const_str_eq($name, <$ty as Kernel>::NAME)); )+

        impl std::fmt::Display for KernelKind {
            fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str(self.name())
            }
        }

        impl std::str::FromStr for KernelKind {
            type Err = Error;
            fn from_str(s: &str) -> Result<Self> {
                KernelKind::ALL
                    .iter()
                    .copied()
                    .find(|k| k.name() == s)
                    .ok_or_else(|| Error::InvalidInput(format!(
                        "unknown kernel {s:?}; valid kernels: {}",
                        KernelKind::ALL.iter().map(|k| k.name()).collect::<Vec<_>>().join(", ")
                    )))
            }
        }
    };
}

kernels! {
    /// Matérn 5/2 (the default).
    #[default]
    Matern52 => Matern52, "matern52",
}

const fn const_str_eq(a: &str, b: &str) -> bool {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    if a.len() != b.len() {
        return false;
    }
    let mut i = 0;
    while i < a.len() {
        if a[i] != b[i] {
            return false;
        }
        i += 1;
    }
    true
}
