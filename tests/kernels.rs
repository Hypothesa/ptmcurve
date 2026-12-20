//! Every kernel of [`KernelKind`]: properties, analytic derivatives against
//! finite differences, Matérn closed forms against the generic Bessel
//! formula, the explicit error for a missing derivative, and the whole GP
//! (likelihood gradient, velocity = derivative of the mean).
//!
//! Finite differences are central differences with one Richardson step
//! (error O(h⁴)). "Relative error" is |analytic − fd| / max(|fd|, floor),
//! where the floor is 1e-6 of the quantity's natural scale (σ_f²/ℓ^m for an
//! m-th lag derivative) so that zero crossings do not divide by zero.

use faer::{Mat, Side};
use ptmcurve::Error;
use ptmcurve::gp::{
    GpPosterior, Hyper, MeanModel, ReplicateNoise, SeriesData, log_marginal_likelihood_rep,
};
use ptmcurve::kernel::{AnyKernel, KernelKind};

const LS: [f64; 4] = [0.05, 0.7, 3.0, 40.0];
const S: f64 = 1.7;

/// Mean-square differentiability each kind must declare. Exhaustive: a new
/// kernel does not compile here until it is added to these tests.
fn expected_diff_order(k: KernelKind) -> u32 {
    match k {
        KernelKind::Matern52 => 2,
        KernelKind::Matern32 => 1,
        KernelKind::Matern72 => 3,
        KernelKind::SquaredExponential => u32::MAX,
    }
}

/// Matérn smoothness ν, if the kernel is a Matérn kernel.
fn matern_nu(k: KernelKind) -> Option<f64> {
    match k {
        KernelKind::Matern52 => Some(2.5),
        KernelKind::Matern32 => Some(1.5),
        KernelKind::Matern72 => Some(3.5),
        KernelKind::SquaredExponential => None,
    }
}

fn lags(l: f64) -> Vec<f64> {
    // Away from 0 (where some derivatives have a kink) plus both signs.
    [0.05, 0.2, 0.5, 0.9, 1.3, 2.0, 3.1, 4.5]
        .iter()
        .flat_map(|&r| [r * l, -r * l])
        .collect()
}

fn d1(f: impl Fn(f64) -> f64, x: f64, h: f64) -> f64 {
    let c = |h: f64| (f(x + h) - f(x - h)) / (2.0 * h);
    (4.0 * c(h / 2.0) - c(h)) / 3.0
}

fn d2(f: impl Fn(f64) -> f64, x: f64, h: f64) -> f64 {
    let c = |h: f64| (f(x + h) - 2.0 * f(x) + f(x - h)) / (h * h);
    (4.0 * c(h / 2.0) - c(h)) / 3.0
}

fn rel(a: f64, fd: f64, floor: f64) -> f64 {
    (a - fd).abs() / fd.abs().max(floor)
}

#[test]
fn kinds_round_trip_and_declare_differentiability() {
    assert_eq!(KernelKind::default(), KernelKind::Matern52);
    for &k in KernelKind::ALL {
        assert_eq!(k.name().parse::<KernelKind>().unwrap(), k);
        assert_eq!(k.diff_order(), expected_diff_order(k), "{k}");
        let js = serde_json::to_string(&k).unwrap();
        assert_eq!(js, format!("\"{}\"", k.name()));
        assert_eq!(serde_json::from_str::<KernelKind>(&js).unwrap(), k);
        assert_eq!(k.with(1.0, 1.0).kind(), k);
    }
    assert!(
        KernelKind::SquaredExponential
            .label()
            .contains("reference, outside theory")
    );
}

#[test]
fn invalid_kernel_name_lists_valid_ones() {
    let e = "rq".parse::<KernelKind>().unwrap_err().to_string();
    for &k in KernelKind::ALL {
        assert!(e.contains(k.name()), "{e}");
    }
    assert!(e.contains("\"rq\""), "{e}");
}

#[test]
fn value_at_zero_symmetry_decay() {
    for &kind in KernelKind::ALL {
        for &l in &LS {
            let k = kind.with(l, S);
            assert_eq!(k.k(0.0), S, "{kind} k(0)");
            assert_eq!(k.dk_dt(0.0), 0.0, "{kind} k'(0)");
            let mut prev = S;
            for i in 1..=400 {
                let d = l * i as f64 * 0.02;
                assert_eq!(k.k(d), k.k(-d), "{kind} symmetry");
                assert_eq!(k.d2k_dtdtp(d), k.d2k_dtdtp(-d), "{kind} d2k symmetry");
                assert_eq!(k.dk_dt(d), -k.dk_dt(-d), "{kind} dk antisymmetry");
                let v = k.k(d);
                assert!(v <= prev && v >= 0.0, "{kind} not decaying at d = {d}");
                prev = v;
            }
        }
    }
}

#[test]
fn derivative_variance_has_closed_form() {
    for &kind in KernelKind::ALL {
        for &l in &LS {
            let k = kind.with(l, S);
            // Var f' and Var f'' at zero lag.
            let (v1, v2) = match matern_nu(kind) {
                Some(nu) => (
                    S * nu / ((nu - 1.0) * l * l),
                    (nu > 2.0).then(|| S * 3.0 * nu * nu / ((nu - 1.0) * (nu - 2.0) * l.powi(4))),
                ),
                None => (S / (l * l), Some(3.0 * S / l.powi(4))),
            };
            assert!(rel(k.derivative_var(), v1, 0.0) < 1e-13, "{kind} Var f'");
            match (v2, k.d4k_dt2dtp2(0.0)) {
                (Some(v), Ok(a)) => assert!(rel(a, v, 0.0) < 1e-13, "{kind} Var f''"),
                (None, Err(_)) => {}
                (want, got) => panic!("{kind}: Var f'' expected {want:?}, got {got:?}"),
            }
        }
    }
}

#[test]
fn positive_semidefinite_on_random_grids() {
    let mut seed = 12345u64;
    let mut unif = || {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    for &kind in KernelKind::ALL {
        for &l in &LS {
            for _ in 0..5 {
                let n = 30;
                let t: Vec<f64> = (0..n).map(|_| 10.0 * unif()).collect();
                let k = kind.with(l, S);
                let m = Mat::from_fn(n, n, |i, j| k.k(t[i] - t[j]));
                let ev = m.self_adjoint_eigenvalues(Side::Lower).unwrap();
                let min = ev.iter().copied().fold(f64::INFINITY, f64::min);
                assert!(
                    min >= -1e-12 * n as f64 * S,
                    "{kind} ℓ {l}: min eigenvalue {min:e}"
                );
            }
        }
    }
}

#[test]
fn analytic_derivatives_match_finite_differences() {
    let mut worst = 0.0f64;
    for &kind in KernelKind::ALL {
        for &l in &LS {
            let k = kind.with(l, S);
            let h = 1e-3 * l;
            for d in lags(l) {
                let e = rel(k.dk_dt(d), d1(|x| k.k(x), d, h), 1e-6 * S / l);
                assert!(e < 1e-6, "{kind} ℓ {l} d {d}: dk/dt rel {e:e}");
                worst = worst.max(e);
                // ∂²k/∂t∂t' = −φ''(d) = −d/dd φ'(d)
                let e = rel(
                    k.d2k_dtdtp(d),
                    -d1(|x| k.dk_dt(x), d, h),
                    1e-6 * S / (l * l),
                );
                assert!(e < 1e-6, "{kind} ℓ {l} d {d}: d2k rel {e:e}");
                worst = worst.max(e);
                if let Ok(a) = k.d4k_dt2dtp2(d) {
                    // φ'''' = −(d²/dd²)(−φ'') ; use the analytic ∂²k/∂t∂t'
                    let fd = -d2(|x| k.d2k_dtdtp(x), d, h);
                    let e = rel(a, fd, 1e-6 * S / l.powi(4));
                    assert!(e < 1e-6, "{kind} ℓ {l} d {d}: d4k rel {e:e}");
                    worst = worst.max(e);
                }
                let e = rel(
                    k.dk_dlog_length_scale(d),
                    d1(|x| kind.with(l * x.exp(), S).k(d), 0.0, 1e-3),
                    1e-6 * S,
                );
                assert!(e < 1e-6, "{kind} ℓ {l} d {d}: dk/dlogℓ rel {e:e}");
                worst = worst.max(e);
                let e = rel(
                    k.dk_dlog_signal_var(d),
                    d1(|x| kind.with(l, S * x.exp()).k(d), 0.0, 1e-3),
                    1e-6 * S,
                );
                assert!(e < 1e-6, "{kind} ℓ {l} d {d}: dk/dlogσ² rel {e:e}");
                worst = worst.max(e);
            }
        }
    }
    eprintln!("kernel derivatives vs finite differences: max relative error {worst:e}");
}

/// K_ν(z) = ∫₀^∞ exp(−z cosh t) cosh(ν t) dt, by the trapezoid rule (the
/// integrand is analytic and decays doubly exponentially, so the rule
/// converges geometrically).
fn bessel_k(nu: f64, z: f64) -> f64 {
    let h = 1e-3;
    let mut sum = 0.5; // t = 0: exp(-z) cosh 0, scaled by exp(z) below
    let mut i = 1;
    loop {
        let t = i as f64 * h;
        let log_term = -z * (t.cosh() - 1.0) + nu * t;
        if log_term < -60.0 && t > 1.0 {
            break;
        }
        sum += (-z * (t.cosh() - 1.0)).exp() * (nu * t).cosh();
        i += 1;
    }
    sum * h * (-z).exp()
}

#[test]
fn matern_closed_forms_match_bessel_formula() {
    let sqrt_pi = std::f64::consts::PI.sqrt();
    let mut worst = 0.0f64;
    for &kind in KernelKind::ALL {
        let Some(nu) = matern_nu(kind) else { continue };
        let gamma = match kind {
            KernelKind::Matern32 => sqrt_pi / 2.0,
            KernelKind::Matern52 => 3.0 * sqrt_pi / 4.0,
            KernelKind::Matern72 => 15.0 * sqrt_pi / 8.0,
            KernelKind::SquaredExponential => unreachable!(),
        };
        for &l in &LS {
            let k = kind.with(l, S);
            for i in 1..=60 {
                let d = l * 0.05 * i as f64;
                let z = (2.0 * nu).sqrt() * d / l;
                let generic = S * 2f64.powf(1.0 - nu) / gamma * z.powf(nu) * bessel_k(nu, z);
                let e = rel(k.k(d), generic, 0.0);
                assert!(
                    e < 1e-10,
                    "{kind} ℓ {l} d {d}: closed form vs Bessel rel {e:e}"
                );
                worst = worst.max(e);
            }
        }
    }
    eprintln!("Matérn closed forms vs Bessel formula: max relative error {worst:e}");
}

#[test]
fn acceleration_is_an_error_where_the_process_has_no_second_derivative() {
    let k = KernelKind::Matern32.with(3.0, 1.0);
    for d in [0.0, 0.5, -2.0] {
        match k.d4k_dt2dtp2(d) {
            Err(Error::NotDifferentiable {
                kernel,
                order,
                available,
            }) => {
                assert_eq!((kernel, order, available), ("matern32", 2, 1));
            }
            other => panic!("expected NotDifferentiable, got {other:?}"),
        }
    }
    let msg = k.d4k_dt2dtp2(1.0).unwrap_err().to_string();
    assert!(msg.contains("matern32") && msg.contains("order 2"), "{msg}");
    for &kind in KernelKind::ALL {
        let r = kind.with(3.0, 1.0).d4k_dt2dtp2(0.7);
        assert_eq!(r.is_ok(), kind.diff_order() >= 2, "{kind}");
        if let Ok(v) = r {
            assert!(v.is_finite());
        }
    }
}

fn series() -> SeriesData {
    SeriesData {
        u: vec![0.0, 0.0, 5.0, 5.0, 15.0, 15.0, 60.0, 60.0],
        y: vec![0.1, -0.2, 1.3, 0.9, 1.8, 2.2, 0.4, 0.7],
        obs_var: vec![0.0, 0.0, 0.02, 0.0, 0.0, 0.0, 0.0, 0.05],
        bio: vec![0, 1, 2, 3, 4, 5, 6, 7],
        tech: Vec::new(),
    }
}

fn hyper(kind: KernelKind, l: f64) -> Hyper {
    Hyper {
        length_scale: l,
        signal_var: 0.8,
        noise_var: 0.05,
        kernel: kind,
    }
}

#[test]
fn marginal_likelihood_gradient_matches_finite_differences() {
    let rep = ReplicateNoise {
        bio_var: 0.03,
        tech_var: 0.0,
    };
    let s = series();
    for &kind in KernelKind::ALL {
        for mean in [MeanModel::Zero, MeanModel::Constant] {
            for l in [2.0, 12.0, 50.0] {
                let h = hyper(kind, l);
                let (_, g) = log_marginal_likelihood_rep(&s, h, rep, mean).unwrap();
                let f = |j: usize, x: f64| {
                    let mut p = h.to_log();
                    let mut r = rep;
                    if j < 3 {
                        p[j] += x;
                    } else {
                        r.bio_var *= x.exp();
                    }
                    log_marginal_likelihood_rep(&s, Hyper::from_log(kind, &p), r, mean)
                        .unwrap()
                        .0
                };
                for (j, &gj) in g.iter().enumerate().take(4) {
                    let fd = d1(|x| f(j, x), 0.0, 1e-3);
                    let e = rel(gj, fd, 1e-6);
                    assert!(
                        e < 1e-6,
                        "{kind} {mean:?} ℓ {l} θ{j}: {gj} vs fd {fd} (rel {e:e})"
                    );
                }
            }
        }
    }
}

#[test]
fn velocity_is_the_derivative_of_the_mean_for_every_kernel() {
    let s = series();
    for &kind in KernelKind::ALL {
        for mean in [MeanModel::Zero, MeanModel::Constant] {
            let post = GpPosterior::fit_rep(&s, hyper(kind, 10.0), ReplicateNoise::default(), mean)
                .unwrap();
            for x in [1.0, 7.5, 33.0] {
                let p = post.predict(&[x]);
                let fd = d1(|t| post.predict(&[t]).f_mean[0], x, 1e-3);
                let e = rel(p.v_mean[0], fd, 1e-6);
                assert!(
                    e < 1e-6,
                    "{kind} {mean:?} x {x}: v {} vs fd {fd}",
                    p.v_mean[0]
                );
                assert!(p.v_var[0].is_finite() && p.v_var[0] >= 0.0);
            }
        }
    }
}

#[test]
fn any_kernel_dispatch_matches_kind() {
    for &kind in KernelKind::ALL {
        let k: AnyKernel = kind.with(2.0, 1.0);
        assert_eq!(k.kind(), kind);
    }
}
