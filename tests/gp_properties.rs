//! Property tests of the GP core: analytic derivatives vs finite differences,
//! velocity = derivative of the posterior mean, marginal-likelihood gradient,
//! and the constant-mean (baseline) behaviour.

use proptest::prelude::*;
use ptmcurve::gp::{GpPosterior, Hyper, MeanModel, SeriesData, log_marginal_likelihood};
use ptmcurve::kernel::{Kernel, Matern52};

fn series_strategy() -> impl Strategy<Value = SeriesData> {
    (2usize..7).prop_flat_map(|n| {
        (
            prop::collection::vec(0.0f64..100.0, n),
            prop::collection::vec(-3.0f64..3.0, n),
            prop::collection::vec(0.0f64..0.5, n),
        )
            .prop_map(|(mut u, y, s)| {
                u.sort_by(|a, b| a.partial_cmp(b).unwrap());
                SeriesData {
                    u,
                    y,
                    obs_var: s.iter().map(|x| x * x).collect(),
                    ..Default::default()
                }
            })
    })
}

fn hyper_strategy() -> impl Strategy<Value = Hyper> {
    (2.0f64..80.0, 0.1f64..4.0, 1e-4f64..0.5).prop_map(|(l, s, n)| Hyper {
        length_scale: l,
        signal_var: s,
        noise_var: n,
        kernel: Default::default(),
    })
}

proptest! {
    #[test]
    fn kernel_derivatives_match_finite_differences(l in 0.5f64..80.0, s in 0.1f64..5.0, d in -150.0f64..150.0) {
        let k = Matern52::new(l, s);
        let h = 1e-5 * l;
        let fd = (k.k(d + h) - k.k(d - h)) / (2.0 * h);
        prop_assert!((k.dk_dt(d) - fd).abs() <= 1e-6 * s / l + 1e-8 * fd.abs());
        // ∂²k/∂t∂t' = −∂/∂d (∂k/∂t)
        let fd2 = -(k.dk_dt(d + h) - k.dk_dt(d - h)) / (2.0 * h);
        prop_assert!((k.d2k_dtdtp(d) - fd2).abs() <= 1e-6 * s / (l * l) + 1e-7 * fd2.abs());
        // ∂k/∂log ℓ
        let e: f64 = 1e-6;
        let fdl = (Matern52::new(l * e.exp(), s).k(d) - Matern52::new(l * (-e).exp(), s).k(d)) / (2.0 * e);
        prop_assert!((k.dk_dlog_length_scale(d) - fdl).abs() <= 1e-6 * s);
    }

    #[test]
    fn velocity_is_derivative_of_posterior_mean(s in series_strategy(), h in hyper_strategy(), x in 0.0f64..100.0, constant in any::<bool>()) {
        let mm = if constant { MeanModel::Constant } else { MeanModel::Zero };
        let post = GpPosterior::fit(&s, h, mm).unwrap();
        let e = 1e-5 * h.length_scale;
        let p = post.predict(&[x - e, x, x + e]);
        let fd = (p.f_mean[2] - p.f_mean[0]) / (2.0 * e);
        let scale = 1.0 + p.v_mean[1].abs() + s.y.iter().fold(0.0f64, |a, b| a.max(b.abs())) / h.length_scale;
        prop_assert!((p.v_mean[1] - fd).abs() <= 1e-6 * scale, "{} vs {}", p.v_mean[1], fd);
    }

    #[test]
    fn velocity_variance_matches_finite_difference_of_covariance(s in series_strategy(), h in hyper_strategy(), x in 0.0f64..100.0, constant in any::<bool>()) {
        // Var f'(x) = lim [Var f(x+e) + Var f(x-e) − 2 Cov(f(x+e), f(x-e))] / (2e)²
        let mm = if constant { MeanModel::Constant } else { MeanModel::Zero };
        let post = GpPosterior::fit(&s, h, mm).unwrap();
        let e = 1e-3 * h.length_scale;
        let p = post.predict(&[x - e, x + e]);
        let c = &p.f_cov;
        let fd = (c[(0, 0)] + c[(1, 1)] - 2.0 * c[(0, 1)]) / (4.0 * e * e);
        let exact = post.predict(&[x]).v_var[0];
        let prior = h.kernel().derivative_var();
        prop_assert!((exact - fd).abs() <= 1e-3 * prior, "{} vs {}", exact, fd);
    }

    #[test]
    fn lml_gradient_matches_finite_differences(s in series_strategy(), h in hyper_strategy(), constant in any::<bool>()) {
        let mm = if constant { MeanModel::Constant } else { MeanModel::Zero };
        let (_, g) = log_marginal_likelihood(&s, h, mm).unwrap();
        let p0 = h.to_log();
        for j in 0..3 {
            let e = 1e-5;
            let mut pp = p0; pp[j] += e;
            let mut pm = p0; pm[j] -= e;
            let fp = log_marginal_likelihood(&s, Hyper::from_log(Default::default(), &pp), mm).unwrap().0;
            let fm = log_marginal_likelihood(&s, Hyper::from_log(Default::default(), &pm), mm).unwrap().0;
            let fd = (fp - fm) / (2.0 * e);
            prop_assert!((g[j] - fd).abs() <= 1e-5 * (1.0 + fd.abs()), "param {j}: {} vs {}", g[j], fd);
        }
    }

    #[test]
    fn constant_mean_is_shift_equivariant(s in series_strategy(), h in hyper_strategy(), shift in -30.0f64..30.0) {
        let post0 = GpPosterior::fit(&s, h, MeanModel::Constant).unwrap();
        let mut s2 = s.clone();
        for y in &mut s2.y { *y += shift; }
        let post1 = GpPosterior::fit(&s2, h, MeanModel::Constant).unwrap();
        let grid = [0.0, 25.0, 50.0, 100.0];
        let (a, b) = (post0.predict(&grid), post1.predict(&grid));
        for j in 0..grid.len() {
            prop_assert!((b.f_mean[j] - a.f_mean[j] - shift).abs() < 1e-7 * (1.0 + shift.abs()));
            prop_assert!((b.v_mean[j] - a.v_mean[j]).abs() < 1e-7);
            prop_assert!((b.f_cov[(j, j)] - a.f_cov[(j, j)]).abs() < 1e-9);
        }
        let l0 = log_marginal_likelihood(&s, h, MeanModel::Constant).unwrap().0;
        let l1 = log_marginal_likelihood(&s2, h, MeanModel::Constant).unwrap().0;
        prop_assert!((l0 - l1).abs() < 1e-7);
    }
}

#[test]
fn zero_mean_on_absolute_intensities_is_biased_but_constant_mean_is_not() {
    // Deviation 1 (bug 1): a zero-mean GP pulls log2 intensities (~25) toward 0
    // between and beyond observations; the constant-mean model does not.
    let s = SeriesData {
        u: vec![0.0, 15.0, 60.0],
        y: vec![25.0, 26.0, 25.5],
        obs_var: vec![0.04; 3],
        ..Default::default()
    };
    let h = Hyper {
        length_scale: 30.0,
        signal_var: 1.0,
        noise_var: 1e-6,
        kernel: Default::default(),
    };
    let z = GpPosterior::fit(&s, h, MeanModel::Zero)
        .unwrap()
        .predict(&[37.5, 120.0]);
    let c = GpPosterior::fit(&s, h, MeanModel::Constant)
        .unwrap()
        .predict(&[37.5, 120.0]);
    // between points the zero-mean curve already sags below both neighbours
    assert!(
        z.f_mean[0] < 25.0 && c.f_mean[0] > 25.0,
        "{} {}",
        z.f_mean[0],
        c.f_mean[0]
    );
    // past the last point it decays toward 0, the constant-mean curve toward the baseline
    assert!(z.f_mean[1] < 15.0, "zero mean {}", z.f_mean[1]);
    assert!(
        (c.f_mean[1] - 25.5).abs() < 1.0,
        "constant mean {}",
        c.f_mean[1]
    );
}

#[test]
fn bands_widen_between_points() {
    let s = SeriesData {
        u: vec![0.0, 60.0],
        y: vec![0.0, 1.0],
        obs_var: vec![0.01; 2],
        ..Default::default()
    };
    let h = Hyper {
        length_scale: 20.0,
        signal_var: 1.0,
        noise_var: 1e-4,
        kernel: Default::default(),
    };
    let p = GpPosterior::fit(&s, h, MeanModel::Constant)
        .unwrap()
        .predict(&[0.0, 30.0, 60.0]);
    assert!(p.f_cov[(1, 1)] > 2.0 * p.f_cov[(0, 0)]);
    assert!(p.f_cov[(1, 1)] > 2.0 * p.f_cov[(2, 2)]);
}
