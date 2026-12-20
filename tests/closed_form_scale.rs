//! The experimental `closed_form` scale ([`ScaleMode::ClosedForm`]).

use faer::{Mat, Side};
use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::gp::{
    Hyper, MeanModel, ReplicateNoise, SeriesData, closed_form_signal_var,
    log_marginal_likelihood_rep,
};
use ptmcurve::kernel::KernelKind;
use ptmcurve::smooth::{ScaleMode, SmoothOptions, smooth};

fn series() -> SeriesData {
    // Two biological replicates per time, two technical measurements each.
    let times: [f64; 4] = [0.0, 5.0, 15.0, 60.0];
    let (mut u, mut y, mut bio, mut tech) = (vec![], vec![], vec![], vec![]);
    let mut c = 0u32;
    for (ti, &t) in times.iter().enumerate() {
        for b in 0..2u32 {
            for e in 0..2u32 {
                u.push(t);
                y.push(0.4 * (t / 12.0f64).sin() + 0.13 * ((c * 7 + 3) % 11) as f64 / 11.0);
                bio.push(ti as u32 * 2 + b);
                tech.push((ti as u32 * 2 + b) * 2 + e);
                c += 1;
            }
        }
    }
    let n = u.len();
    SeriesData {
        u,
        y,
        obs_var: vec![0.0; n],
        bio,
        tech,
    }
}

const REP: ReplicateNoise = ReplicateNoise {
    bio_var: 0.04,
    tech_var: 0.01,
};

fn pooled(kernel: KernelKind) -> Hyper {
    Hyper {
        length_scale: 9.0,
        signal_var: 0.7,
        noise_var: 0.02,
        kernel,
    }
}

/// log p(y | s²) with every noise term at the pooled ratio to s².
fn lml_at(s: &SeriesData, h: Hyper, mean: MeanModel, s2: f64) -> f64 {
    let f = s2 / h.signal_var;
    let hh = Hyper {
        signal_var: s2,
        noise_var: h.noise_var * f,
        ..h
    };
    let r = ReplicateNoise {
        bio_var: REP.bio_var * f,
        tech_var: REP.tech_var * f,
    };
    log_marginal_likelihood_rep(s, hh, r, mean).unwrap().0
}

/// d log p / d log s² at fixed ratios: every variance scales with s², so
/// the slope is the sum of the analytic gradient over all log-variances.
fn slope_at(s: &SeriesData, h: Hyper, mean: MeanModel, s2: f64) -> f64 {
    let f = s2 / h.signal_var;
    let hh = Hyper {
        signal_var: s2,
        noise_var: h.noise_var * f,
        ..h
    };
    let r = ReplicateNoise {
        bio_var: REP.bio_var * f,
        tech_var: REP.tech_var * f,
    };
    let g = log_marginal_likelihood_rep(s, hh, r, mean).unwrap().1;
    g[1] + g[2] + g[3] + g[4]
}

/// Numerical maximiser: bisection on the slope in log s² over [lo, hi]
/// (the log likelihood is concave in log s² at fixed ratios).
fn argmax_log(slope: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    assert!(slope(lo.exp()) > 0.0 && slope(hi.exp()) < 0.0);
    for _ in 0..200 {
        let m = 0.5 * (lo + hi);
        if slope(m.exp()) > 0.0 { lo = m } else { hi = m }
    }
    (0.5 * (lo + hi)).exp()
}

#[test]
fn closed_form_equals_the_numerical_maximiser_with_replicate_terms() {
    let s = series();
    let mut worst = 0.0f64;
    for &kernel in KernelKind::ALL {
        for mean in [MeanModel::Zero, MeanModel::Constant] {
            let h = pooled(kernel);
            let cf = closed_form_signal_var(&s, h, REP, mean).unwrap();
            let num = argmax_log(|s2| slope_at(&s, h, mean, s2), -12.0, 6.0);
            let rel = (cf - num).abs() / num;
            worst = worst.max(rel);
            assert!(
                rel < 1e-8,
                "{kernel} {mean:?}: closed form {cf} vs maximiser {num} (rel {rel:e})"
            );
            // and it is a maximum: the derivative in log s² vanishes
            let e: f64 = 1e-4;
            let d = (lml_at(&s, h, mean, cf * e.exp()) - lml_at(&s, h, mean, cf * (-e).exp()))
                / (2.0 * e);
            assert!(d.abs() < 1e-6, "{kernel} {mean:?}: slope {d:e}");
        }
    }
    eprintln!("closed-form s² vs numerical maximiser: max relative difference {worst:e}");
}

#[test]
fn closed_form_does_not_depend_on_the_pooled_signal_variance() {
    // Only the ratios η = σ²_noise / σ_f² enter: scaling all pooled variances
    // together leaves s² unchanged.
    let s = series();
    let h = pooled(KernelKind::Matern52);
    let a = closed_form_signal_var(&s, h, REP, MeanModel::Constant).unwrap();
    let k = 37.0;
    let h2 = Hyper {
        signal_var: h.signal_var * k,
        noise_var: h.noise_var * k,
        ..h
    };
    let r2 = ReplicateNoise {
        bio_var: REP.bio_var * k,
        tech_var: REP.tech_var * k,
    };
    let b = closed_form_signal_var(&s, h2, r2, MeanModel::Constant).unwrap();
    assert!((a - b).abs() / a < 1e-12, "{a} vs {b}");
}

#[test]
fn closed_form_covariance_is_positive_definite() {
    let s = series();
    for &kernel in KernelKind::ALL {
        let h = pooled(kernel);
        let s2 = closed_form_signal_var(&s, h, REP, MeanModel::Constant).unwrap();
        let f = s2 / h.signal_var;
        let k = h.kernel.with(h.length_scale, s2);
        let n = s.len();
        let m = Mat::from_fn(n, n, |i, j| {
            let mut v = k.k(s.u[i] - s.u[j]);
            if s.bio[i] == s.bio[j] {
                v += REP.bio_var * f;
            }
            if s.tech[i] == s.tech[j] {
                v += REP.tech_var * f;
            }
            if i == j {
                v += h.noise_var * f;
            }
            v
        });
        let ev = m.self_adjoint_eigenvalues(Side::Lower).unwrap();
        assert!(ev[0] > 0.0, "{kernel}: smallest eigenvalue {}", ev[0]);
    }
}

#[test]
fn known_sigma_is_an_explicit_error() {
    let mut s = series();
    s.obs_var[3] = 0.01;
    let e = closed_form_signal_var(&s, pooled(KernelKind::Matern52), REP, MeanModel::Zero)
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("per-observation") && e.contains("--scale ml"),
        "{e}"
    );

    // and from smooth(), before any fitting
    let ds = dataset(Some(0.1));
    let opts = SmoothOptions {
        scale: ScaleMode::ClosedForm,
        ..Default::default()
    };
    let e = smooth(&ds, &opts).unwrap_err().to_string();
    assert!(e.contains("sigma") && e.contains("--scale ml"), "{e}");
}

fn dataset(sigma: Option<f64>) -> Dataset {
    let mut obs = Vec::new();
    for site in 0..30 {
        for (r, rep) in ["r1", "r2"].into_iter().enumerate() {
            for (k, &t) in [0.0, 5.0, 15.0, 60.0].iter().enumerate() {
                let amp = 0.3 + 0.2 * (site % 4) as f64;
                obs.push(Observation {
                    site_id: format!("S{site}"),
                    condition: "c".into(),
                    replicate: rep.into(),
                    time: t,
                    value: 20.0
                        + amp * (t / 15.0f64).sin()
                        + 0.05 * ((site * 3 + k + 5 * r) % 7) as f64,
                    sigma,
                    tech_replicate: None,
                });
            }
        }
    }
    Dataset::new(
        DatasetMeta {
            dataset_id: "cf".into(),
            time_unit: "min".into(),
            value_type: ValueType::Log2Intensity,
            warp: Warp::Identity,
        },
        obs,
    )
    .unwrap()
}

#[test]
fn closed_form_run_sets_a_scale_per_series_and_ml_is_unchanged() {
    let ds = dataset(None);
    let ml = smooth(&ds, &SmoothOptions::default()).unwrap();
    let cf = smooth(
        &ds,
        &SmoothOptions {
            scale: ScaleMode::ClosedForm,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(ml.hyper, cf.hyper, "the pooled fit is the same");
    let s2: Vec<f64> = cf.series.iter().filter_map(|s| s.signal_var).collect();
    assert_eq!(s2.len(), cf.series.len());
    assert!(ml.series.iter().all(|s| s.signal_var.is_none()));
    // series differ in amplitude, so their scales differ
    let (lo, hi) = s2
        .iter()
        .fold((f64::INFINITY, 0.0f64), |(a, b), &v| (a.min(v), b.max(v)));
    assert!(hi > 2.0 * lo, "scales {lo}..{hi}");
}
