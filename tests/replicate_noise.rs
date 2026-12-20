//! Nested replicate noise: gradient, reduction to the independent model,
//! recovery of the variance components, and the design-table plumbing.

use proptest::prelude::*;
use ptmcurve::data::*;
use ptmcurve::gp::{
    GpPosterior, Hyper, MeanModel, ReplicateNoise, SeriesData, log_marginal_likelihood,
    log_marginal_likelihood_rep,
};
use ptmcurve::hyper::{ReplicateLevels, fit_pooled, initial_guess};
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rand_distr::StandardNormal;

/// A design like PXD000293: `times` × `n_bio` biological units ×
/// `n_tech` technical units × `n_inj` injections.
fn nested_series(
    times: &[f64],
    n_bio: usize,
    n_tech: usize,
    n_inj: usize,
    y: impl Fn(usize) -> f64,
) -> SeriesData {
    let mut s = SeriesData::default();
    let mut k = 0;
    for (ti, &t) in times.iter().enumerate() {
        for b in 0..n_bio {
            for e in 0..n_tech {
                for _ in 0..n_inj {
                    s.u.push(t);
                    s.y.push(y(k));
                    s.obs_var.push(0.0);
                    s.bio.push((ti * n_bio + b) as u32);
                    s.tech.push(((ti * n_bio + b) * n_tech + e) as u32);
                    k += 1;
                }
            }
        }
    }
    s
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]

    #[test]
    fn gradient_matches_finite_differences(
        ys in prop::collection::vec(-2.0f64..2.0, 36),
        l in 5.0f64..60.0, sf in 0.2f64..3.0, sn in 0.01f64..0.5,
        sb in 0.01f64..0.5, se in 0.01f64..0.5, constant in any::<bool>(),
    ) {
        let s = nested_series(&[0.0, 10.0, 30.0], 3, 2, 2, |k| ys[k]);
        let mm = if constant { MeanModel::Constant } else { MeanModel::Zero };
        let h = Hyper { length_scale: l, signal_var: sf, noise_var: sn, kernel: Default::default() };
        let r = ReplicateNoise { bio_var: sb, tech_var: se };
        let (_, g) = log_marginal_likelihood_rep(&s, h, r, mm).unwrap();
        let p0 = [l.ln(), sf.ln(), sn.ln(), sb.ln(), se.ln()];
        let f = |p: [f64; 5]| {
            let h = Hyper::from_log(Default::default(), &p[..3]);
            let r = ReplicateNoise { bio_var: p[3].exp(), tech_var: p[4].exp() };
            log_marginal_likelihood_rep(&s, h, r, mm).unwrap().0
        };
        for j in 0..5 {
            let e = 1e-5;
            let mut pp = p0; pp[j] += e;
            let mut pm = p0; pm[j] -= e;
            let fd = (f(pp) - f(pm)) / (2.0 * e);
            prop_assert!((g[j] - fd).abs() <= 1e-5 * (1.0 + fd.abs()), "param {j}: {} vs {}", g[j], fd);
        }
    }
}

#[test]
fn zero_replicate_variances_are_the_independent_model() {
    let s = nested_series(&[0.0, 5.0, 20.0, 60.0], 3, 2, 2, |k| {
        (k as f64 * 0.37).sin()
    });
    let h = Hyper {
        length_scale: 15.0,
        signal_var: 0.8,
        noise_var: 0.05,
        kernel: Default::default(),
    };
    let mut plain = s.clone();
    plain.bio.clear();
    plain.tech.clear();
    for mm in [MeanModel::Zero, MeanModel::Constant] {
        let a = log_marginal_likelihood(&plain, h, mm).unwrap();
        let b = log_marginal_likelihood_rep(&s, h, ReplicateNoise::default(), mm).unwrap();
        assert_eq!(a.0, b.0);
        assert_eq!(&a.1[..], &b.1[..3]);
        let pa = GpPosterior::fit(&plain, h, mm)
            .unwrap()
            .predict(&[2.0, 40.0]);
        let pb = GpPosterior::fit_rep(&s, h, ReplicateNoise::default(), mm)
            .unwrap()
            .predict(&[2.0, 40.0]);
        assert_eq!(pa.f_mean, pb.f_mean);
        assert_eq!(pa.v_var, pb.v_var);
    }
}

#[test]
fn shared_biological_effect_widens_the_curve_band() {
    // Same data; attributing within-time spread to shared biological effects
    // leaves less information about f than treating every run as independent.
    let s = nested_series(&[0.0, 10.0, 30.0], 3, 3, 2, |k| (k as f64 * 0.91).cos());
    let h = Hyper {
        length_scale: 15.0,
        signal_var: 1.0,
        noise_var: 0.05,
        kernel: Default::default(),
    };
    let iid = GpPosterior::fit_rep(&s, h, ReplicateNoise::default(), MeanModel::Constant)
        .unwrap()
        .predict(&[10.0]);
    let nested = GpPosterior::fit_rep(
        &s,
        h,
        ReplicateNoise {
            bio_var: 0.3,
            tech_var: 0.1,
        },
        MeanModel::Constant,
    )
    .unwrap()
    .predict(&[10.0]);
    assert!(nested.f_cov[(0, 0)] > 2.0 * iid.f_cov[(0, 0)]);
}

#[test]
fn pooled_fit_recovers_nested_variances() {
    let times = [0.0, 5.0, 10.0, 20.0, 30.0, 60.0];
    let truth = Hyper {
        length_scale: 20.0,
        signal_var: 1.0,
        noise_var: 0.04,
        kernel: Default::default(),
    };
    let (sb, se): (f64, f64) = (0.25, 0.09);
    let k = truth.kernel();
    let n = times.len();
    let kmat = faer::Mat::from_fn(n, n, |i, j| {
        k.k(times[i] - times[j]) + if i == j { 1e-10 } else { 0.0 }
    });
    let llt = kmat.llt(faer::Side::Lower).unwrap();
    let l = llt.L();
    let mut rng = StdRng::seed_from_u64(11);
    let mut normal = || rng.sample::<f64, _>(StandardNormal);
    let mut series = Vec::new();
    for _ in 0..400 {
        let z: Vec<f64> = (0..n).map(|_| normal()).collect();
        let f: Vec<f64> = (0..n)
            .map(|i| (0..=i).map(|j| l[(i, j)] * z[j]).sum())
            .collect();
        let bio: Vec<f64> = (0..n * 3).map(|_| sb.sqrt() * normal()).collect();
        let tech: Vec<f64> = (0..n * 9).map(|_| se.sqrt() * normal()).collect();
        let eps: Vec<f64> = (0..n * 18)
            .map(|_| truth.noise_var.sqrt() * normal())
            .collect();
        series.push(nested_series(&times, 3, 3, 2, |kk| {
            let ti = kk / 18;
            let b = kk / 6;
            let e = kk / 2;
            20.0 + f[ti] + bio[b] + tech[e] + eps[kk]
        }));
    }
    let refs: Vec<&SeriesData> = series.iter().collect();
    assert_eq!(
        ReplicateLevels::detect(&refs),
        ReplicateLevels {
            bio: true,
            tech: true
        }
    );
    let (init, prior) = initial_guess(&refs, MeanModel::Constant, Default::default());
    let fit = fit_pooled(&refs, MeanModel::Constant, init, prior, 200).unwrap();
    let r = fit.replicate_noise;
    let rel = |a: f64, b: f64| (a - b).abs() / b;
    assert!(rel(r.bio_var, sb) < 0.15, "bio {}", r.bio_var);
    assert!(rel(r.tech_var, se) < 0.15, "tech {}", r.tech_var);
    assert!(
        rel(fit.hyper.noise_var, truth.noise_var) < 0.15,
        "noise {}",
        fit.hyper.noise_var
    );
}

#[test]
fn singleton_units_estimate_no_replicate_level() {
    // One measurement per (time, replicate): labels stay empty, nothing extra
    // is estimated, and the fit is the independent-noise fit.
    let mut obs = vec![];
    for s in 0..30 {
        for (t, rep) in [
            (0.0, "1"),
            (0.0, "2"),
            (10.0, "1"),
            (10.0, "2"),
            (30.0, "1"),
        ] {
            obs.push(Observation {
                site_id: format!("s{s}"),
                condition: "c".into(),
                replicate: rep.into(),
                time: t,
                value: (s as f64 + t).sin(),
                sigma: None,
                tech_replicate: None,
            });
        }
    }
    let ds = Dataset::new(
        DatasetMeta {
            dataset_id: "x".into(),
            time_unit: "min".into(),
            value_type: ValueType::Log2Fc,
            warp: Warp::Identity,
        },
        obs,
    )
    .unwrap();
    let series = ds.series();
    assert!(
        series
            .iter()
            .all(|s| s.data.bio.is_empty() && s.data.tech.is_empty())
    );
    let refs: Vec<&SeriesData> = series.iter().map(|s| &s.data).collect();
    assert_eq!(ReplicateLevels::detect(&refs), ReplicateLevels::default());
}

#[test]
fn units_are_per_time_and_replicate() {
    // Replicate "A" at two times is two biological units (separate cultures).
    let mut obs = vec![];
    for (t, rep, tech) in [
        (0.0, "A", "1"),
        (0.0, "A", "1"),
        (0.0, "A", "2"),
        (5.0, "A", "1"),
        (5.0, "B", "1"),
    ] {
        obs.push(Observation {
            site_id: "s".into(),
            condition: "c".into(),
            replicate: rep.into(),
            time: t,
            value: 1.0,
            sigma: None,
            tech_replicate: Some(tech.into()),
        });
    }
    let ds = Dataset::new(
        DatasetMeta {
            dataset_id: "x".into(),
            time_unit: "min".into(),
            value_type: ValueType::Log2Fc,
            warp: Warp::Identity,
        },
        obs,
    )
    .unwrap();
    let s = &ds.series()[0].data;
    assert_eq!(s.bio, vec![0, 0, 0, 1, 2]);
    assert_eq!(s.tech, vec![0, 0, 1, 2, 3]);
}
