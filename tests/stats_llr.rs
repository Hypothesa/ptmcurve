//! Log-likelihood-ratio statistic: identity with the marginal likelihoods,
//! baseline invariance, cache = uncached, and a quick null calibration.
//! (The full calibration for every kernel is in `tests/stats_gate.rs`.)

use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::gp::{Hyper, MeanModel, ReplicateNoise, SeriesData, log_marginal_likelihood_rep};
use ptmcurve::kernel::KernelKind;
use ptmcurve::smooth::{HyperMode, SmoothOptions, smooth};
use ptmcurve::stats::{StatsOptions, compute, llr_null, llr_test};
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rand_distr::StandardNormal;

fn hyper(kernel: KernelKind) -> Hyper {
    Hyper {
        length_scale: 15.0,
        signal_var: 1.0,
        noise_var: 0.2,
        kernel,
    }
}

/// 4 times × 2 biological replicates × 2 technical repeats.
fn nested_series(y: impl Fn(usize) -> f64) -> SeriesData {
    let mut s = SeriesData::default();
    let mut i = 0;
    for (ti, t) in [0.0, 5.0, 15.0, 60.0].into_iter().enumerate() {
        for r in 0..2u32 {
            for e in 0..2u32 {
                s.u.push(t);
                s.y.push(y(i));
                s.obs_var.push(if i % 3 == 0 { 0.05 } else { 0.0 });
                s.bio.push(ti as u32 * 2 + r);
                s.tech.push((ti as u32 * 2 + r) * 2 + e);
                i += 1;
            }
        }
    }
    s
}

#[test]
fn llr_equals_difference_of_marginal_likelihoods() {
    let rep = ReplicateNoise {
        bio_var: 0.1,
        tech_var: 0.05,
    };
    let s = nested_series(|i| 20.0 + (i as f64 * 0.7).sin());
    for &k in KernelKind::ALL {
        for mean in [MeanModel::Zero, MeanModel::Constant] {
            let h = hyper(k);
            let (l1, _) = log_marginal_likelihood_rep(&s, h, rep, mean).unwrap();
            let h0 = Hyper {
                signal_var: 0.0,
                ..h
            };
            let (l0, _) = log_marginal_likelihood_rep(&s, h0, rep, mean).unwrap();
            let t = llr_test(&s, h, rep, mean, 99, 1).unwrap();
            assert!(
                (t.llr - (l1 - l0)).abs() < 1e-9 * (1.0 + (l1 - l0).abs()),
                "{k} {mean:?}: {} vs {}",
                t.llr,
                l1 - l0
            );
        }
    }
}

#[test]
fn constant_mean_statistic_ignores_the_baseline() {
    let rep = ReplicateNoise {
        bio_var: 0.1,
        tech_var: 0.0,
    };
    let s = nested_series(|i| (i as f64 * 0.3).cos());
    let mut s2 = s.clone();
    for y in &mut s2.y {
        *y += 17.0;
    }
    let h = hyper(KernelKind::Matern52);
    let a = llr_test(&s, h, rep, MeanModel::Constant, 999, 3).unwrap();
    let b = llr_test(&s2, h, rep, MeanModel::Constant, 999, 3).unwrap();
    assert!((a.llr - b.llr).abs() < 1e-8, "{} vs {}", a.llr, b.llr);
    assert_eq!(a.p, b.p);
    // Same pattern, same seed: the same null.
    assert_eq!(
        llr_null(&s, h, rep, MeanModel::Constant, 999, 3).unwrap(),
        llr_null(&s2, h, rep, MeanModel::Constant, 999, 3).unwrap()
    );
}

fn dataset(n_sites: usize, seed: u64) -> Dataset {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut obs = Vec::new();
    for site in 0..n_sites {
        for t in [0.0, 5.0, 15.0, 60.0] {
            for r in 0..2 {
                // Every 7th site misses one value: several design patterns.
                let missing = site % 7 == 0 && t == 15.0 && r == 1;
                let v: f64 = rng.sample(StandardNormal);
                obs.push(Observation {
                    site_id: format!("s{site}"),
                    condition: "A".into(),
                    replicate: format!("{r}"),
                    time: t,
                    value: if missing { f64::NAN } else { 20.0 + 0.5 * v },
                    sigma: None,
                    tech_replicate: None,
                });
            }
        }
    }
    let meta = DatasetMeta {
        dataset_id: "toy".into(),
        time_unit: "min".into(),
        value_type: ValueType::Log2Intensity,
        warp: Warp::Identity,
    };
    Dataset::new(meta, obs).unwrap()
}

#[test]
fn cached_equals_uncached() {
    let ds = dataset(40, 5);
    let opts = SmoothOptions {
        hyper: HyperMode::Fixed(hyper(KernelKind::Matern52)),
        ..Default::default()
    };
    let res = smooth(&ds, &opts).unwrap();
    let so = StatsOptions {
        n_sim: 499,
        seed: 11,
        ..Default::default()
    };
    let st = compute(&ds, &res, &so).unwrap();
    assert!(st.is_enabled());
    assert_eq!(st.n_patterns, 2);
    for (s, r) in ds.series().iter().zip(&st.series) {
        let t = llr_test(
            &s.data,
            res.hyper,
            res.replicate_noise,
            res.mean_model,
            so.n_sim,
            so.seed,
        )
        .unwrap();
        assert_eq!(r.llr, Some(t.llr));
        assert_eq!(r.p_llr, Some(t.p));
    }
}

#[test]
fn disabled_and_closed_form_are_reported_not_computed() {
    let ds = dataset(5, 1);
    let res = smooth(
        &ds,
        &SmoothOptions {
            hyper: HyperMode::Fixed(hyper(KernelKind::Matern52)),
            ..Default::default()
        },
    )
    .unwrap();
    let st = compute(&ds, &res, &StatsOptions::disabled()).unwrap();
    assert!(!st.is_enabled() && st.series.is_empty());
    let res_cf = smooth(
        &ds,
        &SmoothOptions {
            hyper: HyperMode::Fixed(hyper(KernelKind::Matern52)),
            scale: ptmcurve::smooth::ScaleMode::ClosedForm,
            ..Default::default()
        },
    )
    .unwrap();
    let st = compute(&ds, &res_cf, &StatsOptions::default()).unwrap();
    assert_eq!(
        st.status,
        ptmcurve::stats::StatsStatus::Disabled {
            reason: ptmcurve::smooth::CLOSED_FORM_STATS_DISABLED.into()
        }
    );
}

#[test]
fn quick_null_calibration() {
    // Series drawn from the null at the hyperparameters used for testing.
    let h = hyper(KernelKind::Matern52);
    let rep = ReplicateNoise {
        bio_var: 0.1,
        tech_var: 0.05,
    };
    let template = nested_series(|_| 0.0);
    let n0 = Hyper {
        signal_var: 0.0,
        ..h
    };
    // Null covariance draw by Cholesky of the dense matrix.
    let n = template.len();
    let k0: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let mut v = 0.0;
                    if template.bio[i] == template.bio[j] {
                        v += rep.bio_var;
                    }
                    if template.tech[i] == template.tech[j] {
                        v += rep.tech_var;
                    }
                    if i == j {
                        v += n0.noise_var + template.obs_var[i];
                    }
                    v
                })
                .collect()
        })
        .collect();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let s: f64 = k0[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            l[i][j] = if i == j { s.sqrt() } else { s / l[j][j] };
        }
    }
    let null = llr_null(&template, h, rep, MeanModel::Constant, 999, 7).unwrap();
    let p_of = |v: f64| {
        let ge = null.len() - null.partition_point(|&x| x < v);
        (1 + ge) as f64 / (null.len() + 1) as f64
    };
    let mut rng = StdRng::seed_from_u64(99);
    let reps = 4000;
    let mut rej = 0;
    for _ in 0..reps {
        let z: Vec<f64> = (0..n).map(|_| rng.sample(StandardNormal)).collect();
        let mut s = template.clone();
        for i in 0..n {
            s.y[i] = 3.0 + (0..=i).map(|k| l[i][k] * z[k]).sum::<f64>();
        }
        let t = llr_test(&s, h, rep, MeanModel::Constant, 999, 7).unwrap();
        assert_eq!(t.p, p_of(t.llr));
        if t.p <= 0.05 {
            rej += 1;
        }
    }
    let rate = rej as f64 / reps as f64;
    assert!((0.04..=0.06).contains(&rate), "rejection rate {rate}");
}
