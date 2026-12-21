//! Contrasts and velocity probabilities (type B). The full coverage gate
//! (≥ 5000 series, 0.95 ± 0.01) is in `tests/stats_gate.rs`.

use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::gp::{GpPosterior, Hyper, MeanModel, ReplicateNoise};
use ptmcurve::kernel::KernelKind;
use ptmcurve::smooth::{HyperMode, SmoothOptions, smooth};
use ptmcurve::stats::special::normal_cdf;
use ptmcurve::stats::{StatsOptions, compute};
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rand_distr::StandardNormal;

const TIMES: [f64; 4] = [0.0, 5.0, 15.0, 60.0];

fn hyper() -> Hyper {
    Hyper {
        length_scale: 20.0,
        signal_var: 1.0,
        noise_var: 0.25,
        kernel: KernelKind::Matern52,
    }
}

/// Series drawn from the model: y = beta + f(t) + noise, 2 replicates per time.
fn model_dataset(n: usize, h: Hyper, vt: ValueType, seed: u64) -> Dataset {
    model_with_truth(n, h, vt, seed).0
}

/// As [`model_dataset`], also returning the true curve values per site.
fn model_with_truth(n: usize, h: Hyper, vt: ValueType, seed: u64) -> (Dataset, Vec<Vec<f64>>) {
    let k = h.kernel();
    let m = TIMES.len();
    let mut l = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in 0..=i {
            let c = k.k(TIMES[i] - TIMES[j]);
            let s = c - (0..j).map(|q| l[i][q] * l[j][q]).sum::<f64>();
            l[i][j] = if i == j { s.sqrt() } else { s / l[j][j] };
        }
    }
    let mut rng = StdRng::seed_from_u64(seed);
    let mut obs = Vec::new();
    let mut truth = Vec::new();
    for site in 0..n {
        let z: Vec<f64> = (0..m).map(|_| rng.sample(StandardNormal)).collect();
        truth.push(
            (0..m)
                .map(|i| (0..=i).map(|q| l[i][q] * z[q]).sum())
                .collect(),
        );
        let base = if vt == ValueType::Log2Intensity {
            20.0
        } else {
            0.0
        };
        for (i, &t) in TIMES.iter().enumerate() {
            let f: f64 = (0..=i).map(|q| l[i][q] * z[q]).sum();
            for r in 0..2 {
                let e: f64 = rng.sample(StandardNormal);
                obs.push(Observation {
                    site_id: format!("s{site:05}"),
                    condition: "A".into(),
                    replicate: r.to_string(),
                    time: t,
                    value: base + f + h.noise_var.sqrt() * e,
                    sigma: None,
                    tech_replicate: None,
                });
            }
        }
    }
    let meta = DatasetMeta {
        dataset_id: "model".into(),
        time_unit: "min".into(),
        value_type: vt,
        warp: Warp::Identity,
    };
    (Dataset::new(meta, obs).unwrap(), truth)
}

fn fixed(h: Hyper) -> SmoothOptions {
    SmoothOptions {
        hyper: HyperMode::Fixed(h),
        ..Default::default()
    }
}

#[test]
fn contrast_matches_posterior_covariance() {
    let ds = model_dataset(3, hyper(), ValueType::Log2Intensity, 1);
    let res = smooth(&ds, &fixed(hyper())).unwrap();
    let st = compute(
        &ds,
        &res,
        &StatsOptions {
            n_sim: 99,
            ..Default::default()
        },
    )
    .unwrap();
    let series = ds.series();
    for c in &st.contrasts {
        let s = &series[c.series];
        let post = GpPosterior::fit_rep(
            &s.data,
            hyper(),
            ReplicateNoise::default(),
            MeanModel::Constant,
        )
        .unwrap();
        let p = post.predict(&[c.time, c.ref_time]);
        if c.is_ref {
            assert!(c.mean.is_none());
            assert_eq!(c.ref_time, TIMES[0]);
            continue;
        }
        let m = p.f_mean[0] - p.f_mean[1];
        let sd = (p.f_cov[(0, 0)] + p.f_cov[(1, 1)] - 2.0 * p.f_cov[(0, 1)]).sqrt();
        assert!((c.mean.unwrap() - m).abs() < 1e-12);
        assert!((c.sd.unwrap() - sd).abs() < 1e-12);
        assert!((c.p_gt0.unwrap() + c.p_lt0.unwrap() - 1.0).abs() < 1e-12);
        assert!((c.p_gt0.unwrap() - normal_cdf(m / sd)).abs() < 1e-15);
        let pv = normal_cdf(p.v_mean[0] / p.v_var[0].sqrt());
        assert!((c.p_velocity_gt0 - pv).abs() < 1e-12);
    }
    // Each series: one row per distinct time, the first one the reference.
    assert_eq!(st.contrasts.len(), 3 * TIMES.len());
}

#[test]
fn ref_time_option_and_out_of_range() {
    let ds = model_dataset(2, hyper(), ValueType::Log2Fc, 2);
    let res = smooth(&ds, &fixed(hyper())).unwrap();
    let opts = |r| StatsOptions {
        n_sim: 99,
        ref_time: Some(r),
        ..Default::default()
    };
    let st = compute(&ds, &res, &opts(15.0)).unwrap();
    assert!(st.contrasts.iter().all(|c| c.ref_time == 15.0));
    assert_eq!(st.contrasts.iter().filter(|c| c.is_ref).count(), 2);
    // Outside the observed range: no extrapolated contrasts.
    let st = compute(&ds, &res, &opts(500.0)).unwrap();
    assert!(
        st.contrasts
            .iter()
            .all(|c| c.mean.is_none() && c.bfdr.is_none())
    );
}

#[test]
fn bayes_fdr_is_a_running_mean() {
    let ds = model_dataset(200, hyper(), ValueType::Log2Intensity, 3);
    let res = smooth(&ds, &fixed(hyper())).unwrap();
    let st = compute(
        &ds,
        &res,
        &StatsOptions {
            n_sim: 99,
            ..Default::default()
        },
    )
    .unwrap();
    let mut v: Vec<(f64, f64)> = st
        .contrasts
        .iter()
        .filter_map(|c| c.bfdr.map(|b| (c.p_gt0.unwrap().max(c.p_lt0.unwrap()), b)))
        .collect();
    assert_eq!(v.len(), 200 * (TIMES.len() - 1));
    v.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut sum = 0.0;
    for (k, (pd, b)) in v.iter().enumerate() {
        sum += 1.0 - pd;
        assert!((b - sum / (k + 1) as f64).abs() < 1e-12);
    }
}

#[test]
fn velocity_probability_flips_with_the_sign_of_the_data() {
    let ds = model_dataset(5, hyper(), ValueType::Log2Fc, 4);
    let mut neg = ds.clone();
    for o in &mut neg.observations {
        o.value = -o.value;
    }
    let so = StatsOptions {
        n_sim: 99,
        ..Default::default()
    };
    let a = compute(&ds, &smooth(&ds, &fixed(hyper())).unwrap(), &so).unwrap();
    let b = compute(&neg, &smooth(&neg, &fixed(hyper())).unwrap(), &so).unwrap();
    for (x, y) in a.contrasts.iter().zip(&b.contrasts) {
        assert!((x.p_velocity_gt0 + y.p_velocity_gt0 - 1.0).abs() < 1e-12);
        if let (Some(p), Some(q)) = (x.p_gt0, y.p_lt0) {
            assert!((p - q).abs() < 1e-12);
        }
    }
}

#[test]
fn quick_contrast_coverage() {
    // Series from the model at the hyperparameters used: the 95 % intervals
    // must cover the true contrast f(t) - f(t0) about 95 % of the time.
    let n = 2000;
    let (ds, truth) = model_with_truth(n, hyper(), ValueType::Log2Intensity, 5);
    let res = smooth(&ds, &fixed(hyper())).unwrap();
    let st = compute(
        &ds,
        &res,
        &StatsOptions {
            n_sim: 9,
            ..Default::default()
        },
    )
    .unwrap();
    let (mut hit, mut tot) = (0usize, 0usize);
    for c in st.contrasts.iter().filter(|c| !c.is_ref) {
        let j = TIMES.iter().position(|&t| t == c.time).unwrap();
        let f = &truth[c.series];
        let target = f[j] - f[0];
        tot += 1;
        if c.lo95.unwrap() <= target && target <= c.hi95.unwrap() {
            hit += 1;
        }
    }
    let cov = hit as f64 / tot as f64;
    assert!((cov - 0.95).abs() < 0.015, "coverage {cov}");
}
