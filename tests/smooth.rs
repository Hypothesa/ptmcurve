//! End-to-end tests of the smoothing driver on synthetic data.

use ptmcurve::data::*;
use ptmcurve::gp::{Hyper, MeanModel};
use ptmcurve::smooth::{HyperMode, SmoothOptions, smooth};
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rand_distr::StandardNormal;

fn meta(vt: ValueType, warp: Warp) -> DatasetMeta {
    DatasetMeta {
        dataset_id: "synthetic".into(),
        time_unit: "min".into(),
        value_type: vt,
        warp,
    }
}

/// Draw series from a known GP prior + noise, on a fixed design.
fn gp_dataset(n_series: usize, times: &[f64], truth: Hyper, baseline: f64, seed: u64) -> Dataset {
    let k = truth.kernel();
    let n = times.len();
    let kmat = faer::Mat::from_fn(n, n, |i, j| {
        k.k(times[i] - times[j]) + if i == j { 1e-10 } else { 0.0 }
    });
    let l = kmat.llt(faer::Side::Lower).unwrap();
    let l = l.L();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut obs = vec![];
    for s in 0..n_series {
        let z: Vec<f64> = (0..n).map(|_| rng.sample(StandardNormal)).collect();
        let b = baseline + 2.0 * rng.sample::<f64, _>(StandardNormal);
        for i in 0..n {
            let f: f64 = (0..=i).map(|j| l[(i, j)] * z[j]).sum();
            let e: f64 = rng.sample(StandardNormal);
            obs.push(Observation {
                site_id: format!("s{s}"),
                condition: "c".into(),
                replicate: "1".into(),
                time: times[i],
                value: b + f + truth.noise_var.sqrt() * e,
                sigma: None,
                tech_replicate: None,
            });
        }
    }
    Dataset::new(meta(ValueType::Log2Intensity, Warp::Identity), obs).unwrap()
}

#[test]
fn pooled_fit_recovers_hyperparameters_on_dense_design() {
    let truth = Hyper {
        length_scale: 20.0,
        signal_var: 1.5,
        noise_var: 0.05,
        kernel: Default::default(),
    };
    let times: Vec<f64> = (0..8).map(|i| i as f64 * 10.0).collect();
    let ds = gp_dataset(1500, &times, truth, 25.0, 1);
    let res = smooth(&ds, &SmoothOptions::default()).unwrap();
    let h = res.hyper;
    eprintln!("fit {h:?} {:?}", res.hyper_fit);
    assert!(
        (h.length_scale / truth.length_scale - 1.0).abs() < 0.15,
        "{h:?}"
    );
    assert!(
        (h.signal_var / truth.signal_var - 1.0).abs() < 0.15,
        "{h:?}"
    );
    assert!((h.noise_var / truth.noise_var - 1.0).abs() < 0.25, "{h:?}");
    assert_eq!(res.mean_model, MeanModel::Constant);
}

#[test]
fn missing_values_are_kept_and_counted_not_imputed() {
    let mut obs = vec![];
    for (t, v) in [(0.0, 1.0), (15.0, f64::NAN), (60.0, 0.5)] {
        obs.push(Observation {
            site_id: "a".into(),
            condition: "x".into(),
            replicate: "1".into(),
            time: t,
            value: v,
            sigma: None,
            tech_replicate: None,
        });
    }
    obs.push(Observation {
        site_id: "b".into(),
        condition: "x".into(),
        replicate: "1".into(),
        time: 0.0,
        value: 2.0,
        sigma: None,
        tech_replicate: None,
    });
    let ds = Dataset::new(meta(ValueType::Log2Fc, Warp::Identity), obs).unwrap();
    let opts = SmoothOptions {
        hyper: HyperMode::Fixed(Hyper {
            length_scale: 30.0,
            signal_var: 1.0,
            noise_var: 0.01,
            kernel: Default::default(),
        }),
        grid: Some(vec![0.0, 15.0, 30.0, 60.0, 90.0]),
        ..Default::default()
    };
    let res = smooth(&ds, &opts).unwrap();
    let a = &res.series[0];
    assert_eq!((a.n_rows, a.n_missing, a.n_distinct_times), (3, 1, 2));
    // 90 is past the last observation: not reported without extrapolate
    assert_eq!(a.time, vec![0.0, 15.0, 30.0, 60.0]);
    // 15 had only a missing value → interpolated
    assert_eq!(a.interpolated, vec![false, true, true, false]);
    let b = &res.series[1];
    assert!(b.not_smoothable && b.time.is_empty());
    assert_eq!(ds.observations.len(), 4);
}

#[test]
fn extrapolation_widens_bands_and_log_warp_scales_velocity() {
    let mut obs = vec![];
    for (t, v) in [(0.0, 0.0), (5.0, 1.0), (15.0, 1.2), (60.0, 0.4)] {
        obs.push(Observation {
            site_id: "a".into(),
            condition: "x".into(),
            replicate: "1".into(),
            time: t,
            value: v,
            sigma: Some(0.1),
            tech_replicate: None,
        });
    }
    let ds = Dataset::new(meta(ValueType::Log2Fc, Warp::Log { offset: 1.0 }), obs).unwrap();
    let h = Hyper {
        length_scale: 1.5,
        signal_var: 1.0,
        noise_var: 1e-4,
        kernel: Default::default(),
    };
    let opts = SmoothOptions {
        hyper: HyperMode::Fixed(h),
        grid: Some(vec![30.0, 60.0, 240.0]),
        extrapolate: true,
        n_samples: 4000,
        seed: 7,
        ..Default::default()
    };
    let res = smooth(&ds, &opts).unwrap();
    let a = &res.series[0];
    assert!(a.sd[2] > 3.0 * a.sd[1], "sd {:?}", a.sd);
    // velocity in original units: finite difference of the mean in t
    let e = 1e-4;
    let o2 = SmoothOptions {
        grid: Some(vec![30.0 - e, 30.0 + e]),
        n_samples: 0,
        ..opts.clone()
    };
    let r2 = smooth(&ds, &o2).unwrap();
    let fd = (r2.series[0].mean[1] - r2.series[0].mean[0]) / (2.0 * e);
    assert!(
        (a.velocity_mean[0] - fd).abs() < 1e-6,
        "{} vs {fd}",
        a.velocity_mean[0]
    );
    // samples reproduce the posterior mean and sd
    let s = a.samples.as_ref().unwrap();
    for j in 0..3 {
        let m = s.iter().map(|r| r[j]).sum::<f64>() / s.len() as f64;
        let v = s.iter().map(|r| (r[j] - m).powi(2)).sum::<f64>() / s.len() as f64;
        assert!((m - a.mean[j]).abs() < 4.0 * a.sd[j] / (s.len() as f64).sqrt() + 1e-9);
        assert!((v.sqrt() / a.sd[j] - 1.0).abs() < 0.08);
    }
}

#[test]
fn reads_long_table_and_rejects_bad_rows() {
    let csv = "site_id,condition,replicate,time,value,sigma\nA,x,1,0,1.5,0.2\nA,x,1,15,NA,\nA,x,2,60,2.0,\n";
    let mut r = csv::Reader::from_reader(csv.as_bytes());
    let ds = Dataset::from_reader(&mut r, meta(ValueType::Log2Ratio, Warp::Identity)).unwrap();
    assert_eq!(ds.observations.len(), 3);
    assert!(ds.observations[1].value.is_nan());
    assert_eq!(ds.observations[0].sigma, Some(0.2));
    assert_eq!(ds.observations[2].sigma, None);
    for bad in [
        "site_id,condition,replicate,time,value\nA,x,1,,1.0\n",
        "site_id,condition,replicate,time,value\nA,x,1,0,abc\n",
        "site_id,condition,time,value\nA,x,0,1.0\n",
    ] {
        let mut r = csv::Reader::from_reader(bad.as_bytes());
        assert!(
            Dataset::from_reader(&mut r, meta(ValueType::Log2Ratio, Warp::Identity)).is_err(),
            "{bad}"
        );
    }
}

#[test]
fn bundle_round_trip() {
    let truth = Hyper {
        length_scale: 20.0,
        signal_var: 1.0,
        noise_var: 0.05,
        kernel: Default::default(),
    };
    let ds = gp_dataset(10, &[0.0, 15.0, 60.0], truth, 25.0, 3);
    let opts = SmoothOptions {
        n_samples: 3,
        keep_covariance: true,
        ..Default::default()
    };
    let res = smooth(&ds, &opts).unwrap();
    let dir = std::env::temp_dir().join(format!("pv-bundle-{}", std::process::id()));
    let input = serde_json::json!({"source": {"tool": "test", "sha256": "abc"}});
    ptmcurve::bundle::write_bundle_with_input(&dir, &ds, &res, Some(&input)).unwrap();
    for f in [
        "curves.csv",
        "series.csv",
        "observations.csv",
        "covariance.csv",
        "samples.csv",
        "metadata.json",
    ] {
        assert!(dir.join(f).exists(), "{f}");
    }
    let meta: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("metadata.json")).unwrap()).unwrap();
    assert_eq!(meta["dataset"]["value_type"], "log2_intensity");
    assert_eq!(meta["version"], env!("CARGO_PKG_VERSION"));
    assert_eq!(meta["input"]["source"]["sha256"], "abc");
    let n_curve_rows = csv::Reader::from_path(dir.join("curves.csv"))
        .unwrap()
        .records()
        .count();
    assert_eq!(
        n_curve_rows,
        res.series.iter().map(|s| s.time.len()).sum::<usize>()
    );
    std::fs::remove_dir_all(&dir).ok();
}

#[cfg(feature = "bayes")]
#[test]
fn hierarchical_mode_runs_converges_and_widens_bands() {
    use ptmcurve::bayes::BayesOptions;
    let truth = Hyper {
        length_scale: 20.0,
        signal_var: 1.0,
        noise_var: 0.05,
        kernel: Default::default(),
    };
    let ds = gp_dataset(40, &[0.0, 10.0, 30.0, 60.0], truth, 25.0, 11);
    let eb = smooth(&ds, &SmoothOptions::default()).unwrap();
    let opts = SmoothOptions {
        hyper: HyperMode::Hierarchical(BayesOptions {
            num_tune: 600,
            num_draws: 600,
            num_chains: 2,
            keep_draws: 40,
            ..Default::default()
        }),
        n_samples: 10,
        ..Default::default()
    };
    let res = smooth(&ds, &opts).unwrap();
    let f = res.bayes_fit.as_ref().unwrap();
    eprintln!(
        "rhat {:?} div {} mean {:?}",
        f.rhat, f.divergences, f.global_mean
    );
    assert_eq!(f.draws.len(), 40);
    // location parameters should mix well on this easy problem
    for j in [0, 2, 4] {
        assert!(f.rhat[j] < 1.1, "rhat {:?}", f.rhat);
    }
    // averaging over hyperparameter uncertainty should not shrink bands
    let sd_eb: f64 = eb.series.iter().flat_map(|s| s.sd.iter()).sum();
    let sd_hb: f64 = res.series.iter().flat_map(|s| s.sd.iter()).sum();
    assert!(sd_hb > 0.9 * sd_eb, "{sd_hb} vs {sd_eb}");
    assert_eq!(res.series[0].samples.as_ref().unwrap().len(), 10);
}

#[test]
fn progress_reports_every_stage_and_every_series() {
    use ptmcurve::progress::{ProgressUpdate, Stage};
    use std::sync::Mutex;
    let truth = Hyper {
        length_scale: 20.0,
        signal_var: 1.0,
        noise_var: 0.05,
        kernel: Default::default(),
    };
    let ds = gp_dataset(40, &[0.0, 10.0, 30.0, 60.0], truth, 20.0, 7);
    let seen: Mutex<Vec<ProgressUpdate>> = Mutex::new(Vec::new());
    let record = |u: &ProgressUpdate| seen.lock().unwrap().push(*u);
    let res =
        ptmcurve::smooth::smooth_with_progress(&ds, &SmoothOptions::default(), &record).unwrap();
    let seen = seen.into_inner().unwrap();
    let stages: Vec<Stage> = seen.iter().map(|u| u.stage).collect();
    assert_eq!(stages.first(), Some(&Stage::Setup));
    let fit: Vec<_> = seen.iter().filter(|u| u.stage == Stage::HyperFit).collect();
    let starts = res.hyper_fit.as_ref().unwrap().starts.len() as u64;
    assert_eq!(fit.last().unwrap().done, starts);
    assert!(fit.iter().all(|u| u.total == Some(3)));
    let sm: Vec<_> = seen.iter().filter(|u| u.stage == Stage::Smooth).collect();
    // one report at the start of the stage, then one per series
    assert_eq!(sm.len(), res.series.len() + 1);
    assert_eq!(
        sm.iter().map(|u| u.done).max(),
        Some(res.series.len() as u64)
    );
    assert!(sm.iter().all(|u| u.total == Some(res.series.len() as u64)));
    // stages arrive in order
    let first = |s| stages.iter().position(|&x| x == s).unwrap();
    assert!(
        first(Stage::Setup) < first(Stage::HyperFit)
            && first(Stage::HyperFit) < first(Stage::Smooth)
    );
}
