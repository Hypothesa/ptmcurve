//! Matérn 5/2 regression baseline.
//!
//! `tests/fixtures/matern52_baseline.json` was written by this test (with
//! `PTMCURVE_WRITE_BASELINE=1`) at commit d000f73, before the kernel
//! abstraction. Every later commit must reproduce it to 1e-12 on Linux x86-64
//! (1e-6 relative elsewhere, see `TOL`): the kernel and
//! its derivatives, the log marginal likelihood and its gradient (both mean
//! models, with and without replicate noise), posterior predictions (curve
//! mean, covariance, velocity), and a full pooled `smooth` run.

use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::gp::{
    GpPosterior, Hyper, MeanModel, ReplicateNoise, SeriesData, log_marginal_likelihood_rep,
};
use ptmcurve::smooth::{SmoothOptions, smooth};
use serde_json::{Value, json};

const PATH: &str = "tests/fixtures/matern52_baseline.json";
mod common;

/// 1e-12 on the platform the baseline was written on (Linux x86-64);
/// `common::CROSS_TOL` elsewhere (see `tests/common/mod.rs`).
const TOL: f64 = if cfg!(all(target_os = "linux", target_arch = "x86_64")) {
    1e-12
} else {
    common::CROSS_TOL
};

/// Deterministic pseudo-noise in [-0.5, 0.5) (no RNG crate involved).
fn noise(i: u64) -> f64 {
    let x = i
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (x >> 11) as f64 / (1u64 << 53) as f64 - 0.5
}

fn hyper(l: f64, sf2: f64, sn2: f64) -> Hyper {
    Hyper {
        length_scale: l,
        signal_var: sf2,
        noise_var: sn2,
        kernel: Default::default(),
    }
}

fn series(bio: bool) -> SeriesData {
    let times = [0.0, 0.0, 5.0, 5.0, 15.0, 15.0, 60.0, 60.0];
    let y: Vec<f64> = times
        .iter()
        .enumerate()
        .map(|(i, &t)| (t / 20.0f64).sin() + 0.3 * noise(i as u64))
        .collect();
    SeriesData {
        u: times.to_vec(),
        y,
        obs_var: vec![0.0, 0.0, 0.02, 0.0, 0.0, 0.0, 0.0, 0.05],
        bio: if bio {
            [0, 1, 2, 3, 4, 5, 6, 7]
                .iter()
                .map(|&i: &u32| i % 2 + 2 * (i / 2))
                .collect()
        } else {
            Vec::new()
        },
        tech: Vec::new(),
    }
}

fn dataset(warp: Warp) -> Dataset {
    let times = [0.0, 5.0, 15.0, 60.0];
    let mut obs = Vec::new();
    let mut c = 0u64;
    for site in 0..40 {
        for cond in ["a", "b"] {
            for rep in ["r1", "r2"] {
                for &t in &times {
                    c += 1;
                    // Drop a few values so series have 2, 3 or 4 distinct times.
                    let missing = (site + c as usize).is_multiple_of(11);
                    let amp = 0.5 + (site % 5) as f64 * 0.3;
                    let v = 20.0 + amp * (t / (10.0 + site as f64)).sin() + 0.2 * noise(c);
                    obs.push(Observation {
                        site_id: format!("S{site:02}"),
                        condition: cond.into(),
                        replicate: rep.into(),
                        time: t,
                        value: if missing { f64::NAN } else { v },
                        sigma: None,
                        tech_replicate: None,
                    });
                }
            }
        }
    }
    let meta = DatasetMeta {
        dataset_id: "regression".into(),
        time_unit: "min".into(),
        value_type: ValueType::Log2Intensity,
        warp,
    };
    Dataset::new(meta, obs).expect("dataset")
}

fn compute() -> Value {
    let mut out = serde_json::Map::new();

    // Kernel and derivatives on a lag grid.
    let lags: Vec<f64> = (-40..=40).map(|i| i as f64 * 0.75).collect();
    let mut kern = Vec::new();
    for (l, s) in [(0.3, 1.0), (2.0, 0.7), (25.0, 3.0)] {
        let k = hyper(l, s, 0.1).kernel();
        kern.push(json!({
            "l": l, "s": s,
            "k": lags.iter().map(|&d| k.k(d)).collect::<Vec<_>>(),
            "dk_dt": lags.iter().map(|&d| k.dk_dt(d)).collect::<Vec<_>>(),
            "dk_dtp": lags.iter().map(|&d| k.dk_dtp(d)).collect::<Vec<_>>(),
            "d2k_dtdtp": lags.iter().map(|&d| k.d2k_dtdtp(d)).collect::<Vec<_>>(),
            "dk_dlog_l": lags.iter().map(|&d| k.dk_dlog_length_scale(d)).collect::<Vec<_>>(),
            "derivative_var": k.derivative_var(),
        }));
    }
    out.insert("kernel".into(), Value::Array(kern));

    // Likelihood, gradient and posterior.
    let grid: Vec<f64> = (0..=30).map(|i| 2.0 * i as f64).collect();
    let mut gp = Vec::new();
    for bio in [false, true] {
        for mean in [MeanModel::Zero, MeanModel::Constant] {
            for l in [0.5, 4.0, 30.0] {
                let s = series(bio);
                let h = hyper(l, 0.8, 0.05);
                let rep = if bio {
                    ReplicateNoise {
                        bio_var: 0.03,
                        tech_var: 0.0,
                    }
                } else {
                    ReplicateNoise::default()
                };
                let (v, g) = log_marginal_likelihood_rep(&s, h, rep, mean).expect("lml");
                let post = GpPosterior::fit_rep(&s, h, rep, mean).expect("fit");
                let p = post.predict(&grid);
                gp.push(json!({
                    "bio": bio, "mean": format!("{mean:?}"), "l": l,
                    "lml": v, "grad": g.to_vec(),
                    "f_mean": p.f_mean,
                    "f_cov": (0..grid.len()).flat_map(|i| (0..grid.len()).map(move |j| (i, j)))
                        .map(|(i, j)| p.f_cov[(i, j)]).collect::<Vec<_>>(),
                    "v_mean": p.v_mean, "v_var": p.v_var,
                }));
            }
        }
    }
    out.insert("gp".into(), Value::Array(gp));

    // Full pooled smoothing.
    let mut runs = Vec::new();
    for warp in [Warp::Identity, Warp::Log { offset: 1.0 }] {
        let ds = dataset(warp);
        let res = smooth(&ds, &SmoothOptions::default()).expect("smooth");
        let curves: Vec<Value> = res
            .series
            .iter()
            .map(|s| {
                json!({
                    "site": s.key.site_id, "cond": s.key.condition,
                    "mean": s.mean, "sd": s.sd,
                    "velocity_mean": s.velocity_mean, "velocity_sd": s.velocity_sd,
                })
            })
            .collect();
        runs.push(json!({
            "warp": format!("{warp:?}"),
            "hyper": [res.hyper.length_scale, res.hyper.signal_var, res.hyper.noise_var],
            "replicate_noise": [res.replicate_noise.bio_var, res.replicate_noise.tech_var],
            "curves": curves,
        }));
    }
    out.insert("smooth".into(), Value::Array(runs));
    Value::Object(out)
}

/// Walks two JSON trees; numbers must agree to `TOL` (relative above 1).
fn compare(path: &str, a: &Value, b: &Value, worst: &mut f64, n: &mut usize) {
    match (a, b) {
        (Value::Number(x), Value::Number(y)) => {
            let (x, y) = (x.as_f64().unwrap(), y.as_f64().unwrap());
            let d = (x - y).abs() / y.abs().max(1.0);
            *n += 1;
            if d > *worst {
                *worst = d;
            }
            assert!(d <= TOL, "{path}: {x:e} vs baseline {y:e} (diff {d:e})");
        }
        (Value::Array(x), Value::Array(y)) => {
            assert_eq!(x.len(), y.len(), "{path}: length");
            for (i, (p, q)) in x.iter().zip(y).enumerate() {
                compare(&format!("{path}[{i}]"), p, q, worst, n);
            }
        }
        (Value::Object(x), Value::Object(y)) => {
            assert_eq!(
                x.keys().collect::<Vec<_>>(),
                y.keys().collect::<Vec<_>>(),
                "{path}: keys"
            );
            for (k, p) in x {
                compare(&format!("{path}.{k}"), p, &y[k], worst, n);
            }
        }
        _ => assert_eq!(a, b, "{path}"),
    }
}

#[test]
fn matern52_matches_baseline() {
    let now = compute();
    if std::env::var_os("PTMCURVE_WRITE_BASELINE").is_some() {
        std::fs::write(PATH, serde_json::to_string(&now).unwrap() + "\n").unwrap();
        return;
    }
    let base: Value = serde_json::from_str(&std::fs::read_to_string(PATH).unwrap()).unwrap();
    let (mut worst, mut n) = (0.0, 0);
    compare("$", &now, &base, &mut worst, &mut n);
    eprintln!("Matérn 5/2 regression: {n} numbers, max relative difference {worst:e}");
}
