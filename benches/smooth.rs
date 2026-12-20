//! Speed of the core operations (criterion).
//!
//! `cargo bench --bench smooth`. Series have 3 time points (0, 15, 60 min)
//! with 3 replicates each, values N(20, 1): the sparse case the crate is for.
//! Wall time depends on the core count (rayon over series).

use criterion::{BenchmarkId, Criterion, criterion_group, criterion_main};
use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::gp::{
    GpPosterior, Hyper, MeanModel, ReplicateNoise, SeriesData, log_marginal_likelihood_rep,
};
use ptmcurve::smooth::{HyperMode, SmoothOptions, smooth};
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rand_distr::StandardNormal;
use std::hint::black_box;

const TIMES: [f64; 3] = [0.0, 15.0, 60.0];
const HYPER: Hyper = Hyper {
    length_scale: 20.0,
    signal_var: 1.0,
    noise_var: 0.1,
    kernel: ptmcurve::kernel::KernelKind::Matern52,
};

fn dataset(n_series: usize) -> Dataset {
    let mut rng = StdRng::seed_from_u64(1);
    let mut obs = Vec::with_capacity(n_series * 9);
    for s in 0..n_series {
        for &t in &TIMES {
            for r in 1..=3 {
                obs.push(Observation {
                    site_id: format!("s{s}"),
                    condition: "c".into(),
                    replicate: r.to_string(),
                    time: t,
                    value: 20.0 + rng.sample::<f64, _>(StandardNormal),
                    sigma: None,
                    tech_replicate: None,
                });
            }
        }
    }
    let meta = DatasetMeta {
        dataset_id: "bench".into(),
        time_unit: "min".into(),
        value_type: ValueType::Log2Intensity,
        warp: Warp::Identity,
    };
    Dataset::new(meta, obs).expect("valid dataset")
}

fn single_series(c: &mut Criterion) {
    let u: Vec<f64> = TIMES.iter().flat_map(|&t| [t; 3]).collect();
    let y: Vec<f64> = (0..9).map(|i| 20.0 + (i as f64).sin()).collect();
    let s = SeriesData {
        obs_var: vec![0.0; 9],
        bio: (0..9).map(|i| i as u32).collect(),
        u,
        y,
        tech: vec![],
    };
    let rep = ReplicateNoise::default();
    let grid: Vec<f64> = (0..=60).map(f64::from).collect();
    c.bench_function("posterior: fit + predict 61 grid points (9 obs)", |b| {
        b.iter(|| {
            let p = GpPosterior::fit_rep(black_box(&s), HYPER, rep, MeanModel::Constant).unwrap();
            black_box(p.predict(&grid))
        })
    });
    c.bench_function("log marginal likelihood + gradient (9 obs)", |b| {
        b.iter(|| {
            log_marginal_likelihood_rep(black_box(&s), HYPER, rep, MeanModel::Constant).unwrap()
        })
    });
}

fn smoothing(c: &mut Criterion) {
    let mut g = c.benchmark_group("smooth, fixed hyperparameters");
    g.sample_size(10);
    for n in [1_000, 10_000, 100_000] {
        let ds = dataset(n);
        let opts = SmoothOptions {
            hyper: HyperMode::Fixed(HYPER),
            ..Default::default()
        };
        g.bench_with_input(BenchmarkId::from_parameter(n), &ds, |b, ds| {
            b.iter(|| smooth(ds, &opts).unwrap())
        });
    }
    g.finish();
    let mut g = c.benchmark_group("smooth, pooled empirical Bayes");
    g.sample_size(10);
    for n in [1_000, 10_000] {
        let ds = dataset(n);
        g.bench_with_input(BenchmarkId::from_parameter(n), &ds, |b, ds| {
            b.iter(|| smooth(ds, &SmoothOptions::default()).unwrap())
        });
    }
    g.finish();
}

criterion_group!(benches, single_series, smoothing);
criterion_main!(benches);
