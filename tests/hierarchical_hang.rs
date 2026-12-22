//! `--hierarchical` used to hang for some seeds: a large leapfrog step put a
//! series' signal variance at +∞, and the jitter loop of the Cholesky factor
//! never ended on an infinite diagonal. These seeds did.

#![cfg(feature = "bayes")]

use std::sync::mpsc;
use std::time::Duration;

use ptmcurve::bayes::BayesOptions;
use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::smooth::{HyperMode, SmoothOptions, smooth};

/// Four invented series of four points.
fn dataset() -> Dataset {
    let values = [
        [20.0000, 20.4207, 20.4546, 20.0706],
        [20.4207, 20.4546, 20.0706, 19.6216],
        [20.4546, 20.0706, 19.6216, 19.5205],
        [20.0706, 19.6216, 19.5205, 19.8603],
    ];
    let observations = values
        .iter()
        .enumerate()
        .flat_map(|(s, v)| {
            [0.0, 5.0, 15.0, 60.0]
                .iter()
                .zip(v)
                .map(move |(&time, &value)| Observation {
                    site_id: format!("S{s}"),
                    condition: "c".into(),
                    replicate: "r1".into(),
                    time,
                    value,
                    sigma: None,
                    tech_replicate: None,
                })
        })
        .collect();
    Dataset::new(
        DatasetMeta {
            dataset_id: "d".into(),
            time_unit: "min".into(),
            value_type: ValueType::Log2Intensity,
            warp: Warp::Identity,
        },
        observations,
    )
    .unwrap()
}

#[test]
fn sampling_ends_for_the_seeds_that_hung() {
    for seed in [0, 2, 3] {
        let (tx, rx) = mpsc::channel();
        // not joined: on a hang the test fails and the process exit ends it
        std::thread::spawn(move || {
            let opts = SmoothOptions {
                hyper: HyperMode::Hierarchical(BayesOptions {
                    num_tune: 100,
                    num_draws: 100,
                    num_chains: 2,
                    seed,
                    ..Default::default()
                }),
                seed,
                ..Default::default()
            };
            let _ = tx.send(smooth(&dataset(), &opts));
        });
        let res = rx
            .recv_timeout(Duration::from_secs(60))
            .unwrap_or_else(|_| panic!("seed {seed}: sampling did not end within 60 s"))
            .unwrap_or_else(|e| panic!("seed {seed}: {e}"));
        let fit = res.bayes_fit.expect("hierarchical");
        assert!(fit.global_mean.iter().all(|x| x.is_finite()), "seed {seed}");
        assert!(
            res.series
                .iter()
                .all(|s| s.mean.iter().chain(&s.sd).all(|x| x.is_finite())),
            "seed {seed}: non-finite curve"
        );
    }
}
