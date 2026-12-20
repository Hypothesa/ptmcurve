//! Regression tests for the pooled hyperparameter fit (2026-12-20): on the
//! Turewicz et al. 2025 insulin fold changes (Source Data sheet
//! `Figure 1e-g`, t = 0, 2.5, 15, 60 min) the first L-BFGS step left the
//! region where the objective is finite, Moré–Thuente aborted, and the
//! starting values were returned as if fitted. A single start also reached
//! different optima depending on its path; the fit now uses several starts
//! ([`START_FACTORS`]) and keeps the best converged one.

use ptmcurve::gp::{MeanModel, SeriesData};
use ptmcurve::hyper::{GRAD_TOL, START_FACTORS, fit_pooled, initial_guess};
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rand_distr::StandardNormal;

/// Fold-change series like the insulin sheet: t0 fixed at 0, three later
/// points, one pooled value each; a share `cap` of the later values sits at
/// the ±log2(100) ratio limit.
fn fc_series(n: usize, sd: f64, cap: f64, seed: u64) -> Vec<SeriesData> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..n)
        .map(|_| {
            let mut y = vec![0.0];
            for _ in 0..3 {
                let v: f64 = if rng.random::<f64>() < cap {
                    if rng.random::<bool>() {
                        100f64.log2()
                    } else {
                        -100f64.log2()
                    }
                } else {
                    sd * rng.sample::<f64, _>(StandardNormal)
                };
                y.push(v);
            }
            SeriesData {
                u: vec![0.0, 2.5, 15.0, 60.0],
                y,
                obs_var: vec![0.0; 4],
                ..Default::default()
            }
        })
        .collect()
}

#[test]
fn flat_fold_changes_are_fitted_after_the_line_search_fails() {
    // Pure noise, sd 0.1: Moré–Thuente fails on the first step here, and the
    // backtracking restart must find no signal and the noise level.
    let s = fc_series(3000, 0.1, 0.0, 3);
    let r: Vec<&SeriesData> = s.iter().collect();
    let (init, prior) = initial_guess(&r, MeanModel::Zero, Default::default());
    let f = fit_pooled(&r, MeanModel::Zero, init, prior, 200).unwrap();
    assert_eq!(f.starts.len(), START_FACTORS.len());
    assert!(f.converged && f.grad_norm <= GRAD_TOL);
    assert_ne!(f.hyper, init);
    assert!(f.hyper.signal_var < 1e-3, "{:?}", f.hyper);
    // 3 of 4 values have variance 0.01; t0 is exactly 0.
    let want = 0.75 * 0.01;
    assert!(
        (f.hyper.noise_var - want).abs() < 0.1 * want,
        "{:?}",
        f.hyper
    );
}

#[test]
fn capped_fold_changes_never_return_the_starting_values() {
    let s = fc_series(3000, 0.1, 0.05, 3);
    let r: Vec<&SeriesData> = s.iter().collect();
    let (init, prior) = initial_guess(&r, MeanModel::Zero, Default::default());
    match fit_pooled(&r, MeanModel::Zero, init, prior, 200) {
        Ok(f) => {
            assert!(f.converged && f.grad_norm <= GRAD_TOL);
            assert_ne!(f.hyper, init);
        }
        Err(e) => assert!(e.to_string().contains("did not converge"), "{e}"),
    }
}

/// Real data: set `PV_PXD043599_LONG` to the long table written by
/// `benchmarks/harness` (`convert turewicz … "Figure 1e-g" insulin`) and run
/// with `--ignored`. With the capped values (fold change 100 / 0.01) missing,
/// the fit must converge, and at least two starts must agree on the optimum
/// (measured 2026-12-20: ℓ = 503.7 min from starts 3 and 300 min; the 30 min
/// start stalls at a worse point and is rejected).
#[test]
#[ignore = "needs the Turewicz et al. 2025 Source Data (CC BY-NC-ND, not vendored)"]
fn insulin_series_that_triggered_the_bug() {
    use ptmcurve::data::{Dataset, DatasetMeta, ValueType, Warp};
    let path = std::env::var("PV_PXD043599_LONG").expect("set PV_PXD043599_LONG");
    let mut ds = Dataset::read_table(
        path,
        DatasetMeta {
            dataset_id: "PXD043599".into(),
            time_unit: "min".into(),
            value_type: ValueType::Log2Fc,
            warp: Warp::Identity,
        },
    )
    .unwrap();
    ds.observations
        .retain(|o| [0.0, 2.5, 15.0, 60.0].contains(&o.time));
    let fit = |ds: &Dataset| {
        let series = ds.series();
        let r: Vec<&SeriesData> = series
            .iter()
            .filter(|s| s.n_distinct_times >= 2)
            .map(|s| &s.data)
            .collect();
        let (init, prior) = initial_guess(&r, MeanModel::Zero, Default::default());
        fit_pooled(&r, MeanModel::Zero, init, prior, 200)
    };
    let cap = 100f64.log2();
    for o in &mut ds.observations {
        if (o.value.abs() - cap).abs() < 1e-9 {
            o.value = f64::NAN;
        }
    }
    let f = fit(&ds).unwrap();
    assert!(f.converged && f.grad_norm <= GRAD_TOL);
    let agree = f
        .starts
        .iter()
        .filter(|s| s.converged && (s.length_scale / f.hyper.length_scale - 1.0).abs() < 1e-3)
        .count();
    assert!(agree >= 2, "{:?}", f.starts);
}
