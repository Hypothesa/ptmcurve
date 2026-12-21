//! The statistics gate: `cargo test --release --test stats_gate`
//! (`-- --nocapture` prints the tables). Every new kernel, every change to
//! the likelihood, noise model, hyperparameter fit or data handling, every
//! new dataset adapter and every release must pass it (RELEASING.md).
//!
//! It iterates over **every** `KernelKind` variant. [`gate_name`] is an
//! exhaustive `match`: a new variant does not compile until it is added
//! here, and the calibration test then fails until the real-data fixture
//! (`benchmarks/run_stats.sh`) has a pooled fit for it.
//!
//! Fixtures `tests/fixtures/stats_gate/*.json`: per benchmark dataset, the
//! design patterns (warped times, replicate labels; no values) of up to 400
//! randomly drawn series with their counts, and the pooled fit of every
//! kernel on the full dataset. Written by `benchmarks/run_stats.sh`.

mod common;

use std::path::Path;

use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::gp::{Hyper, MeanModel, ReplicateNoise, SeriesData};
use ptmcurve::kernel::KernelKind;
use ptmcurve::smooth::{HyperMode, SmoothOptions, smooth};
use ptmcurve::stats::multiple::bh;
use ptmcurve::stats::special::{f_cdf, t_cdf};
use ptmcurve::stats::{LlrNull, StatsOptions, compute, fit_prior, llr_test};
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rand_distr::{ChiSquared, StandardNormal};
use rayon::prelude::*;

const FIXTURES: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures");
const B: usize = ptmcurve::stats::DEFAULT_N_SIM;

/// Exhaustive on purpose (no wildcard): adding a kernel fails to compile
/// here until the gate covers it.
fn gate_name(k: KernelKind) -> &'static str {
    match k {
        KernelKind::Matern52 => "matern52",
        KernelKind::Matern32 => "matern32",
        KernelKind::Matern72 => "matern72",
        KernelKind::SquaredExponential => "se",
    }
}

#[test]
fn gate_covers_every_kernel() {
    for &k in KernelKind::ALL {
        assert_eq!(gate_name(k), k.name());
    }
    for fx in fixtures() {
        for &k in KernelKind::ALL {
            assert!(
                fx.fits.iter().any(|(n, _, _)| n == k.name()),
                "{}: no pooled fit for kernel {k}; run benchmarks/run_stats.sh",
                fx.dataset
            );
        }
    }
}

// ---------------------------------------------------------------- fixtures

struct Fixture {
    dataset: String,
    mean: MeanModel,
    /// (pattern, count)
    patterns: Vec<(SeriesData, usize)>,
    /// (kernel name, hyper, replicate noise)
    fits: Vec<(String, Hyper, ReplicateNoise)>,
}

fn fixtures() -> Vec<Fixture> {
    let dir = Path::new(FIXTURES).join("stats_gate");
    let mut names: Vec<_> = std::fs::read_dir(&dir)
        .unwrap_or_else(|e| panic!("{}: {e}", dir.display()))
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "json"))
        .collect();
    names.sort();
    assert_eq!(names.len(), 5, "expected the five benchmark datasets");
    names
        .iter()
        .map(|p| {
            let v: serde_json::Value =
                serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap();
            let mean: MeanModel = serde_json::from_value(v["mean_model"].clone()).unwrap();
            let patterns = v["patterns"]
                .as_array()
                .unwrap()
                .iter()
                .map(|q| {
                    let u: Vec<f64> = serde_json::from_value(q["u"].clone()).unwrap();
                    let n = u.len();
                    (
                        SeriesData {
                            u,
                            y: vec![0.0; n],
                            obs_var: vec![0.0; n],
                            bio: serde_json::from_value(q["bio"].clone()).unwrap(),
                            tech: serde_json::from_value(q["tech"].clone()).unwrap(),
                        },
                        q["count"].as_u64().unwrap() as usize,
                    )
                })
                .collect();
            let fits = v["fits"]
                .as_object()
                .unwrap()
                .iter()
                .map(|(k, f)| {
                    (
                        k.clone(),
                        serde_json::from_value(f["hyper"].clone()).unwrap(),
                        serde_json::from_value(f["replicate_noise"].clone()).unwrap(),
                    )
                })
                .collect();
            Fixture {
                dataset: v["dataset"].as_str().unwrap().into(),
                mean,
                patterns,
                fits,
            }
        })
        .collect()
}

/// Lower Cholesky factor of the noise-only covariance of a pattern.
fn null_chol(s: &SeriesData, h: &Hyper, r: &ReplicateNoise) -> Vec<Vec<f64>> {
    let n = s.len();
    let k = |i: usize, j: usize| {
        let mut v = 0.0;
        if !s.bio.is_empty() && s.bio[i] == s.bio[j] {
            v += r.bio_var;
        }
        if !s.tech.is_empty() && s.tech[i] == s.tech[j] {
            v += r.tech_var;
        }
        if i == j {
            v += h.noise_var + s.obs_var[i];
        }
        v
    };
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let x = k(i, j) - (0..j).map(|q| l[i][q] * l[j][q]).sum::<f64>();
            l[i][j] = if i == j { x.sqrt() } else { x / l[j][j] };
        }
    }
    l
}

/// Kolmogorov–Smirnov test of `p` against U(0, 1): (D, asymptotic p-value
/// with Stephens' small-sample correction).
fn ks_uniform(p: &mut [f64]) -> (f64, f64) {
    p.sort_by(f64::total_cmp);
    let n = p.len() as f64;
    let mut d: f64 = 0.0;
    for (i, &x) in p.iter().enumerate() {
        d = d.max((i as f64 + 1.0) / n - x).max(x - i as f64 / n);
    }
    let sn = n.sqrt();
    let lam = (sn + 0.12 + 0.11 / sn) * d;
    let mut q = 0.0;
    for j in 1..=100 {
        let j = j as f64;
        let term = 2.0 * (-2.0 * j * j * lam * lam).exp();
        q += if j as u64 % 2 == 1 { term } else { -term };
    }
    (d, q.clamp(0.0, 1.0))
}

// ------------------------------------------------- distribution functions

#[test]
fn distribution_functions() {
    let t = t_cdf(2.2281389, 10.0);
    let f = f_cdf(4.102821, 2.0, 10.0);
    println!("t CDF(2.2281389; 10) = {t:.9}; F CDF(4.102821; 2, 10) = {f:.9}");
    assert!((t - 0.975).abs() < 1e-6);
    assert!((f - 0.95).abs() < 1e-6);
}

// --------------------------------------------------------- Smyth targets

fn smyth_sim(g: usize, dg: f64, d0: Option<f64>, s0: f64, seed: u64) -> Vec<f64> {
    let mut rng = StdRng::seed_from_u64(seed);
    let cg = ChiSquared::new(dg).unwrap();
    (0..g)
        .map(|_| {
            let sig = match d0 {
                Some(d0) => s0 * d0 / rng.sample(ChiSquared::new(d0).unwrap()),
                None => s0,
            };
            sig * rng.sample(cg) / dg
        })
        .collect()
}

#[test]
fn smyth_moment_estimators() {
    let s2 = smyth_sim(15_000, 4.0, Some(4.0), 4.0, 2004);
    let p = fit_prior(&s2, &vec![4.0; s2.len()]).unwrap();
    let r = p.d0 / (p.d0 + 4.0);
    println!(
        "d_g = 4, d0 = 4, s0^2 = 4: d0/(d0+d_g) = {r:.4}, s0^2 = {:.4}",
        p.s0_sq
    );
    assert!((r - 0.5).abs() < 0.02 && (p.s0_sq - 4.0).abs() < 0.1);
    let s2 = smyth_sim(15_000, 1000.0, Some(4.0), 4.0, 2005);
    let p = fit_prior(&s2, &vec![1000.0; s2.len()]).unwrap();
    let r = p.d0 / (p.d0 + 1000.0);
    println!("d_g = 1000, d0 = 4: d0/(d0+d_g) = {r:.5}");
    assert!((r - 0.004).abs() < 0.002);
    // Constant variances: d0 = inf when the estimated excess spread is <= 0
    // (about half the time), else large; see docs/statistics.md.
    let mut inf = 0;
    for seed in 0..40 {
        let s2 = smyth_sim(15_000, 4.0, None, 4.0, 3000 + seed);
        let p = fit_prior(&s2, &vec![4.0; s2.len()]).unwrap();
        if p.d0.is_infinite() {
            inf += 1;
        } else {
            assert!(p.d0 / (p.d0 + 4.0) >= 0.9, "d0 = {}", p.d0);
        }
    }
    println!("constant variances: d0 = inf in {inf}/40 simulations, else d0/(d0+d_g) >= 0.9");
    assert!((10..=30).contains(&inf));
}

// ------------------------------------------------------ null calibration
//
// Why the gate gives every series its own reference sample: in production
// (`stats::compute`) the series of one design pattern share one simulated
// null of B draws. Each of their p-values is valid, but they are not
// independent (they share that sample's Monte Carlo error), so a
// one-sample KS test of their uniformity does not apply; on a dataset
// dominated by one pattern (PXD043599: about 94 % of series) it fails by
// chance for some null seeds. The gate therefore tests the method with an
// independent reference per series (same B, recorded seeds); the shared path
// is reported for information by `llr_null_shared_reference_information`,
// and `cached_null_equals_uncached_every_kernel` shows that sharing does not
// change any p-value.

/// Series per calibration run.
const N_CAL: usize = 20_000;
/// Seed of series `i`'s own reference sample: `NULL_SEED_BASE + i`.
const NULL_SEED_BASE: u64 = 20_261_221;

enum Reference {
    /// One reference sample per series (the gate).
    PerSeries,
    /// One reference sample per pattern, with this seed (production path).
    Shared(u64),
}

/// Rejection rate at 0.05, KS D and KS p of `N_CAL` flat series drawn from
/// the fixture's patterns (weighted by count) under the pooled fit of `k`.
fn calibrate(fx: &Fixture, k: KernelKind, reference: &Reference) -> (f64, f64, f64) {
    let (_, h, r) = fx
        .fits
        .iter()
        .find(|f| f.0 == gate_name(k))
        .unwrap_or_else(|| panic!("{}: no fit for {k}", fx.dataset));
    let (h, r) = (*h, *r);
    let total: usize = fx.patterns.iter().map(|p| p.1).sum();
    // Pattern of each series: drawn with probability proportional to the
    // pattern counts (seeded).
    let mut rng = StdRng::seed_from_u64(0x6a7e ^ k as u64);
    let of: Vec<usize> = (0..N_CAL)
        .map(|_| {
            let mut x = rng.random_range(0..total);
            let mut i = 0;
            while x >= fx.patterns[i].1 {
                x -= fx.patterns[i].1;
                i += 1;
            }
            i
        })
        .collect();
    let chol: Vec<_> = fx
        .patterns
        .iter()
        .map(|(p, _)| null_chol(p, &h, &r))
        .collect();
    let shared: Vec<Option<LlrNull>> = match reference {
        Reference::PerSeries => fx.patterns.iter().map(|_| None).collect(),
        Reference::Shared(seed) => fx
            .patterns
            .par_iter()
            .enumerate()
            .map(|(pi, (pat, _))| {
                of.contains(&pi)
                    .then(|| LlrNull::new(pat, h, r, fx.mean, B, *seed).unwrap())
            })
            .collect(),
    };
    let mut p: Vec<f64> = (0..N_CAL)
        .into_par_iter()
        .map(|i| {
            let pi = of[i];
            let pat = &fx.patterns[pi].0;
            let l = &chol[pi];
            let n = pat.len();
            let mut rng = StdRng::seed_from_u64(1_000_003 * i as u64 + k as u64);
            let z: Vec<f64> = (0..n).map(|_| rng.sample(StandardNormal)).collect();
            let level = if fx.mean == MeanModel::Zero { 0.0 } else { 7.0 };
            let y: Vec<f64> = (0..n)
                .map(|a| level + (0..=a).map(|q| l[a][q] * z[q]).sum::<f64>())
                .collect();
            match &shared[pi] {
                Some(null) => null.p_value(null.llr(&y)),
                None => {
                    let own =
                        LlrNull::new(pat, h, r, fx.mean, B, NULL_SEED_BASE + i as u64).unwrap();
                    own.p_value(own.llr(&y))
                }
            }
        })
        .collect();
    let rej = p.iter().filter(|&&x| x <= 0.05).count() as f64 / N_CAL as f64;
    let (d, ks) = ks_uniform(&mut p);
    (rej, d, ks)
}

#[test]
fn llr_null_calibration_every_kernel_every_dataset() {
    println!(
        "\nNull calibration: {N_CAL} flat series per row, each with its own reference \
         sample of B = {B} (seed {NULL_SEED_BASE} + series index)"
    );
    println!("\n| dataset | kernel | patterns | series | rejection at 0.05 | KS D | KS p |");
    println!("|---|---|---|---|---|---|---|");
    let mut failures = Vec::new();
    for fx in fixtures() {
        for &k in KernelKind::ALL {
            let (rej, d, ks) = calibrate(&fx, k, &Reference::PerSeries);
            println!(
                "| {} | {} | {} | {N_CAL} | {rej:.4} | {d:.4} | {ks:.3} |",
                fx.dataset,
                k.label(),
                fx.patterns.len()
            );
            if !(0.04..=0.06).contains(&rej) || ks <= 0.01 {
                failures.push(format!(
                    "{} {k}: rejection {rej:.4}, KS p {ks:.4}",
                    fx.dataset
                ));
            }
        }
    }
    assert!(failures.is_empty(), "null calibration failed: {failures:?}");
}

/// Information only (no pass/fail): the production path, one reference
/// sample per design pattern, over 20 null seeds. The KS p-values are not
/// a valid uniformity test here (see above); they document the size of the
/// shared-reference effect.
#[test]
fn llr_null_shared_reference_information() {
    const SEEDS: u64 = 20;
    println!(
        "\nShared reference (production path), {N_CAL} flat series, null seeds 1..={SEEDS}: \
         information only"
    );
    println!(
        "\n| dataset | kernel | rejection at 0.05: min / mean / max | KS p: min / median | seeds with KS p <= 0.01 |"
    );
    println!("|---|---|---|---|---|");
    for fx in fixtures() {
        for &k in KernelKind::ALL {
            let runs: Vec<(f64, f64, f64)> = (1..=SEEDS)
                .map(|s| calibrate(&fx, k, &Reference::Shared(s)))
                .collect();
            let rej: Vec<f64> = runs.iter().map(|x| x.0).collect();
            let mut ks: Vec<f64> = runs.iter().map(|x| x.2).collect();
            ks.sort_by(f64::total_cmp);
            println!(
                "| {} | {} | {:.4} / {:.4} / {:.4} | {:.3} / {:.3} | {}/{SEEDS} |",
                fx.dataset,
                k.label(),
                rej.iter().copied().fold(f64::INFINITY, f64::min),
                rej.iter().sum::<f64>() / rej.len() as f64,
                rej.iter().copied().fold(0.0, f64::max),
                ks[0],
                ks[ks.len() / 2],
                ks.iter().filter(|&&x| x <= 0.01).count()
            );
        }
    }
}

// ------------------------------------------------------------ cache = uncached

fn toy_dataset(seed: u64) -> Dataset {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut obs = Vec::new();
    for site in 0..60 {
        for t in [0.0, 5.0, 15.0, 60.0] {
            for r in 0..2 {
                let missing = (site % 5 == 0 && t == 15.0 && r == 1) || (site % 7 == 0 && t == 5.0);
                let v: f64 = rng.sample(StandardNormal);
                obs.push(Observation {
                    site_id: format!("s{site:03}"),
                    condition: if site % 2 == 0 { "A" } else { "B" }.into(),
                    replicate: r.to_string(),
                    time: t,
                    value: if missing { f64::NAN } else { 20.0 + 0.5 * v },
                    sigma: None,
                    tech_replicate: None,
                });
            }
        }
    }
    Dataset::new(
        DatasetMeta {
            dataset_id: "toy".into(),
            time_unit: "min".into(),
            value_type: ValueType::Log2Intensity,
            warp: Warp::Identity,
        },
        obs,
    )
    .unwrap()
}

#[test]
fn cached_null_equals_uncached_every_kernel() {
    let ds = toy_dataset(8);
    for &k in KernelKind::ALL {
        let res = smooth(
            &ds,
            &SmoothOptions {
                kernel: k,
                ..Default::default()
            },
        )
        .unwrap();
        let so = StatsOptions {
            seed: 42,
            ..Default::default()
        };
        let st = compute(&ds, &res, &so).unwrap();
        assert!(st.n_patterns >= 3, "{}", st.n_patterns);
        for (s, r) in ds.series().iter().zip(&st.series) {
            let t = llr_test(
                &s.data,
                res.hyper,
                res.replicate_noise,
                res.mean_model,
                B,
                42,
            )
            .unwrap();
            assert_eq!(
                (r.llr, r.p_llr),
                (Some(t.llr), Some(t.p)),
                "{k} {:?}",
                s.key
            );
        }
        println!(
            "{k}: {} series, {} patterns: cached = uncached",
            st.series.len(),
            st.n_patterns
        );
    }
}

// ------------------------------------------------------- contrast coverage

#[test]
fn contrast_coverage_every_kernel() {
    const N: usize = 5000;
    let times = [0.0, 5.0, 15.0, 30.0, 60.0];
    for &k in KernelKind::ALL {
        let h = Hyper {
            length_scale: 20.0,
            signal_var: 1.0,
            noise_var: 0.25,
            kernel: k,
        };
        let kern = h.kernel();
        let m = times.len();
        let mut l = vec![vec![0.0; m]; m];
        for i in 0..m {
            for j in 0..=i {
                let c = kern.k(times[i] - times[j]);
                let x = c - (0..j).map(|q| l[i][q] * l[j][q]).sum::<f64>();
                l[i][j] = if i == j { x.sqrt() } else { x / l[j][j] };
            }
        }
        let mut rng = StdRng::seed_from_u64(77 + k as u64);
        let mut obs = Vec::new();
        let mut truth = Vec::new();
        for site in 0..N {
            let z: Vec<f64> = (0..m).map(|_| rng.sample(StandardNormal)).collect();
            let f: Vec<f64> = (0..m)
                .map(|i| (0..=i).map(|q| l[i][q] * z[q]).sum())
                .collect();
            for (i, &t) in times.iter().enumerate() {
                for r in 0..2 {
                    let e: f64 = rng.sample(StandardNormal);
                    obs.push(Observation {
                        site_id: format!("s{site:05}"),
                        condition: "A".into(),
                        replicate: r.to_string(),
                        time: t,
                        value: 20.0 + f[i] + h.noise_var.sqrt() * e,
                        sigma: None,
                        tech_replicate: None,
                    });
                }
            }
            truth.push(f);
        }
        let ds = Dataset::new(
            DatasetMeta {
                dataset_id: "cov".into(),
                time_unit: "min".into(),
                value_type: ValueType::Log2Intensity,
                warp: Warp::Identity,
            },
            obs,
        )
        .unwrap();
        let res = smooth(
            &ds,
            &SmoothOptions {
                hyper: HyperMode::Fixed(h),
                kernel: k,
                ..Default::default()
            },
        )
        .unwrap();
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
            let j = times.iter().position(|&t| t == c.time).unwrap();
            let target = truth[c.series][j] - truth[c.series][0];
            tot += 1;
            hit += usize::from(c.lo95.unwrap() <= target && target <= c.hi95.unwrap());
        }
        let cov = hit as f64 / tot as f64;
        println!("{k}: 95 % contrast coverage {cov:.4} over {tot} contrasts of {N} series");
        assert!((cov - 0.95).abs() <= 0.01, "{k}: coverage {cov}");
    }
}

// ------------------------------------------------------------------ power

#[test]
fn power_and_realised_fdr() {
    // Matérn 5/2 at known hyperparameters, constant mean, 2 replicates per
    // time, noise SD 1. A change of size delta (noise SDs): f = 0 at the
    // first time, delta at every later time.
    let h = Hyper {
        length_scale: 20.0,
        signal_var: 1.0,
        noise_var: 1.0,
        kernel: KernelKind::Matern52,
    };
    let r = ReplicateNoise::default();
    let designs: [&[f64]; 3] = [
        &[0.0, 60.0],
        &[0.0, 15.0, 60.0],
        &[0.0, 5.0, 15.0, 30.0, 60.0],
    ];
    println!(
        "\n| distinct times | delta (noise SD) | power at alpha = 0.05 | realised FDR at q = 0.05 (10 % changed) | discoveries |"
    );
    println!("|---|---|---|---|---|");
    for times in designs {
        let mut s = SeriesData::default();
        for &t in times {
            for _ in 0..2 {
                s.u.push(t);
                s.y.push(0.0);
                s.obs_var.push(0.0);
            }
        }
        let null = LlrNull::new(&s, h, r, MeanModel::Constant, B, 3).unwrap();
        let mut rng = StdRng::seed_from_u64(times.len() as u64);
        let mut prev_power = 0.0;
        for delta in [0.5, 1.0, 2.0, 3.0] {
            let n = 10_000;
            let mut p = Vec::with_capacity(n);
            let mut changed = Vec::with_capacity(n);
            for g in 0..n {
                let ch = g % 10 == 0;
                let y: Vec<f64> =
                    s.u.iter()
                        .map(|&t| {
                            let e: f64 = rng.sample(StandardNormal);
                            5.0 + if ch && t > times[0] { delta } else { 0.0 } + e
                        })
                        .collect();
                p.push(null.p_value(null.llr(&y)));
                changed.push(ch);
            }
            let n_ch = changed.iter().filter(|&&c| c).count();
            let power = p
                .iter()
                .zip(&changed)
                .filter(|(x, c)| **c && **x <= 0.05)
                .count() as f64
                / n_ch as f64;
            let q = bh(&p);
            let disc = q.iter().filter(|&&x| x < 0.05).count();
            let false_disc = q
                .iter()
                .zip(&changed)
                .filter(|(x, c)| **x < 0.05 && !**c)
                .count();
            let fdr = if disc > 0 {
                false_disc as f64 / disc as f64
            } else {
                0.0
            };
            println!(
                "| {} | {delta} | {power:.3} | {fdr:.3} | {disc} |",
                times.len()
            );
            assert!(power + 0.02 >= prev_power, "power should grow with delta");
            prev_power = power;
            if disc >= 50 {
                assert!(fdr <= 0.08, "realised FDR {fdr}");
            }
        }
    }
}

// --------------------------------------------------------------- regression

#[test]
fn smoothing_output_unchanged_with_and_without_statistics() {
    // Same input as tests/fixtures/bundle_kernels (written at commit
    // 3793242, before the statistics): the tables must be byte-identical
    // with statistics on and off.
    let ds = Dataset::read_table(
        Path::new(FIXTURES).join("bundle_v030_input.csv"),
        DatasetMeta {
            dataset_id: "unnamed".into(),
            time_unit: "min".into(),
            value_type: ValueType::Log2Intensity,
            warp: Warp::Identity,
        },
    )
    .unwrap();
    let res = smooth(&ds, &SmoothOptions::default()).unwrap();
    let fixture = Path::new(FIXTURES).join("bundle_kernels");
    for (name, so) in [
        ("on", StatsOptions::default()),
        ("off", StatsOptions::disabled()),
    ] {
        let dir = std::env::temp_dir().join(format!("ptmcurve-gate-{name}-{}", std::process::id()));
        let st = compute(&ds, &res, &so).unwrap();
        ptmcurve::bundle::write_bundle_with_stats(&dir, &ds, &res, None, &st).unwrap();
        for f in ["curves.csv", "series.csv", "observations.csv"] {
            common::assert_csv_close(
                &std::fs::read_to_string(dir.join(f)).unwrap(),
                &std::fs::read_to_string(fixture.join(f)).unwrap(),
                &format!("statistics {name}: {f}"),
            );
        }
        assert_eq!(dir.join("stats.csv").exists(), name == "on");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
