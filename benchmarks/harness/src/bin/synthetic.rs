//! Synthetic recovery: series with a known true curve, smoothed with
//! `ptmcurve` on sparse designs, scored against the truth itself.
//!
//! The subsample benchmark can only score against noisy held-out
//! measurements. Here the latent curve is known, so the 50 % / 90 % bands
//! can be checked as bands for the *curve*, not for new measurements.
//!
//! Truths:
//! - `gp(ℓ)`: drawn from the model itself (Matérn 5/2, σf² = 1) — the
//!   well-specified case, run for several true length-scales;
//! - `sigmoid`, `transient`: not GP draws (a saturating rise and a
//!   rise-and-decay pulse with random amplitude and timing) — misspecified.
//!
//! Every series gets a random baseline N(20, 2²) and 3 replicate
//! measurements per time with noise variance 0.1. Hyperparameters are fitted
//! by pooled empirical Bayes exactly as `ptmcurve smooth` does. Scores use
//! a grid of 61 points over the experiment, restricted to each series'
//! observed range (no extrapolation):
//! - coverage of the true curve by the 50 % and 90 % bands, at all grid
//!   points and at grid points between observation times only;
//! - RMSE of the posterior mean and of linear interpolation through the
//!   per-time means, against the truth.

use clap::Parser;
use faer::{Mat, Side};
use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::gp::Hyper;
use ptmcurve::smooth::{SmoothOptions, smooth};
use ptmcurve_bench::linear;
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rand_distr::StandardNormal;
use std::collections::BTreeMap;

const Z50: f64 = 0.674_489_750_196_081_7;
const Z90: f64 = 1.644_853_626_951_472_2;
const NOISE_VAR: f64 = 0.1;
const REPLICATES: usize = 3;
const T_END: f64 = 60.0;

#[derive(Parser)]
struct Args {
    /// Series per configuration.
    #[arg(long, default_value_t = 2000)]
    n: usize,
    /// Output JSON.
    #[arg(long)]
    out: std::path::PathBuf,
    #[arg(long, default_value_t = 1)]
    seed: u64,
}

#[derive(Clone, Copy)]
enum Truth {
    Gp(f64),
    Sigmoid,
    Transient,
}

impl Truth {
    fn name(self) -> String {
        match self {
            Truth::Gp(l) => format!("gp(ℓ={l})"),
            Truth::Sigmoid => "sigmoid".into(),
            Truth::Transient => "transient".into(),
        }
    }
}

/// True curves (without baseline) of `n` series at times `t`.
fn draw(truth: Truth, n: usize, t: &[f64], rng: &mut StdRng) -> Vec<Vec<f64>> {
    let z = |rng: &mut StdRng| rng.sample::<f64, _>(StandardNormal);
    match truth {
        Truth::Gp(l) => {
            let k = Hyper {
                length_scale: l,
                signal_var: 1.0,
                noise_var: 0.0,
                kernel: Default::default(),
            }
            .kernel();
            let m = t.len();
            let kmat = Mat::from_fn(m, m, |i, j| {
                k.k(t[i] - t[j]) + if i == j { 1e-9 } else { 0.0 }
            });
            let llt = kmat
                .llt(Side::Lower)
                .expect("kernel matrix is positive definite");
            let l = llt.L();
            (0..n)
                .map(|_| {
                    let e: Vec<f64> = (0..m).map(|_| z(rng)).collect();
                    (0..m)
                        .map(|i| (0..=i).map(|j| l[(i, j)] * e[j]).sum())
                        .collect()
                })
                .collect()
        }
        Truth::Sigmoid => (0..n)
            .map(|_| {
                let a = 1.5 * z(rng);
                let mid = rng.random_range(5.0..25.0);
                t.iter()
                    .map(|&x| a / (1.0 + (-(x - mid) / 3.0).exp()))
                    .collect()
            })
            .collect(),
        Truth::Transient => (0..n)
            .map(|_| {
                let a = 1.5 * z(rng);
                let tau = rng.random_range(3.0..15.0);
                t.iter()
                    .map(|&x| a * (x / tau) * (1.0 - x / tau).exp())
                    .collect()
            })
            .collect(),
    }
}

#[derive(Default, serde::Serialize)]
struct Score {
    n_points: usize,
    in50: usize,
    in90: usize,
    n_between: usize,
    in50_between: usize,
    in90_between: usize,
    sq_gp: f64,
    sq_linear: f64,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a = Args::parse();
    let grid: Vec<f64> = (0..=60).map(|i| T_END * i as f64 / 60.0).collect();
    let designs: [&[f64]; 4] = [
        &[0.0, 60.0],
        &[0.0, 15.0, 60.0],
        &[0.0, 5.0, 15.0, 60.0],
        &[0.0, 5.0, 10.0, 20.0, 30.0, 60.0],
    ];
    let truths = [
        Truth::Gp(5.0),
        Truth::Gp(15.0),
        Truth::Gp(60.0),
        Truth::Sigmoid,
        Truth::Transient,
    ];
    let mut rows = Vec::new();
    for (ti, &truth) in truths.iter().enumerate() {
        for (di, design) in designs.iter().enumerate() {
            let mut rng = StdRng::seed_from_u64(
                a.seed
                    .wrapping_mul(1000)
                    .wrapping_add((ti * 10 + di) as u64),
            );
            // truth on the design times followed by the grid
            let all: Vec<f64> = design.iter().chain(&grid).copied().collect();
            let f = draw(truth, a.n, &all, &mut rng);
            let mut obs = Vec::new();
            let mut base = Vec::with_capacity(a.n);
            for (s, fs) in f.iter().enumerate() {
                let b = 20.0 + 2.0 * rng.sample::<f64, _>(StandardNormal);
                base.push(b);
                for (i, &t) in design.iter().enumerate() {
                    for r in 0..REPLICATES {
                        let e: f64 = rng.sample(StandardNormal);
                        obs.push(Observation {
                            site_id: format!("s{s:05}"),
                            condition: "c".into(),
                            replicate: (r + 1).to_string(),
                            time: t,
                            value: b + fs[i] + NOISE_VAR.sqrt() * e,
                            sigma: None,
                            tech_replicate: None,
                        });
                    }
                }
            }
            let ds = Dataset::new(
                DatasetMeta {
                    dataset_id: "synthetic".into(),
                    time_unit: "min".into(),
                    value_type: ValueType::Log2Intensity,
                    warp: Warp::Identity,
                },
                obs,
            )?;
            let res = smooth(
                &ds,
                &SmoothOptions {
                    grid: Some(grid.clone()),
                    ..Default::default()
                },
            )?;
            // per-time means for the linear baseline
            let mut means: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
            for o in &ds.observations {
                means
                    .entry(&o.site_id)
                    .or_insert_with(|| vec![0.0; design.len()])[design
                    .iter()
                    .position(|&t| t == o.time)
                    .expect("design time")] += o.value / REPLICATES as f64;
            }
            let mut sc = Score::default();
            for sr in &res.series {
                let s: usize = sr.key.site_id[1..].parse()?;
                let m = &means[sr.key.site_id.as_str()];
                for (j, &t) in sr.time.iter().enumerate() {
                    let gi = grid.iter().position(|&g| g == t).expect("grid time");
                    let truth_v = base[s] + f[s][design.len() + gi];
                    let err = sr.mean[j] - truth_v;
                    let i50 = err.abs() <= Z50 * sr.sd[j];
                    let i90 = err.abs() <= Z90 * sr.sd[j];
                    sc.n_points += 1;
                    sc.in50 += i50 as usize;
                    sc.in90 += i90 as usize;
                    if !design.contains(&t) {
                        sc.n_between += 1;
                        sc.in50_between += i50 as usize;
                        sc.in90_between += i90 as usize;
                    }
                    sc.sq_gp += err * err;
                    let lin = linear(design, m, t) - truth_v;
                    sc.sq_linear += lin * lin;
                }
            }
            let fit = res.hyper_fit.as_ref().expect("pooled fit");
            let n = sc.n_points as f64;
            eprintln!(
                "{:<11} times {:<24} ℓ̂ {:>8.2}  σf² {:.3}  σn² {:.3}  cov50 {:.3} cov90 {:.3} (between obs {:.3}/{:.3})  rmse gp {:.4} lin {:.4}  converged {}",
                truth.name(),
                format!("{design:?}"),
                res.hyper.length_scale,
                res.hyper.signal_var,
                res.hyper.noise_var,
                sc.in50 as f64 / n,
                sc.in90 as f64 / n,
                sc.in50_between as f64 / sc.n_between.max(1) as f64,
                sc.in90_between as f64 / sc.n_between.max(1) as f64,
                (sc.sq_gp / n).sqrt(),
                (sc.sq_linear / n).sqrt(),
                fit.converged,
            );
            rows.push(serde_json::json!({
                "truth": truth.name(),
                "design": design,
                "n_series": a.n,
                "hyper": res.hyper,
                "replicate_noise": res.replicate_noise,
                "fit_converged": fit.converged,
                "fit_grad_norm": fit.grad_norm,
                "cov50": sc.in50 as f64 / n,
                "cov90": sc.in90 as f64 / n,
                "cov50_between_observations": sc.in50_between as f64 / sc.n_between.max(1) as f64,
                "cov90_between_observations": sc.in90_between as f64 / sc.n_between.max(1) as f64,
                "rmse_gp": (sc.sq_gp / n).sqrt(),
                "rmse_linear": (sc.sq_linear / n).sqrt(),
                "score": sc,
            }));
        }
    }
    serde_json::to_writer_pretty(
        std::fs::File::create(&a.out)?,
        &serde_json::json!({
            "truth_signal_var": 1.0,
            "truth_noise_var": NOISE_VAR,
            "replicates_per_time": REPLICATES,
            "baseline": "N(20, 2^2) per series",
            "seed": a.seed,
            "grid": grid,
            "results": rows,
        }),
    )?;
    Ok(())
}
