//! Subsample benchmark: train on k of the observed time points, score the
//! held-out interior time points.
//!
//! For every k-subset S of the dataset's time points:
//!
//! 1. the GP hyperparameters (and nested replicate variances) are refitted by
//!    pooled empirical Bayes on the observations at S only;
//! 2. each (site, condition) series is conditioned on its observations at S;
//! 3. every held-out time strictly inside the series' training range is
//!    scored (no extrapolation). All measurements at a held-out time are
//!    held out.
//!
//! Scoring unit: one biological unit (time, replicate) at a held-out time.
//! Its target is the mean of its measurements; technical repeats are
//! repeats, so the GP predictive variance is that of this mean under the
//! nested noise model. Linear and PCHIP interpolate the per-time means of
//! the training biological units. Coverage is the share of units inside the
//! central 50 % / 90 % predictive interval; it is reported as not assessable
//! when the data have no replicate spread (one value per series and time,
//! no known SD).

use std::collections::BTreeMap;
use std::path::PathBuf;

use clap::Parser;
use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::gp::{GpPosterior, Hyper, MeanModel, ReplicateNoise, closed_form_signal_var};
use ptmcurve::hyper::{fit_pooled_with_progress, initial_guess};
use ptmcurve::kernel::KernelKind;
use ptmcurve::smooth::{NoiseMode, ScaleMode};
use ptmcurve::{design, ingest};
use ptmcurve_bench::progress::Bars;
use ptmcurve_bench::{combinations, linear, pchip};
use rand::SeedableRng;
use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rayon::prelude::*;
use serde::Serialize;

#[derive(Parser)]
struct Args {
    /// Quantified file of a supported tool (with --design), or a long table
    /// (with --long).
    input: PathBuf,
    /// Design table for the quantified file.
    #[arg(long)]
    design: Option<PathBuf>,
    /// Treat the input as a long table (site_id, condition, replicate, time,
    /// value[, sigma, tech_replicate]) with this value type:
    /// log2_intensity, log2_ratio or log2_fc.
    #[arg(long)]
    long: Option<String>,
    /// Dataset id for the report.
    #[arg(long)]
    id: String,
    /// Time unit for a long table.
    #[arg(long, default_value = "min")]
    time_unit: String,
    /// Subset sizes.
    #[arg(long, value_delimiter = ',', default_value = "2,3,4")]
    k: Vec<usize>,
    /// Conditions left out of the benchmark (repeatable).
    #[arg(long)]
    exclude_condition: Vec<String>,
    /// A time point every training subset must contain (e.g. a t0 fixed by
    /// construction).
    #[arg(long)]
    anchor: Option<f64>,
    /// Log time warp offset c: u = ln(t + c).
    #[arg(long)]
    log_warp: Option<f64>,
    /// Subtract each sample's median log2 value before smoothing (the
    /// normalisation of de Graaf et al. 2014). Quantified-file input only.
    #[arg(long)]
    center_samples: bool,
    /// At most this many series (random, fixed seed) for the hyperparameter
    /// fit of each subset; all series are scored.
    #[arg(long)]
    eb_series: Option<usize>,
    /// Mean model (`zero` or `constant`); default from the value type.
    #[arg(long)]
    mean_model: Option<String>,
    /// L-BFGS iterations.
    #[arg(long, default_value_t = 200)]
    max_iters: u64,
    #[arg(long, default_value_t = 1)]
    seed: u64,
    /// Kernel (run-level): matern52, matern32, matern72 or se.
    #[arg(long, default_value = "matern52")]
    kernel: KernelKind,
    /// Per-series scale: ml (pooled) or closed_form (experimental).
    #[arg(long, default_value = "ml", value_parser = parse_scale)]
    scale: ScaleMode,
    /// Noise model: pooled (default) or per_series (opt-in; factors from the
    /// training data of each subset, as ptmcurve::smooth computes them).
    #[arg(long, default_value = "pooled", value_parser = parse_noise)]
    noise: NoiseMode,
    /// Also write per-series score sums (TSV: k, site_id, condition,
    /// n_units, sq_gp, in50, in90, w50, w90; summed over the subsets of each k), for
    /// the paired bootstrap of `compare`.
    #[arg(long)]
    series_out: Option<PathBuf>,
    /// JSON report.
    #[arg(long)]
    out: PathBuf,
}

fn parse_scale(s: &str) -> Result<ScaleMode, String> {
    serde_json::from_value(serde_json::json!(s))
        .map_err(|_| format!("unknown scale {s:?}; valid: ml, closed_form"))
}

fn parse_noise(s: &str) -> Result<NoiseMode, String> {
    serde_json::from_value(serde_json::json!(s))
        .map_err(|_| format!("unknown noise {s:?}; valid: pooled, per_series"))
}

#[derive(Default, Clone, Serialize)]
struct Score {
    n_units: usize,
    n_series: usize,
    sq_gp: f64,
    sq_linear: f64,
    sq_pchip: f64,
    in50: usize,
    in90: usize,
    /// Sum of the widths of the central 50 % / 90 % predictive intervals.
    w50: f64,
    w90: f64,
}

impl Score {
    fn add(&mut self, o: &Score) {
        self.n_units += o.n_units;
        self.n_series += o.n_series;
        self.sq_gp += o.sq_gp;
        self.sq_linear += o.sq_linear;
        self.sq_pchip += o.sq_pchip;
        self.in50 += o.in50;
        self.in90 += o.in90;
        self.w50 += o.w50;
        self.w90 += o.w90;
    }
    fn summary(&self, coverage: bool) -> serde_json::Value {
        let n = self.n_units as f64;
        let cov = |c: usize| {
            if coverage {
                serde_json::json!(c as f64 / n)
            } else {
                serde_json::json!("not assessable (no replicate spread)")
            }
        };
        serde_json::json!({
            "n_units": self.n_units,
            "n_series_scored": self.n_series,
            "rmse_gp": (self.sq_gp / n).sqrt(),
            "rmse_linear": (self.sq_linear / n).sqrt(),
            "rmse_pchip": (self.sq_pchip / n).sqrt(),
            "coverage50": cov(self.in50),
            "coverage90": cov(self.in90),
            "mean_width50": self.w50 / n,
            "mean_width90": self.w90 / n,
        })
    }
}

/// Measurements of one series grouped by time, then biological unit.
type Units = BTreeMap<u64, BTreeMap<String, Vec<(f64, Option<String>, f64)>>>;

fn units(ds: &Dataset, rows: &[usize]) -> Units {
    let mut out: Units = BTreeMap::new();
    for &i in rows {
        let o = &ds.observations[i];
        if o.value.is_finite() {
            out.entry(o.time.to_bits())
                .or_default()
                .entry(o.replicate.clone())
                .or_default()
                .push((
                    o.value,
                    o.tech_replicate.clone(),
                    o.sigma.map_or(0.0, |s| s * s),
                ));
        }
    }
    out
}

fn mean(v: impl Iterator<Item = f64>) -> f64 {
    let (s, n) = v.fold((0.0, 0usize), |(s, n), x| (s + x, n + 1));
    s / n as f64
}

/// Variance of the mean of one unit's measurements around f(t).
fn unit_mean_var(m: &[(f64, Option<String>, f64)], r: ReplicateNoise, noise: f64) -> f64 {
    let n = m.len() as f64;
    let mut tech: BTreeMap<Option<&str>, usize> = BTreeMap::new();
    for (_, t, _) in m {
        *tech.entry(t.as_deref()).or_default() += 1;
    }
    let tech_part: f64 = tech.values().map(|&c| (c as f64 / n).powi(2)).sum();
    r.bio_var + r.tech_var * tech_part + m.iter().map(|(_, _, s)| noise + s).sum::<f64>() / (n * n)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a = Args::parse();
    if a.noise == NoiseMode::PerSeries && a.scale == ScaleMode::ClosedForm {
        return Err("--noise per_series and --scale closed_form cannot be combined (as in ptmcurve::smooth)".into());
    }
    let started = std::time::Instant::now();
    let mut per_series_rows: Vec<String> = Vec::new();
    let warp = a
        .log_warp
        .map_or(Warp::Identity, |c| Warp::Log { offset: c });
    let mut provenance = serde_json::json!({});
    let mut ds = if let Some(vt) = &a.long {
        let value_type: ValueType = serde_json::from_value(serde_json::json!(vt))?;
        Dataset::read_table(
            &a.input,
            DatasetMeta {
                dataset_id: a.id.clone(),
                time_unit: a.time_unit.clone(),
                value_type,
                warp,
            },
        )?
    } else {
        let mut ing = ingest::read(&a.input)?;
        let d = design::resolve(&ing.samples, &a.input, a.design.as_deref())?;
        if a.center_samples {
            let mut by_sample: BTreeMap<String, Vec<f64>> = BTreeMap::new();
            for r in &ing.rows {
                if r.value.is_finite() {
                    by_sample.entry(r.sample.clone()).or_default().push(r.value);
                }
            }
            let med: BTreeMap<String, f64> = by_sample
                .into_iter()
                .map(|(s, mut v)| {
                    v.sort_by(|x, y| x.partial_cmp(y).unwrap());
                    let n = v.len();
                    let m = if n % 2 == 1 {
                        v[n / 2]
                    } else {
                        0.5 * (v[n / 2 - 1] + v[n / 2])
                    };
                    (s, m)
                })
                .collect();
            for r in &mut ing.rows {
                r.value -= med[&r.sample];
            }
            ing.notes
                .push("benchmark: each sample centred on its median log2 value".into());
        }
        provenance = ingest::input_provenance(&ing, &d);
        ingest::to_dataset(&ing, &d, &a.id, warp)?
    };
    let n_before = ds.observations.len();
    ds.observations
        .retain(|o| !a.exclude_condition.contains(&o.condition));
    eprintln!(
        "{} observations ({} left out by --exclude-condition)",
        ds.observations.len(),
        n_before - ds.observations.len()
    );
    let full_series = ds.series();
    let full_units: BTreeMap<_, Units> = full_series
        .iter()
        .map(|s| (s.key.clone(), units(&ds, &s.rows)))
        .collect();
    // Replicate spread: two finite values at one (series, time), or a known SD.
    let coverage = ds.observations.iter().any(|o| o.sigma.is_some())
        || full_units.values().any(|u| {
            u.values()
                .any(|b| b.values().map(Vec::len).sum::<usize>() >= 2)
        });
    let mut times: Vec<f64> = ds.observations.iter().map(|o| o.time).collect();
    times.sort_by(|x, y| x.partial_cmp(y).unwrap());
    times.dedup();
    eprintln!(
        "times {times:?}; {} series; coverage assessable: {coverage}",
        full_series.len()
    );
    let mean_model: MeanModel = match &a.mean_model {
        Some(m) => serde_json::from_value(serde_json::json!(m))?,
        None => ds.meta.value_type.default_mean_model(),
    };

    // Every scored subset up front, so the progress bar has a total.
    let mut plan: Vec<(usize, Vec<f64>, Vec<f64>)> = Vec::new();
    for &k in &a.k {
        for comb in combinations(times.len(), k) {
            let train: Vec<f64> = comb.iter().map(|&i| times[i]).collect();
            if a.anchor.is_some_and(|t0| !train.contains(&t0)) {
                continue;
            }
            let (lo, hi) = (train[0], train[k - 1]);
            let held: Vec<f64> = times
                .iter()
                .copied()
                .filter(|t| *t > lo && *t < hi && !train.contains(t))
                .collect();
            if !held.is_empty() {
                plan.push((k, train, held));
            }
        }
    }
    let bars = Bars::new(plan.len() as u64);

    let mut per_k = Vec::new();
    for &k in &a.k {
        let mut per_series: BTreeMap<ptmcurve::data::SeriesKey, Score> = BTreeMap::new();
        let mut total = Score::default();
        let mut subsets = Vec::new();
        for (_, train, held) in plan.iter().filter(|p| p.0 == k) {
            let (train, held) = (train.clone(), held.clone());
            bars.subset(&format!("k={k} train={train:?}"));
            let obs: Vec<Observation> = ds
                .observations
                .iter()
                .filter(|o| train.contains(&o.time))
                .cloned()
                .collect();
            let dtrain = Dataset::new(ds.meta.clone(), obs)?;
            let series = dtrain.series();
            let mut usable: Vec<usize> = (0..series.len())
                .filter(|&i| series[i].n_distinct_times >= 2)
                .collect();
            let mut eb_idx = usable.clone();
            if let Some(m) = a.eb_series {
                eb_idx.shuffle(&mut StdRng::seed_from_u64(a.seed));
                eb_idx.truncate(m);
            }
            let eb: Vec<_> = eb_idx.iter().map(|&i| &series[i].data).collect();
            let (init, prior) = initial_guess(&eb, mean_model, a.kernel);
            let fit =
                match fit_pooled_with_progress(&eb, mean_model, init, prior, a.max_iters, &bars) {
                    Ok(f) => f,
                    Err(e) => {
                        bars.say(&format!(
                            "k={k} train={train:?}: hyperparameter fit FAILED: {e}"
                        ));
                        bars.done_one();
                        subsets.push(serde_json::json!({
                            "train_times": train,
                            "held_out_times": held,
                            "fit_status": {"converged": false, "error": e.to_string()},
                        }));
                        continue;
                    }
                };
            let (h, r) = (fit.hyper, fit.replicate_noise);
            // Per-series noise factors from the training data of this subset.
            let (factors, noise_prior) = match a.noise {
                NoiseMode::Pooled => (None, None),
                NoiseMode::PerSeries => {
                    let (f, p) = ptmcurve::noise::factors(&series, h, r);
                    (Some(f), p)
                }
            };
            usable.sort();
            let scored: Vec<(usize, Score)> = usable
                .par_iter()
                .map(|&i| -> Result<(usize, Score), String> {
                    let s = &series[i];
                    let (slo, shi) = (s.t_first().unwrap(), s.t_last().unwrap());
                    let tu = units(&dtrain, &s.rows);
                    // Per training time: mean of the biological-unit means.
                    let (bx, by): (Vec<f64>, Vec<f64>) = tu
                        .iter()
                        .map(|(t, b)| {
                            (
                                f64::from_bits(*t),
                                mean(b.values().map(|m| mean(m.iter().map(|x| x.0)))),
                            )
                        })
                        .unzip();
                    let targets = &full_units[&s.key];
                    let ht: Vec<f64> = held
                        .iter()
                        .copied()
                        .filter(|t| *t > slo && *t < shi && targets.contains_key(&t.to_bits()))
                        .collect();
                    let mut sc = Score::default();
                    if ht.is_empty() {
                        return Ok((i, sc));
                    }
                    // Closed-form scale: this series' s², noise at the pooled ratios
                    // (as ptmcurve::smooth does).
                    let (h, r) = match a.scale {
                        ScaleMode::Ml => (h, r),
                        ScaleMode::ClosedForm => {
                            let s2 = closed_form_signal_var(&s.data, h, r, mean_model)
                                .map_err(|e| e.to_string())?
                                .max(ptmcurve::smooth::CLOSED_FORM_FLOOR * h.signal_var);
                            let f = s2 / h.signal_var;
                            (
                                Hyper {
                                    signal_var: s2,
                                    noise_var: h.noise_var * f,
                                    ..h
                                },
                                ReplicateNoise {
                                    bio_var: r.bio_var * f,
                                    tech_var: r.tech_var * f,
                                },
                            )
                        }
                    };
                    let (h, r) = match &factors {
                        Some(f) => ptmcurve::noise::scaled(h, r, f[i]),
                        None => (h, r),
                    };
                    let post = GpPosterior::fit_rep(&s.data, h, r, mean_model)
                        .map_err(|e| e.to_string())?;
                    let u: Vec<f64> = ht.iter().map(|&t| warp.apply(t)).collect();
                    let p = post.predict(&u);
                    sc.n_series = 1;
                    for (j, t) in ht.iter().enumerate() {
                        let (lin, pch) = (linear(&bx, &by, *t), pchip(&bx, &by, *t));
                        for m in targets[&t.to_bits()].values() {
                            let y = mean(m.iter().map(|x| x.0));
                            let sd = (p.f_cov[(j, j)].max(0.0) + unit_mean_var(m, r, h.noise_var))
                                .sqrt();
                            let z = ((y - p.f_mean[j]) / sd).abs();
                            sc.n_units += 1;
                            sc.sq_gp += (y - p.f_mean[j]).powi(2);
                            sc.sq_linear += (y - lin).powi(2);
                            sc.sq_pchip += (y - pch).powi(2);
                            sc.in50 += usize::from(z <= 0.674_489_750_196_081_7);
                            sc.in90 += usize::from(z <= 1.644_853_626_951_472_2);
                            sc.w50 += 2.0 * 0.674_489_750_196_081_7 * sd;
                            sc.w90 += 2.0 * 1.644_853_626_951_472_2 * sd;
                        }
                    }
                    Ok((i, sc))
                })
                .collect::<Result<_, String>>()?;
            let mut score = Score::default();
            for (i, sc) in &scored {
                score.add(sc);
                if sc.n_units > 0 {
                    let e = per_series.entry(series[*i].key.clone()).or_default();
                    e.add(sc);
                }
            }
            let cov90 = if coverage {
                format!("{:.3}", score.in90 as f64 / score.n_units as f64)
            } else {
                "not assessable".into()
            };
            bars.done_one();
            bars.say(&format!(
                "k={k} train={train:?} held={held:?}: {} units, rmse gp {:.4} lin {:.4} pchip {:.4}, cov90 {cov90}; fit {} it, |g| {:.1e}",
                score.n_units,
                (score.sq_gp / score.n_units as f64).sqrt(),
                (score.sq_linear / score.n_units as f64).sqrt(),
                (score.sq_pchip / score.n_units as f64).sqrt(),
                fit.iterations,
                fit.grad_norm
            ));
            total.add(&score);
            subsets.push(serde_json::json!({
                "train_times": train,
                "held_out_times": held,
                "hyper": h,
                "replicate_noise": r,
                "replicate_levels": fit.replicate_levels,
                "noise_prior": noise_prior,
                "fit_status": {
                    "converged": fit.converged,
                    "iterations": fit.iterations,
                    "grad_norm": fit.grad_norm,
                    "line_searches": fit.line_searches,
                    "termination": fit.termination,
                    "eb_series": eb.len(),
                },
                "score": score.summary(coverage),
            }));
        }
        let n_failed = subsets
            .iter()
            .filter(|s| s["fit_status"]["converged"] == false)
            .count();
        for (key, sc) in &per_series {
            per_series_rows.push(format!(
                "{k}\t{}\t{}\t{}\t{:?}\t{}\t{}\t{:?}\t{:?}",
                key.site_id, key.condition, sc.n_units, sc.sq_gp, sc.in50, sc.in90, sc.w50, sc.w90
            ));
        }
        per_k.push(serde_json::json!({
            "k": k,
            "n_subsets": subsets.len(),
            "n_subsets_fit_failed": n_failed,
            "pooled": total.summary(coverage),
            "subsets": subsets,
        }));
    }
    let report = serde_json::json!({
        "dataset": a.id,
        "input": provenance,
        "options": {
            "k": a.k, "exclude_condition": a.exclude_condition, "anchor": a.anchor,
            "warp": warp, "center_samples": a.center_samples, "eb_series": a.eb_series,
            "max_iters": a.max_iters, "seed": a.seed, "mean_model": mean_model,
            "kernel": a.kernel, "scale": a.scale, "noise": a.noise,
        },
        "runtime_s": started.elapsed().as_secs_f64(),
        "times": times,
        "n_series": full_series.len(),
        "coverage_assessable": coverage,
        "per_k": per_k,
    });
    if let Some(p) = &a.series_out {
        let mut t = String::from("k\tsite_id\tcondition\tn_units\tsq_gp\tin50\tin90\tw50\tw90\n");
        for r in &per_series_rows {
            t.push_str(r);
            t.push('\n');
        }
        std::fs::write(p, t)?;
    }
    // Written last: its presence marks a finished (dataset, variant).
    std::fs::write(&a.out, serde_json::to_string_pretty(&report)?)?;
    Ok(())
}
