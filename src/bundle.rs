//! Output bundle: plain CSV tables plus `metadata.json`, readable without this
//! package.
//!
//! | file | one row per | columns |
//! |---|---|---|
//! | `curves.csv` | series × reported grid time | `site_id, condition, time, mean, sd, velocity_mean, velocity_sd, interpolated, extrapolated` |
//! | `series.csv` | series | `site_id, condition, n_rows, n_missing, n_distinct_times, t_first, t_last, not_smoothable, constrained, mean_sd_ratio, baseline, jitter, fit_converged, fit_iterations, fit_grad_norm, ptm_id, protein, gene, residue, position, ptm` |
//! | `observations.csv` | input row | `site_id, condition, replicate, time, value, sigma, used, tech_replicate, ptm_id, protein, gene, residue, position, ptm, noise_sd` (all rows; times in minutes, values unchanged; missing values empty; `tech_replicate` empty without a technical level) |
//! | `covariance.csv` (optional) | series × (i ≤ j) | `site_id, condition, time_i, time_j, cov` |
//! | `samples.csv` (optional) | series × sample × time | `site_id, condition, sample, time, value` |
//! | `shapes.csv` (optional) | series × reported grid time | `site_id, condition, time, mean, sd, velocity_mean, velocity_sd, w_constant, w_saturating, w_transient` (parametric comparison) |
//! | `stats.csv` (statistics on) | series | `site_id, condition, n_obs, n_distinct_times, d_resid, s2_resid, low_power, llr, p_llr, q_llr, mod_f, mod_f_df1, mod_f_df2, p_mod_f, q_mod_f` (type A; see [`crate::guide::statistics`]) |
//! | `contrasts.csv` (statistics on) | series × distinct observed time | `site_id, condition, time, ref_time, is_ref, contrast_mean, contrast_sd, p_gt0, p_lt0, lo95, hi95, bfdr, p_velocity_gt0` (type B), `mod_t, mod_t_df, p_mod_t, q_mod_t` (type A) |
//! | `metadata.json` | — | provenance: package version, dataset id, value type, time unit, warp, mean model, hyperparameters and fit, options; for ingested files also `input` (tool, variant, file, SHA-256, rows dropped, notes, design and its source); `statistics` (enabled or disabled and why, kernel, B, seed, reference time, moderated-t prior, diagnostics); `entity_kind`, `ref_time`, `identifiers` |
//! | `figures/curves.svg`, `.pdf`, `.html` | — | written by `ptmcurve smooth` (feature `plot`; not by [`write_bundle`]): see the `plot` module |
//!
//! Hyperparameters are fitted once for all series (pooled), so the `fit_*`
//! columns repeat the status of that one fit for every smoothed series:
//! `fit_converged` (gradient norm at most [`crate::hyper::GRAD_TOL`]),
//! `fit_iterations` (L-BFGS iterations over all starts) and `fit_grad_norm`.
//! They are empty for series that were not smoothed and in hierarchical mode
//! (NUTS; see `bayes_fit` in `metadata.json`). Every start is recorded under
//! `hyper_fit.starts` in `metadata.json`.
//!
//! ## Meaning of the columns a reader must not confuse
//!
//! * `sigma` is the measurement SD **given in the input** for one value.
//! * `noise_sd` is the SD that one used value carried in the fit:
//!   \\(\sqrt{\sigma_n^2 + s_i^2 + \sigma_b^2 + \sigma_e^2}\\), the
//!   fitted noise variance, plus `sigma`² when given, plus the replicate
//!   components of a series with nested replicates. It describes a
//!   **measurement**. Every used row has one: a series too small to smooth
//!   gets the pooled terms. Empty only for unused rows.
//! * Times are in minutes (`Dataset::into_minutes`); a dataset in another unit
//!   is refused.
//! * `curves.csv` `sd` is the posterior SD of the **mean curve**, not
//!   measurement noise.
//! * `series.csv` `baseline` is the GP's constant mean, **not** the value at
//!   the first time point. Do not divide or subtract by it for fold changes:
//!   those are `contrasts.csv`, \\(f(t) - f(t_\mathrm{ref})\\) on the log2
//!   scale. `metadata.json` → `ref_time` is the reference time of the run,
//!   `null` when each series uses its earliest observed time (the `ref_time`
//!   column has the value used).
//! * `extrapolated = true`: the grid time lies outside the series' observed
//!   time range (only reported with `--extrapolate`). Such a row is not
//!   evidence about that time, in particular not about t₀.
//!
//! Identifiers (`ptm_id` … `ptm`) are described in [`crate::identifiers`].
//! Join on `ptm_id` (or `site_id`), never on `gene`.
//!
//! JSON Schemas for `metadata.json` and the CSV rows are in `schema/` of the
//! source package.
//!
//! Under `--scale closed_form` (experimental), `series.csv` also has a
//! column `signal_var` (before `ptm_id`): that series' own closed-form signal variance.
//!
//! Under `--noise per_series` (opt-in), `series.csv` also has a column
//! `noise_factor` (before `ptm_id`): the factor on that series' noise terms
//! ([`crate::noise`]); `observations.csv` `noise_sd` includes it;
//! `metadata.json` has `noise` (`mode`: `per_series`, `prior`: `d0`, `scale`,
//! `n_used`, `n_zero_var`, or `null`), `options.noise` = `per_series`, and the
//! statistics are disabled. Without the option none of this is written (the
//! same format version, 3).
//!
//! ## Format versions
//!
//! | `format_version` | written by | change |
//! |---|---|---|
//! | 1 | ≤ 0.3.0 | first format; `kernel` was always `"matern52"` |
//! | 2 | 0.4.0 | `kernel` names the kernel used (`matern52`, `matern32`, `matern72`, `se`); new `kernel_label`, `scale` (`ml` or `closed_form`) and `prior`; `hyper.kernel`; `series.csv` column `signal_var` only under `closed_form`. Statistics (same version, unreleased 0.4.0): `metadata.json` → `statistics`, and `stats.csv`, `contrasts.csv` when enabled |
//! | 3 | 0.5.0 | identifier columns in `series.csv` and `observations.csv`; `noise_sd`; `extrapolated`; `metadata.json` → `entity_kind`, `ref_time`, `identifiers`. No existing column or value changes |
//!
//! **Migration.** A version-2 bundle lacks the version-3 columns and keys and
//! is otherwise the same. Nothing in a version-1 bundle changes meaning. A reader of
//! version 2 that meets version 1 must take a missing `kernel_label`,
//! `scale`, `prior` or `hyper.kernel` as Matérn 5/2, `ml` and the
//! `hyper_fit.prior` respectively; this crate does so
//! ([`crate::gp::Hyper`] and [`crate::smooth::SmoothOptions`] default the
//! fields). The CSV tables of an `ml` run are unchanged. A bundle without
//! `statistics` (0.3.0) or with `"status": "disabled"` (`--no-stats`, the
//! closed-form scale, hierarchical mode) has no `stats.csv` or
//! `contrasts.csv`; nothing else differs.
//!
//! Infinite degrees of freedom (moderated t with \\(d_0 = \infty\\)) are
//! written as `inf`; other non-finite and missing values as empty fields.
//!
//! `interpolated = true` means no observation exists at that time; it never
//! means the value is an observation. Observations are only in
//! `observations.csv`.

use std::fs::File;
use std::io::BufWriter;
use std::path::Path;

use serde::Serialize;

use crate::data::{Dataset, DatasetMeta};
use crate::error::Result;
use crate::gp::{Hyper, MeanModel};
use crate::hyper::HyperFit;
use crate::hyper::HyperPrior;
use crate::identifiers::{EntityKind, Identifiers, Identity};
use crate::smooth::{NoiseMode, ScaleMode, SmoothOptions, SmoothResult};
use crate::stats::{Moderated, Stats, StatsOptions, StatsStatus};

/// Bundle format version written by this crate. See the module docs for the
/// history and what a reader of an older version must assume.
pub const FORMAT_VERSION: u32 = 3;

/// Contents of `metadata.json`.
#[derive(Debug, Serialize)]
pub struct Provenance<'a> {
    /// Always `"ptmcurve"`.
    pub package: &'static str,
    /// Crate version that wrote the bundle.
    pub version: &'static str,
    /// Bundle format version.
    pub format_version: u32,
    /// Dataset metadata (id, time unit, value type, warp).
    pub dataset: &'a DatasetMeta,
    /// Mean model.
    pub mean_model: MeanModel,
    /// Kernel name ([`crate::kernel::KernelKind`]; absent before format 2,
    /// which means `"matern52"`).
    pub kernel: &'static str,
    /// Human-readable kernel label, for plots and reports.
    pub kernel_label: &'static str,
    /// Per-series scale mode (absent before format 2, which means `ml`).
    pub scale: ScaleMode,
    /// Pooled prior on the hyperparameters, as fitted for this kernel
    /// (also inside `hyper_fit`; repeated here so a reader finds it next to
    /// the kernel). `None` when no pooled fit was made.
    pub prior: Option<&'a HyperPrior>,
    /// Hyperparameters used (warped-time units for the length-scale).
    pub hyper: Hyper,
    /// Pooled fit details, if fitted.
    pub hyper_fit: Option<&'a HyperFit>,
    /// Hierarchical sampler summary, if used.
    #[cfg(feature = "bayes")]
    pub bayes_fit: Option<&'a crate::bayes::BayesFit>,
    /// Requested grid.
    pub grid: &'a [f64],
    /// Options.
    pub options: &'a SmoothOptions,
    /// Counts.
    pub n_series: usize,
    /// Series flagged not smoothable.
    pub n_not_smoothable: usize,
    /// Series flagged constrained.
    pub n_constrained: usize,
    /// Input rows.
    pub n_observations: usize,
    /// Input provenance (tool, file hash, dropped rows, design), when known.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub input: Option<&'a serde_json::Value>,
}

fn fmt(v: f64) -> String {
    if v.is_finite() {
        format!("{v:?}")
    } else {
        String::new()
    }
}

fn writer(dir: &Path, name: &str) -> Result<csv::Writer<BufWriter<File>>> {
    Ok(csv::Writer::from_writer(BufWriter::new(File::create(
        dir.join(name),
    )?)))
}

fn fmt_opt(v: Option<f64>) -> String {
    v.map(fmt).unwrap_or_default()
}

/// Degrees of freedom: `inf` for infinite.
fn fmt_df(v: Option<f64>) -> String {
    match v {
        Some(d) if d.is_infinite() => "inf".into(),
        Some(d) => fmt(d),
        None => String::new(),
    }
}

/// Write the bundle to `dir` (created if needed), with statistics at their
/// defaults ([`StatsOptions::default`], seeded with the run's seed).
pub fn write_bundle(dir: impl AsRef<Path>, ds: &Dataset, res: &SmoothResult) -> Result<()> {
    write_bundle_with_input(dir, ds, res, None)
}

/// `metadata.json` → `statistics`.
#[derive(Debug, Serialize)]
struct StatsMeta<'a> {
    #[serde(flatten)]
    status: &'a StatsStatus,
    kernel: &'static str,
    n_sim: usize,
    seed: u64,
    /// `null` = each series' earliest observed time.
    ref_time: Option<f64>,
    n_design_patterns: usize,
    moderated: serde_json::Value,
    diagnostics: &'a [crate::stats::Diagnostics],
    type_a: [&'static str; 9],
    type_b: [&'static str; 8],
}

#[derive(Debug, Serialize)]
struct Metadata<'a> {
    #[serde(flatten)]
    prov: &'a Provenance<'a>,
    statistics: StatsMeta<'a>,
    entity_kind: EntityKind,
    ref_time: Option<f64>,
    identifiers: crate::identifiers::IdentifierSummary,
    noise_sd: NoiseMeta,
    /// Only under per_series noise (absent = pooled).
    #[serde(skip_serializing_if = "Option::is_none")]
    noise: Option<serde_json::Value>,
}

/// `metadata.json` → `noise_sd`: the used rows whose series was too small to
/// smooth (`series.csv` `not_smoothable = true`). Their `noise_sd` is the
/// pooled value plus `sigma`; no curve of their own informs it.
#[derive(Debug, Serialize)]
struct NoiseMeta {
    n_series_not_smoothed: usize,
    n_rows_not_smoothed: usize,
}

fn noise_meta(ds: &Dataset, res: &SmoothResult) -> NoiseMeta {
    let used: Vec<usize> = ds
        .series()
        .iter()
        .zip(&res.series)
        .filter(|(_, r)| r.not_smoothable)
        .map(|(s, _)| s.times.len())
        .filter(|&n| n > 0)
        .collect();
    NoiseMeta {
        n_series_not_smoothed: used.len(),
        n_rows_not_smoothed: used.iter().sum(),
    }
}

/// As [`write_bundle`], also recording where the data came from under
/// `metadata.json` → `input`. For ingested files this is
/// [`crate::ingest::input_provenance`]: detected tool and variant, file and
/// SHA-256, rows dropped and why, normaliser notes, and the design with its
/// source.
pub fn write_bundle_with_input(
    dir: impl AsRef<Path>,
    ds: &Dataset,
    res: &SmoothResult,
    input: Option<&serde_json::Value>,
) -> Result<()> {
    let opts = StatsOptions {
        seed: res.options.seed,
        ..StatsOptions::default()
    };
    let stats = crate::stats::compute(ds, res, &opts)?;
    write_bundle_with_stats(dir, ds, res, input, &stats)
}

/// As [`write_bundle_with_input`], with statistics already computed by
/// [`crate::stats::compute`] (possibly disabled).
pub fn write_bundle_with_stats(
    dir: impl AsRef<Path>,
    ds: &Dataset,
    res: &SmoothResult,
    input: Option<&serde_json::Value>,
    stats: &Stats,
) -> Result<()> {
    let ids = Identifiers::none(EntityKind::PtmSite);
    write_bundle_with_ids(dir, ds, res, input, stats, &ids)
}

/// As [`write_bundle_with_stats`], with the sites' identifiers and the entity
/// kind (see [`crate::identifiers`]). The other writers know only what a
/// `site_id` that already is a canonical `ptm_id` says.
pub fn write_bundle_with_ids(
    dir: impl AsRef<Path>,
    ds: &Dataset,
    res: &SmoothResult,
    input: Option<&serde_json::Value>,
    stats: &Stats,
    ids: &Identifiers,
) -> Result<()> {
    if ds.meta.time_unit != "min" {
        return Err(crate::error::Error::InvalidInput(format!(
            "a bundle is written in minutes, not {:?}: see `Dataset::into_minutes`",
            ds.meta.time_unit
        )));
    }
    let dir = dir.as_ref();
    std::fs::create_dir_all(dir)?;

    let mut w = writer(dir, "curves.csv")?;
    w.write_record([
        "site_id",
        "condition",
        "time",
        "mean",
        "sd",
        "velocity_mean",
        "velocity_sd",
        "interpolated",
        "extrapolated",
    ])?;
    for s in &res.series {
        let (lo, hi) = s.t_range.unwrap_or((f64::NAN, f64::NAN));
        let tol = 1e-9 * (hi - lo).abs().max(1.0);
        for j in 0..s.time.len() {
            w.write_record([
                s.key.site_id.as_str(),
                &s.key.condition,
                &fmt(s.time[j]),
                &fmt(s.mean[j]),
                &fmt(s.sd[j]),
                &fmt(s.velocity_mean[j]),
                &fmt(s.velocity_sd[j]),
                if s.interpolated[j] { "true" } else { "false" },
                if s.time[j] < lo - tol || s.time[j] > hi + tol {
                    "true"
                } else {
                    "false"
                },
            ])?;
        }
    }
    w.flush()?;

    let mut w = writer(dir, "series.csv")?;
    let header = [
        "site_id",
        "condition",
        "n_rows",
        "n_missing",
        "n_distinct_times",
        "t_first",
        "t_last",
        "not_smoothable",
        "constrained",
        "mean_sd_ratio",
        "baseline",
        "jitter",
        "fit_converged",
        "fit_iterations",
        "fit_grad_norm",
    ];
    // Only under the closed_form scale: each series' own signal variance.
    let closed_form = res.options.scale == ScaleMode::ClosedForm;
    let mut header = header.to_vec();
    if closed_form {
        header.push("signal_var");
    }
    // Only under per_series noise: each series' factor on its noise terms.
    let per_series = res.options.noise == NoiseMode::PerSeries;
    if per_series {
        header.push("noise_factor");
    }
    header.extend(ID_HEADER);
    w.write_record(&header)?;
    for s in &res.series {
        let (a, b) = s.t_range.unwrap_or((f64::NAN, f64::NAN));
        // Status of the (pooled) hyperparameter fit this series was smoothed
        // with; empty if it was not smoothed or no L-BFGS fit was made.
        let fit = res.hyper_fit.as_ref().filter(|_| !s.not_smoothable);
        let (fc, fi, fg) = match fit {
            Some(f) => (
                f.converged.to_string(),
                f.iterations.to_string(),
                fmt(f.grad_norm),
            ),
            None => (String::new(), String::new(), String::new()),
        };
        let mut row = vec![
            s.key.site_id.clone(),
            s.key.condition.clone(),
            s.n_rows.to_string(),
            s.n_missing.to_string(),
            s.n_distinct_times.to_string(),
            fmt(a),
            fmt(b),
            s.not_smoothable.to_string(),
            s.constrained.to_string(),
            fmt(s.mean_sd_ratio),
            fmt(s.baseline),
            fmt(s.jitter),
            fc,
            fi,
            fg,
        ];
        if closed_form {
            row.push(s.signal_var.map(fmt).unwrap_or_default());
        }
        if per_series {
            row.push(s.noise_factor.map(fmt).unwrap_or_default());
        }
        row.extend(id_cells(&ids.identity(&s.key.site_id)));
        w.write_record(&row)?;
    }
    w.flush()?;

    let noise_var = noise_variances(ds, res);
    let mut w = writer(dir, "observations.csv")?;
    let mut header = vec![
        "site_id",
        "condition",
        "replicate",
        "time",
        "value",
        "sigma",
        "used",
        "tech_replicate",
    ];
    header.extend(ID_HEADER);
    header.push("noise_sd");
    w.write_record(&header)?;
    for (i, o) in ds.observations.iter().enumerate() {
        let mut row = vec![
            o.site_id.clone(),
            o.condition.clone(),
            o.replicate.clone(),
            fmt(o.time),
            fmt(o.value),
            o.sigma.map(fmt).unwrap_or_default(),
            o.value.is_finite().to_string(),
            o.tech_replicate.clone().unwrap_or_default(),
        ];
        row.extend(id_cells(&ids.identity(&o.site_id)));
        row.push(
            noise_var[i]
                .map(|v| fmt((v + o.sigma.map_or(0.0, |s| s * s)).sqrt()))
                .unwrap_or_default(),
        );
        w.write_record(&row)?;
    }
    w.flush()?;

    if res.options.keep_covariance {
        let mut w = writer(dir, "covariance.csv")?;
        w.write_record(["site_id", "condition", "time_i", "time_j", "cov"])?;
        for s in &res.series {
            if let Some(c) = &s.covariance {
                for i in 0..s.time.len() {
                    for j in i..s.time.len() {
                        w.write_record([
                            s.key.site_id.as_str(),
                            &s.key.condition,
                            &fmt(s.time[i]),
                            &fmt(s.time[j]),
                            &fmt(c[(i, j)]),
                        ])?;
                    }
                }
            }
        }
        w.flush()?;
    }

    if res.options.n_samples > 0 {
        let mut w = writer(dir, "samples.csv")?;
        w.write_record(["site_id", "condition", "sample", "time", "value"])?;
        for s in &res.series {
            if let Some(samples) = &s.samples {
                for (k, row) in samples.iter().enumerate() {
                    for (j, v) in row.iter().enumerate() {
                        w.write_record([
                            s.key.site_id.as_str(),
                            &s.key.condition,
                            &k.to_string(),
                            &fmt(s.time[j]),
                            &fmt(*v),
                        ])?;
                    }
                }
            }
        }
        w.flush()?;
    }

    if res.options.shapes {
        let mut w = writer(dir, "shapes.csv")?;
        w.write_record([
            "site_id",
            "condition",
            "time",
            "mean",
            "sd",
            "velocity_mean",
            "velocity_sd",
            "w_constant",
            "w_saturating",
            "w_transient",
        ])?;
        for s in &res.series {
            if let Some(p) = &s.shapes {
                for j in 0..s.time.len() {
                    w.write_record([
                        s.key.site_id.as_str(),
                        &s.key.condition,
                        &fmt(s.time[j]),
                        &fmt(p.mean[j]),
                        &fmt(p.sd[j]),
                        &fmt(p.velocity_mean[j]),
                        &fmt(p.velocity_sd[j]),
                        &fmt(p.family_weights[0]),
                        &fmt(p.family_weights[1]),
                        &fmt(p.family_weights[2]),
                    ])?;
                }
            }
        }
        w.flush()?;
    }

    let prov = Provenance {
        package: env!("CARGO_PKG_NAME"),
        version: env!("CARGO_PKG_VERSION"),
        format_version: FORMAT_VERSION,
        dataset: &ds.meta,
        mean_model: res.mean_model,
        kernel: res.hyper.kernel.name(),
        kernel_label: res.hyper.kernel.label(),
        scale: res.options.scale,
        prior: res.hyper_fit.as_ref().map(|f| &f.prior),
        hyper: res.hyper,
        hyper_fit: res.hyper_fit.as_ref(),
        #[cfg(feature = "bayes")]
        bayes_fit: res.bayes_fit.as_ref(),
        grid: &res.grid,
        options: &res.options,
        n_series: res.series.len(),
        n_not_smoothable: res.series.iter().filter(|s| s.not_smoothable).count(),
        n_constrained: res.series.iter().filter(|s| s.constrained).count(),
        n_observations: ds.observations.len(),
        input,
    };
    if stats.is_enabled() {
        write_stats(dir, stats)?;
    }
    let moderated = match &stats.moderated {
        Moderated::NotAvailable => serde_json::json!({ "status": "not_available" }),
        Moderated::Estimated(p) => serde_json::json!({
            "status": "estimated",
            "d0": if p.d0.is_infinite() { serde_json::json!("inf") } else { serde_json::json!(p.d0) },
            "s0_sq": p.s0_sq,
            "n_series_used": p.n_used,
            "n_series_zero_variance": p.n_zero_var,
        }),
    };
    let site_ids = ds.observations.iter().map(|o| o.site_id.as_str()).collect();
    let meta = Metadata {
        prov: &prov,
        entity_kind: ids.entity_kind(),
        ref_time: stats.options.ref_time,
        identifiers: ids.summary(&site_ids),
        noise_sd: noise_meta(ds, res),
        noise: (res.options.noise == NoiseMode::PerSeries)
            .then(|| serde_json::json!({ "mode": "per_series", "prior": res.noise_prior })),
        statistics: StatsMeta {
            status: &stats.status,
            kernel: stats.kernel.name(),
            n_sim: stats.options.n_sim,
            seed: stats.options.seed,
            ref_time: stats.options.ref_time,
            n_design_patterns: stats.n_patterns,
            moderated,
            diagnostics: &stats.diagnostics,
            type_a: [
                "llr", "p_llr", "q_llr", "mod_f", "p_mod_f", "q_mod_f", "mod_t", "p_mod_t",
                "q_mod_t",
            ],
            type_b: [
                "contrast_mean",
                "contrast_sd",
                "p_gt0",
                "p_lt0",
                "lo95",
                "hi95",
                "bfdr",
                "p_velocity_gt0",
            ],
        },
    };
    serde_json::to_writer_pretty(
        BufWriter::new(File::create(dir.join("metadata.json"))?),
        &meta,
    )?;
    Ok(())
}

const ID_HEADER: [&str; 6] = crate::identifiers::ID_COLUMNS;

fn id_cells(id: &Identity) -> [String; 6] {
    let text = |v: &Option<String>| v.clone().unwrap_or_default();
    [
        text(&id.ptm_id),
        text(&id.protein),
        text(&id.gene),
        id.residue.map(String::from).unwrap_or_default(),
        id.position.map(|p| p.to_string()).unwrap_or_default(),
        text(&id.ptm),
    ]
}

/// Per observation, the variance its value carried in the fit apart from its
/// own `sigma`: fitted noise plus the replicate components of its series.
/// A series too small to smooth gets the same pooled terms. `None` for unused
/// rows. In hierarchical mode the noise variance is the mean over the
/// posterior draws.
fn noise_variances(ds: &Dataset, res: &SmoothResult) -> Vec<Option<f64>> {
    let mut out = vec![None; ds.observations.len()];
    #[allow(unused_mut)]
    let mut pooled = res.hyper.noise_var;
    #[cfg(feature = "bayes")]
    if let Some(f) = &res.bayes_fit {
        // the noise variance is one parameter of the model, shared by all series
        let draws = &f.draws;
        pooled = draws.iter().map(|d| d[0].noise_var).sum::<f64>() / draws.len() as f64;
    }
    for (series, r) in ds.series().iter().zip(&res.series) {
        let rep = res.replicate_noise;
        let bio = if series.data.bio.is_empty() {
            0.0
        } else {
            rep.bio_var
        };
        let tech = if series.data.tech.is_empty() {
            0.0
        } else {
            rep.tech_var
        };
        // closed_form scales every noise term with the series' signal variance
        let scale = r.signal_var.map_or(1.0, |s2| s2 / res.hyper.signal_var);
        // per_series noise scales every noise term with the series' factor
        let scale = scale * r.noise_factor.unwrap_or(1.0);
        for &i in &series.rows {
            if ds.observations[i].value.is_finite() {
                out[i] = Some((pooled + bio + tech) * scale);
            }
        }
    }
    out
}

fn write_stats(dir: &Path, st: &Stats) -> Result<()> {
    let mut w = writer(dir, "stats.csv")?;
    w.write_record([
        "site_id",
        "condition",
        "n_obs",
        "n_distinct_times",
        "d_resid",
        "s2_resid",
        "low_power",
        "llr",
        "p_llr",
        "q_llr",
        "mod_f",
        "mod_f_df1",
        "mod_f_df2",
        "p_mod_f",
        "q_mod_f",
    ])?;
    for s in &st.series {
        w.write_record([
            s.key.site_id.as_str(),
            &s.key.condition,
            &s.n_obs.to_string(),
            &s.n_distinct_times.to_string(),
            &s.d_resid.to_string(),
            &fmt_opt(s.s2_resid),
            if s.low_power { "true" } else { "false" },
            &fmt_opt(s.llr),
            &fmt_opt(s.p_llr),
            &fmt_opt(s.q_llr),
            &fmt_opt(s.mod_f),
            &fmt_df(s.mod_f_df.map(|d| d.0)),
            &fmt_df(s.mod_f_df.map(|d| d.1)),
            &fmt_opt(s.p_mod_f),
            &fmt_opt(s.q_mod_f),
        ])?;
    }
    w.flush()?;

    let mut w = writer(dir, "contrasts.csv")?;
    w.write_record([
        "site_id",
        "condition",
        "time",
        "ref_time",
        "is_ref",
        "contrast_mean",
        "contrast_sd",
        "p_gt0",
        "p_lt0",
        "lo95",
        "hi95",
        "bfdr",
        "p_velocity_gt0",
        "mod_t",
        "mod_t_df",
        "p_mod_t",
        "q_mod_t",
    ])?;
    for c in &st.contrasts {
        let key = &st.series[c.series].key;
        w.write_record([
            key.site_id.as_str(),
            &key.condition,
            &fmt(c.time),
            &fmt(c.ref_time),
            if c.is_ref { "true" } else { "false" },
            &fmt_opt(c.mean),
            &fmt_opt(c.sd),
            &fmt_opt(c.p_gt0),
            &fmt_opt(c.p_lt0),
            &fmt_opt(c.lo95),
            &fmt_opt(c.hi95),
            &fmt_opt(c.bfdr),
            &fmt(c.p_velocity_gt0),
            &fmt_opt(c.mod_t),
            &fmt_df(c.mod_t_df),
            &fmt_opt(c.p_mod_t),
            &fmt_opt(c.q_mod_t),
        ])?;
    }
    w.flush()?;
    Ok(())
}
