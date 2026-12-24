//! The steps of `ptmcurve inspect`, `convert`, `entities` and `smooth`, as
//! one library call each.
//!
//! The `ptmcurve` binary and the Python package (`ptmcurve-py`) both call
//! these functions, so the two cannot drift apart. Each function runs the
//! same sequence of library calls the command does: read the input (a tool
//! export or a plain long table), resolve the design, build the dataset and
//! identifiers, smooth, compute the statistics, write the bundle and, with
//! feature `plot`, draw it. Logging goes through `tracing` with the target
//! `ptmcurve`, as the binary's own lines do.
//!
//! Errors are [`PipelineError`]: either a library [`Error`](crate::Error) or
//! a message about the request itself (for example a plain long table with
//! no value type). The messages name the command-line options, as the
//! binary always did.
//!
//! ```no_run
//! use ptmcurve::pipeline::{self, SmoothRequest};
//!
//! # fn main() -> Result<(), ptmcurve::pipeline::PipelineError> {
//! let mut req = SmoothRequest::new("sites.csv", "bundle");
//! req.value_type = Some(ptmcurve::data::ValueType::Log2Intensity);
//! req.time_unit = Some("min".into());
//! pipeline::smooth(&req, &pipeline::Quiet)?;
//! # Ok(()) }
//! ```

use std::path::{Path, PathBuf};

use crate::data::{Dataset, DatasetMeta, ValueType, Warp};
use crate::gp::{Hyper, MeanModel};
use crate::identifiers::{EntityKind, Identifiers};
use crate::kernel::KernelKind;
use crate::progress::{Progress, ProgressUpdate};
use crate::smooth::{HyperMode, NoiseMode, ScaleMode, SmoothOptions, smooth_with_progress};
use crate::stats::{StatsOptions, StatsStatus};
use crate::{design, ingest};

/// Error of a pipeline step.
#[derive(Debug, thiserror::Error)]
pub enum PipelineError {
    /// An error of the library.
    #[error(transparent)]
    Ptmcurve(#[from] crate::Error),
    /// The request does not fit the input (the message names the
    /// command-line option).
    #[error("{0}")]
    Request(String),
}

impl From<std::io::Error> for PipelineError {
    fn from(e: std::io::Error) -> Self {
        Self::Ptmcurve(e.into())
    }
}

impl From<serde_json::Error> for PipelineError {
    fn from(e: serde_json::Error) -> Self {
        Self::Ptmcurve(e.into())
    }
}

fn request(msg: impl Into<String>) -> PipelineError {
    PipelineError::Request(msg.into())
}

/// Result of a pipeline step.
pub type Result<T> = std::result::Result<T, PipelineError>;

/// A step without a unit count that is running (reading the input, the
/// statistics, drawing). The step ends when the value is dropped.
#[derive(Default)]
pub struct Step(Option<Box<dyn FnOnce()>>);

impl Step {
    /// A step that runs `end` when it finishes.
    pub fn new(end: impl FnOnce() + 'static) -> Self {
        Self(Some(Box::new(end)))
    }
}

impl Drop for Step {
    fn drop(&mut self) {
        if let Some(end) = self.0.take() {
            end();
        }
    }
}

/// What a caller sees of a running step: [`Progress`] reports during the
/// smoothing, plus optional hooks for the steps without a count. The
/// defaults do nothing.
pub trait Observer: Progress {
    /// A step without a unit count begins: `"reading <file>"`,
    /// `"statistics"` or `"drawing figures"`.
    fn step(&self, _what: &str) -> Step {
        Step::default()
    }
    /// The smoothing has finished (before the statistics).
    fn smoothed(&self) {}
}

/// Shows nothing.
#[derive(Debug, Clone, Copy, Default)]
pub struct Quiet;

impl Progress for Quiet {
    fn update(&self, _: &ProgressUpdate) {}
}

impl Observer for Quiet {}

/// Is `path` a plain long table (`site_id, condition, replicate, time,
/// value`) rather than a tool export?
pub fn is_plain_long_table(path: &Path) -> Result<bool> {
    let t = ingest::read_raw(path)?;
    Ok(["site_id", "condition", "replicate", "time", "value"]
        .iter()
        .all(|c| t.has(c)))
}

/// The single value of a long table's `column`, if it has one.
pub fn declared(path: &Path, column: &str) -> Result<Option<String>> {
    let t = ingest::read_raw(path)?;
    let Some(c) = t.col(column) else {
        return Ok(None);
    };
    let mut values = t.rows.iter().map(|r| r[c].trim());
    let first = values.next().unwrap_or("");
    if first.is_empty() || values.any(|v| v != first) {
        return Err(request(format!(
            "column {column:?} must hold one non-empty value"
        )));
    }
    Ok(Some(first.to_string()))
}

/// `ptmcurve inspect`: the detected tool and version, sites and samples,
/// dropped rows and the design (or the error resolving it), as JSON.
pub fn inspect(file: &Path, design_path: Option<&Path>) -> Result<serde_json::Value> {
    let ing = ingest::read(file)?;
    let design = design::resolve(&ing.samples, file, design_path);
    let n_missing = ing.rows.iter().filter(|r| r.value.is_nan()).count();
    Ok(serde_json::json!({
        "detected": ing.source,
        "value_type": ing.value_type,
        "n_sites": ing.n_sites,
        "n_samples": ing.samples.len(),
        "samples": ing.samples,
        "n_values": ing.rows.len(),
        "n_missing_values": n_missing,
        "rows_dropped": ing.dropped,
        "notes": ing.notes,
        "design": match &design {
            Ok(d) => serde_json::to_value(d)?,
            Err(e) => serde_json::json!({ "error": e.to_string() }),
        },
    }))
}

/// `ptmcurve convert`: writes the canonical long table to `out` and the
/// ingest record to `<out>.provenance.json`; returns what was read and the
/// provenance path.
pub fn convert(file: &Path, out: &Path, obs: &dyn Observer) -> Result<(ingest::Ingested, PathBuf)> {
    let step = obs.step(&format!("reading {}", file.display()));
    let ing = ingest::read(file)?;
    drop(step);
    ingest::write_canonical(out, &ing)?;
    let mut p = out.to_path_buf().into_os_string();
    p.push(".provenance.json");
    serde_json::to_writer_pretty(std::fs::File::create(&p)?, &ing)?;
    tracing::info!(
        target: "ptmcurve",
        tool = ing.source.tool,
        sites = ing.n_sites,
        samples = ing.samples.len(),
        "wrote {}",
        out.display()
    );
    Ok((ing, PathBuf::from(p)))
}

/// `ptmcurve entities`: writes the entity table of `input` (one row per
/// site) to `out`; returns the number of rows the table was built from.
pub fn entities(input: &Path, entity_kind: EntityKind, out: &Path) -> Result<usize> {
    let min = crate::identifiers::DEFAULT_MIN_LOCALIZATION;
    let (ids, sites): (Identifiers, Vec<String>) = if is_plain_long_table(input)? {
        let t = ingest::read_raw(input)?;
        let c = t
            .col("site_id")
            .ok_or_else(|| request("no site_id column"))?;
        (
            Identifiers::from_long_table(input, entity_kind, min)?,
            t.rows.iter().map(|r| r[c].trim().to_string()).collect(),
        )
    } else {
        let ing = ingest::read(input)?;
        (
            Identifiers::from_ingested(&ing, entity_kind, min)?,
            ing.rows.iter().map(|r| r.site_id.clone()).collect(),
        )
    };
    let sites = sites.iter().map(String::as_str).collect();
    ids.write_entities(out, &sites)?;
    tracing::info!(target: "ptmcurve", sites = sites.len(), "wrote {}", out.display());
    Ok(sites.len())
}

/// NUTS settings of the hierarchical mode (`--num-tune` and so on).
#[derive(Debug, Clone, Copy)]
pub struct NutsSettings {
    /// Warm-up iterations per chain.
    pub num_tune: u64,
    /// Draws per chain.
    pub num_draws: u64,
    /// Chains.
    pub num_chains: u64,
    /// Largest tree depth.
    pub max_tree_depth: u64,
    /// Posterior draws kept for curve averaging.
    pub keep_draws: usize,
}

impl Default for NutsSettings {
    fn default() -> Self {
        Self {
            num_tune: 500,
            num_draws: 500,
            num_chains: 4,
            max_tree_depth: 8,
            keep_draws: 100,
        }
    }
}

/// Every option of `ptmcurve smooth`. [`SmoothRequest::new`] gives the
/// command's defaults.
#[derive(Debug, Clone)]
pub struct SmoothRequest {
    /// Tool export or plain long table.
    pub input: PathBuf,
    /// Output bundle directory.
    pub out: PathBuf,
    /// Design file (`--design`); tool exports only.
    pub design: Option<PathBuf>,
    /// What `site_id` names.
    pub entity_kind: EntityKind,
    /// Canonical ids (`--id-map`).
    pub id_map: Option<PathBuf>,
    /// Lowest localisation probability for a site to get a `ptm_id`.
    pub min_localization_prob: f64,
    /// Value type of a plain long table (else from its `value_type` column).
    pub value_type: Option<ValueType>,
    /// Time unit of a plain long table (else from its `time_unit` column).
    pub time_unit: Option<String>,
    /// Dataset identifier recorded in the provenance.
    pub dataset_id: String,
    /// `u = ln(t + offset)` before the GP.
    pub log_warp_offset: Option<f64>,
    /// Override of the mean model implied by the value type.
    pub mean_model: Option<MeanModel>,
    /// Grid times in minutes.
    pub grid: Option<Vec<f64>>,
    /// Report grid points outside each series' observed range.
    pub extrapolate: bool,
    /// Posterior curve samples per series.
    pub samples: usize,
    /// Write the full posterior covariance of each curve.
    pub covariance: bool,
    /// Fit parametric shape families.
    pub shapes: bool,
    /// RNG seed.
    pub seed: u64,
    /// Skip the statistics.
    pub no_stats: bool,
    /// Reference time (minutes) of the contrasts.
    pub ref_time: Option<f64>,
    /// Null simulations per design pattern.
    pub stats_nsim: usize,
    /// Kernel.
    pub kernel: KernelKind,
    /// Per-series scale.
    pub scale: ScaleMode,
    /// Noise model: pooled (default) or per series, shrunk to the pooled one.
    pub noise: NoiseMode,
    /// Fixed hyperparameters `[length_scale, signal_var, noise_var]`.
    pub fixed_hyper: Option<[f64; 3]>,
    /// Full-Bayes hierarchical mode (feature `bayes`).
    pub hierarchical: bool,
    /// NUTS settings of the hierarchical mode.
    pub nuts: NutsSettings,
    /// Draw `figures/` into the bundle (feature `plot`; ignored for a
    /// hierarchical bundle).
    pub figures: bool,
}

impl SmoothRequest {
    /// `ptmcurve smooth --input INPUT --out OUT` with every other option at
    /// its default (figures on when the crate has feature `plot`).
    pub fn new(input: impl Into<PathBuf>, out: impl Into<PathBuf>) -> Self {
        Self {
            input: input.into(),
            out: out.into(),
            design: None,
            entity_kind: EntityKind::default(),
            id_map: None,
            min_localization_prob: crate::identifiers::DEFAULT_MIN_LOCALIZATION,
            value_type: None,
            time_unit: None,
            dataset_id: "unnamed".into(),
            log_warp_offset: None,
            mean_model: None,
            grid: None,
            extrapolate: false,
            samples: 0,
            covariance: false,
            shapes: false,
            seed: 0,
            no_stats: false,
            ref_time: None,
            stats_nsim: crate::stats::DEFAULT_N_SIM,
            kernel: KernelKind::default(),
            scale: ScaleMode::Ml,
            noise: NoiseMode::Pooled,
            fixed_hyper: None,
            hierarchical: false,
            nuts: NutsSettings::default(),
            figures: cfg!(feature = "plot"),
        }
    }
}

#[cfg(feature = "bayes")]
fn hierarchical_mode(n: &NutsSettings, seed: u64) -> Result<HyperMode> {
    Ok(HyperMode::Hierarchical(crate::bayes::BayesOptions {
        num_tune: n.num_tune,
        num_draws: n.num_draws,
        num_chains: n.num_chains,
        maxdepth: n.max_tree_depth,
        keep_draws: n.keep_draws,
        seed,
    }))
}

#[cfg(not(feature = "bayes"))]
fn hierarchical_mode(_: &NutsSettings, _: u64) -> Result<HyperMode> {
    Err(request(
        "--hierarchical needs ptmcurve built with the `bayes` feature",
    ))
}

/// The dataset, input provenance and identifiers of a smoothing request
/// (the reading half of [`smooth`]).
pub fn load(
    req: &SmoothRequest,
    obs: &dyn Observer,
) -> Result<(Dataset, serde_json::Value, Identifiers)> {
    let input = &req.input;
    let warp = req
        .log_warp_offset
        .map_or(Warp::Identity, |offset| Warp::Log { offset });
    let (ds, prov, mut ids) = if is_plain_long_table(input)? {
        let value_type = match req.value_type {
            Some(vt) => vt,
            None => {
                let name = declared(input, "value_type")?.ok_or_else(|| {
                    request("a plain long table needs --value-type or a value_type column")
                })?;
                serde_json::from_value(serde_json::Value::from(name.clone()))
                    .map_err(|_| request(format!("unknown value_type {name:?}")))?
            }
        };
        let time_unit = match &req.time_unit {
            Some(u) => u.clone(),
            None => declared(input, "time_unit")?.ok_or_else(|| {
                request("a plain long table needs --time-unit or a time_unit column")
            })?,
        };
        let meta = DatasetMeta {
            dataset_id: req.dataset_id.clone(),
            time_unit,
            value_type,
            warp,
        };
        let mut prov = serde_json::json!({
            "source": { "tool": "long table", "file": input.display().to_string(),
                        "sha256": ingest::sha256_file(input)? },
        });
        // the table is read in its own unit (a time_unit column must agree
        // with it), then converted
        if meta.time_unit != "min" {
            prov["source"]["time_unit"] = serde_json::Value::from(meta.time_unit.as_str());
        }
        let ds = Dataset::read_table(input, meta)?.into_minutes()?;
        let ids = Identifiers::from_long_table(input, req.entity_kind, req.min_localization_prob)?;
        (ds, prov, ids)
    } else {
        if req.value_type.is_some() || req.time_unit.is_some() {
            return Err(request(
                "--value-type/--time-unit apply only to a plain long table; for tool output they come from the file and the design",
            ));
        }
        let step = obs.step(&format!("reading {}", input.display()));
        let ing = ingest::read(input)?;
        drop(step);
        let d = design::resolve(&ing.samples, input, req.design.as_deref())?;
        tracing::info!(target: "ptmcurve", tool = ing.source.tool, variant = ing.source.variant, design = ?d.source, "ingested");
        (
            ingest::to_dataset(&ing, &d, &req.dataset_id, warp)?,
            ingest::input_provenance(&ing, &d),
            Identifiers::from_ingested(&ing, req.entity_kind, req.min_localization_prob)?,
        )
    };
    if let Some(map) = &req.id_map {
        let sites = ds.observations.iter().map(|o| o.site_id.as_str()).collect();
        ids.apply_id_map(map, &sites)?;
    }
    Ok((ds, prov, ids))
}

/// The smoothing options of a request.
pub fn smooth_options(req: &SmoothRequest) -> Result<SmoothOptions> {
    Ok(SmoothOptions {
        grid: req.grid.clone(),
        extrapolate: req.extrapolate,
        mean_model: req.mean_model,
        hyper: match (req.fixed_hyper, req.hierarchical) {
            (Some(v), _) => HyperMode::Fixed(Hyper {
                length_scale: v[0],
                signal_var: v[1],
                noise_var: v[2],
                kernel: req.kernel,
            }),
            (None, true) => hierarchical_mode(&req.nuts, req.seed)?,
            (None, false) => HyperMode::default(),
        },
        n_samples: req.samples,
        keep_covariance: req.covariance,
        seed: req.seed,
        shapes: req.shapes,
        kernel: req.kernel,
        scale: req.scale,
        noise: req.noise,
        ..Default::default()
    })
}

/// `ptmcurve smooth`: reads the input, smooths, computes the statistics,
/// writes the bundle to `req.out` and, if `req.figures`, draws it.
pub fn smooth(req: &SmoothRequest, obs: &dyn Observer) -> Result<()> {
    let (ds, input_prov, ids) = load(req, obs)?;
    let opts = smooth_options(req)?;
    let res = smooth_with_progress(&ds, &opts, obs)?;
    obs.smoothed();
    let stats_opts = if req.no_stats {
        StatsOptions {
            ref_time: req.ref_time,
            ..StatsOptions::disabled()
        }
    } else {
        StatsOptions {
            enabled: true,
            n_sim: req.stats_nsim,
            seed: req.seed,
            ref_time: req.ref_time,
        }
    };
    let step = (!req.no_stats).then(|| obs.step("statistics"));
    let stats = crate::stats::compute(&ds, &res, &stats_opts)?;
    drop(step);
    match &stats.status {
        StatsStatus::Enabled => tracing::info!(
            target: "ptmcurve",
            patterns = stats.n_patterns,
            seconds = stats.runtime_s,
            "statistics"
        ),
        StatsStatus::Disabled { reason } => {
            tracing::info!(target: "ptmcurve", "statistics off: {reason}")
        }
    }
    for d in &stats.diagnostics {
        if let Some(w) = &d.warning {
            tracing::warn!(target: "ptmcurve", test = d.test, condition = d.condition, "{w}");
        }
    }
    crate::bundle::write_bundle_with_ids(&req.out, &ds, &res, Some(&input_prov), &stats, &ids)?;
    tracing::info!(
        target: "ptmcurve",
        series = res.series.len(),
        not_smoothable = res.series.iter().filter(|s| s.not_smoothable).count(),
        constrained = res.series.iter().filter(|s| s.constrained).count(),
        hyper = ?res.hyper,
        "wrote bundle to {}",
        req.out.display()
    );
    if req.hierarchical && req.figures {
        tracing::info!(target: "ptmcurve", "no figures for a hierarchical bundle");
    } else if req.figures {
        figures(req, obs)?;
    }
    Ok(())
}

#[cfg(feature = "plot")]
fn figures(req: &SmoothRequest, obs: &dyn Observer) -> Result<()> {
    draw(&req.out, None, &crate::plot::PlotOptions::default(), obs)?;
    Ok(())
}

#[cfg(not(feature = "plot"))]
fn figures(_: &SmoothRequest, _: &dyn Observer) -> Result<()> {
    Err(request(
        "figures need ptmcurve built with the `plot` feature (or --no-plot)",
    ))
}

/// `ptmcurve plot`: draws `bundle` to `out` (default
/// `<bundle>/figures/curves`) and logs what was written.
#[cfg(feature = "plot")]
pub fn draw(
    bundle: &Path,
    out: Option<&Path>,
    opts: &crate::plot::PlotOptions,
    obs: &dyn Observer,
) -> Result<crate::plot::PlotReport> {
    let stem = out.map_or_else(|| bundle.join("figures").join("curves"), Path::to_path_buf);
    let step = obs.step("drawing figures");
    let r = crate::plot::plot_bundle(bundle, &stem, opts);
    drop(step);
    let r = r?;
    if opts.sites.is_empty() {
        tracing::info!(
            target: "ptmcurve",
            eligible = r.eligible,
            drawn = r.sites.len(),
            "ranked sites by {:?}",
            opts.rank
        );
    }
    tracing::info!(
        target: "ptmcurve",
        max_difference = format!("{:.2e}", r.max_difference),
        "wrote {}, {} and {}",
        r.svg.display(),
        r.pdf.display(),
        r.html.display()
    );
    Ok(r)
}
