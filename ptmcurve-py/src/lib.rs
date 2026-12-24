//! The compiled half of the `ptmcurve` Python package (`ptmcurve._ptmcurve`).
//!
//! This layer is thin on purpose. `convert`, `entities` and `smooth` call the core crate's functions in the order
//! the `ptmcurve` binary calls them (`src/bin/ptmcurve/main.rs`, `run_cmd`), with the binary's defaults, and log the
//! same lines. The core crate does not change; the parity tests (`ptmcurve-py/tests/test_parity.py`) run the binary
//! and these functions on the same invented input and compare every file they write.
//!
//! Logging: the core and this layer log through `tracing`, as the binary does. A process-wide subscriber, formatted
//! like the binary's lines without time, level and target, hands each line to the Python logger `ptmcurve` at the
//! matching level. `RUST_LOG` still sets the filter (default `info`, as for the binary).

use ptmcurve::data::{Dataset, DatasetMeta, ValueType, Warp};
use ptmcurve::gp::{Hyper, MeanModel};
use ptmcurve::identifiers::{EntityKind, Identifiers};
use ptmcurve::kernel::KernelKind;
use ptmcurve::progress::{Progress, ProgressUpdate, Stage};
use ptmcurve::smooth::{HyperMode, ScaleMode, SmoothOptions, smooth_with_progress};
use ptmcurve::{design, ingest};
use pyo3::create_exception;
use pyo3::exceptions::{PyException, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::{Duration, Instant};

create_exception!(
    ptmcurve,
    PtmcurveError,
    PyException,
    "An error ptmcurve reports; the message is the one the command line prints after `error: `."
);

type BoxResult<T> = Result<T, Box<dyn std::error::Error>>;

// ---------------------------------------------------------------------------------------------------------------
// Logging into Python's `logging`
// ---------------------------------------------------------------------------------------------------------------

/// One formatted log line, sent to the Python logger `ptmcurve` when the formatter drops it.
struct PyLogLine {
    level: tracing::Level,
    buf: Vec<u8>,
}

impl std::io::Write for PyLogLine {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.buf.extend_from_slice(b);
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

impl Drop for PyLogLine {
    fn drop(&mut self) {
        let text = String::from_utf8_lossy(&self.buf);
        let text = text.trim_end_matches(['\n', '\r']);
        if text.is_empty() {
            return;
        }
        let level: u8 = match self.level {
            tracing::Level::ERROR => 40,
            tracing::Level::WARN => 30,
            tracing::Level::INFO => 20,
            tracing::Level::DEBUG => 10,
            tracing::Level::TRACE => 5,
        };
        // A logging failure must not break the run.
        let _ = Python::attach(|py| -> PyResult<()> {
            py.import("logging")?
                .call_method1("getLogger", ("ptmcurve",))?
                .call_method1("log", (level, text))?;
            Ok(())
        });
    }
}

struct PyLogMaker;

impl<'a> tracing_subscriber::fmt::MakeWriter<'a> for PyLogMaker {
    type Writer = PyLogLine;
    fn make_writer(&'a self) -> PyLogLine {
        PyLogLine {
            level: tracing::Level::INFO,
            buf: Vec::new(),
        }
    }
    fn make_writer_for(&'a self, meta: &tracing::Metadata<'_>) -> PyLogLine {
        PyLogLine {
            level: *meta.level(),
            buf: Vec::new(),
        }
    }
}

fn init_logging() {
    // Fails only if a subscriber is set already (a second import); then that one stays.
    let _ = tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::try_from_default_env().unwrap_or_else(|_| "info".into()),
        )
        .with_writer(PyLogMaker)
        .with_ansi(false)
        .without_time()
        .with_level(false)
        .with_target(false)
        .try_init();
}

// ---------------------------------------------------------------------------------------------------------------
// Progress into a Python callable
// ---------------------------------------------------------------------------------------------------------------

/// Calls a Python callable with `{stage, done, total, non_converged}`: on the first report of a stage, on its last
/// (`done == total`) and otherwise at most every 100 ms. An exception the callable raises is kept and raised when the
/// run has finished (the core has no way to stop a run).
struct PyProgress {
    callback: Option<Py<PyAny>>,
    last: Mutex<(Option<Stage>, Instant)>,
    error: Mutex<Option<PyErr>>,
}

impl PyProgress {
    fn new(callback: Option<Py<PyAny>>) -> Self {
        PyProgress {
            callback,
            last: Mutex::new((None, Instant::now())),
            error: Mutex::new(None),
        }
    }

    fn take_error(&self) -> Option<PyErr> {
        self.error.lock().ok().and_then(|mut e| e.take())
    }
}

impl Progress for PyProgress {
    fn update(&self, u: &ProgressUpdate) {
        let Some(cb) = &self.callback else { return };
        if self.error.lock().map(|e| e.is_some()).unwrap_or(true) {
            return;
        }
        let Ok(mut last) = self.last.lock() else {
            return;
        };
        let first = last.0 != Some(u.stage);
        let done = u.total == Some(u.done);
        if !(first || done || last.1.elapsed() >= Duration::from_millis(100)) {
            return;
        }
        *last = (Some(u.stage), Instant::now());
        let stage = serde_json::to_value(u.stage)
            .ok()
            .and_then(|v| v.as_str().map(str::to_owned))
            .unwrap_or_default();
        let r = Python::attach(|py| -> PyResult<()> {
            let d = PyDict::new(py);
            d.set_item("stage", stage)?;
            d.set_item("done", u.done)?;
            d.set_item("total", u.total)?;
            d.set_item("non_converged", u.non_converged)?;
            cb.call1(py, (d,))?;
            Ok(())
        });
        if let Err(e) = r
            && let Ok(mut slot) = self.error.lock()
        {
            slot.get_or_insert(e);
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Running the core with the GIL released
// ---------------------------------------------------------------------------------------------------------------

/// Runs `f` without the GIL; an error becomes a `PtmcurveError` with the message the binary prints, a panic one
/// that says it is a bug.
fn run<T: Send>(py: Python<'_>, f: impl FnOnce() -> BoxResult<T> + Send) -> PyResult<T> {
    let r: Result<T, String> = py.detach(|| match catch_unwind(AssertUnwindSafe(f)) {
        Ok(Ok(v)) => Ok(v),
        Ok(Err(e)) => Err(e.to_string()),
        Err(p) => {
            let what = p
                .downcast_ref::<&str>()
                .map(|s| (*s).to_owned())
                .or_else(|| p.downcast_ref::<String>().cloned())
                .unwrap_or_else(|| "unknown".into());
            Err(format!(
                "internal error (a bug in ptmcurve, please report it): {what}"
            ))
        }
    });
    r.map_err(PtmcurveError::new_err)
}

// The two helpers below are the binary's (`is_plain_long_table`, `declared`): the binary keeps them private.

fn is_plain_long_table(path: &Path) -> BoxResult<bool> {
    let t = ingest::read_raw(path)?;
    Ok(["site_id", "condition", "replicate", "time", "value"]
        .iter()
        .all(|c| t.has(c)))
}

/// The single value of a long table's `column`, if it has one.
fn declared(path: &Path, column: &str) -> BoxResult<Option<String>> {
    let t = ingest::read_raw(path)?;
    let Some(c) = t.col(column) else {
        return Ok(None);
    };
    let mut values = t.rows.iter().map(|r| r[c].trim());
    let first = values.next().unwrap_or("");
    if first.is_empty() || values.any(|v| v != first) {
        return Err(format!("column {column:?} must hold one non-empty value").into());
    }
    Ok(Some(first.to_string()))
}

fn value_err(msg: String) -> PyErr {
    PyValueError::new_err(msg)
}

/// The binary's `--value-type` values (clap spells them with hyphens); underscores are accepted too.
fn parse_value_type(s: &str) -> PyResult<ValueType> {
    match s.replace('_', "-").as_str() {
        "log2-intensity" => Ok(ValueType::Log2Intensity),
        "log2-ratio" => Ok(ValueType::Log2Ratio),
        "log2-fc" => Ok(ValueType::Log2Fc),
        _ => Err(value_err(format!(
            "invalid value_type {s:?} (possible values: log2-intensity, log2-ratio, log2-fc)"
        ))),
    }
}

fn parse_entity_kind(s: &str) -> PyResult<EntityKind> {
    s.parse::<EntityKind>()
        .map_err(|e| value_err(e.to_string()))
}

// ---------------------------------------------------------------------------------------------------------------
// The commands
// ---------------------------------------------------------------------------------------------------------------

/// `ptmcurve convert FILE --out OUT`. With `design`, the design is resolved as `ptmcurve inspect --design` does and
/// returned in the report; the files written are the same. Returns the report as JSON text.
#[pyfunction]
#[pyo3(signature = (file, out, design=None))]
fn run_convert(
    py: Python<'_>,
    file: PathBuf,
    out: PathBuf,
    design: Option<PathBuf>,
) -> PyResult<String> {
    run(py, move || {
        let ing = ingest::read(&file)?;
        ingest::write_canonical(&out, &ing)?;
        let mut p = out.clone().into_os_string();
        p.push(".provenance.json");
        serde_json::to_writer_pretty(std::fs::File::create(&p)?, &ing)?;
        tracing::info!(
            tool = ing.source.tool,
            sites = ing.n_sites,
            samples = ing.samples.len(),
            "wrote {}",
            out.display()
        );
        let design = match &design {
            Some(d) => serde_json::to_value(design::resolve(&ing.samples, &file, Some(d))?)?,
            None => serde_json::Value::Null,
        };
        let report = serde_json::json!({
            "path": out.display().to_string(),
            "provenance": PathBuf::from(p).display().to_string(),
            "detected": ing.source,
            "value_type": ing.value_type,
            "n_sites": ing.n_sites,
            "n_samples": ing.samples.len(),
            "samples": ing.samples,
            "rows_dropped": ing.dropped,
            "notes": ing.notes,
            "design": design,
        });
        Ok(serde_json::to_string(&report)?)
    })
}

/// `ptmcurve entities --input INPUT --out OUT [--entity-kind K]`. Returns the number of sites logged.
#[pyfunction]
#[pyo3(signature = (input, out, entity_kind="ptm_site"))]
fn run_entities(
    py: Python<'_>,
    input: PathBuf,
    out: PathBuf,
    entity_kind: &str,
) -> PyResult<usize> {
    let entity_kind = parse_entity_kind(entity_kind)?;
    run(py, move || {
        let min = ptmcurve::identifiers::DEFAULT_MIN_LOCALIZATION;
        let (ids, sites): (Identifiers, Vec<String>) = if is_plain_long_table(&input)? {
            let t = ingest::read_raw(&input)?;
            let c = t.col("site_id").ok_or("no site_id column")?;
            (
                Identifiers::from_long_table(&input, entity_kind, min)?,
                t.rows.iter().map(|r| r[c].trim().to_string()).collect(),
            )
        } else {
            let ing = ingest::read(&input)?;
            (
                Identifiers::from_ingested(&ing, entity_kind, min)?,
                ing.rows.iter().map(|r| r.site_id.clone()).collect(),
            )
        };
        let sites = sites.iter().map(String::as_str).collect();
        ids.write_entities(&out, &sites)?;
        tracing::info!(sites = sites.len(), "wrote {}", out.display());
        Ok(sites.len())
    })
}

#[cfg(feature = "bayes")]
fn hierarchical_mode(
    (num_tune, num_draws, num_chains): (u64, u64, u64),
    maxdepth: u64,
    keep_draws: usize,
    seed: u64,
) -> BoxResult<HyperMode> {
    Ok(HyperMode::Hierarchical(ptmcurve::bayes::BayesOptions {
        num_tune,
        num_draws,
        num_chains,
        maxdepth,
        keep_draws,
        seed,
    }))
}

#[cfg(not(feature = "bayes"))]
fn hierarchical_mode(_: (u64, u64, u64), _: u64, _: usize, _: u64) -> BoxResult<HyperMode> {
    Err("--hierarchical needs ptmcurve built with the `bayes` feature".into())
}

/// `ptmcurve smooth --input INPUT --out OUT ...`, every option with the binary's default.
#[pyfunction]
#[pyo3(signature = (
    input, out, *, design=None, entity_kind="ptm_site", id_map=None,
    min_localization_prob=ptmcurve::identifiers::DEFAULT_MIN_LOCALIZATION,
    value_type=None, time_unit=None, dataset_id="unnamed".to_string(), log_warp_offset=None, mean_model=None,
    grid=None, extrapolate=false, samples=0, covariance=false, shapes=false, seed=0, no_stats=false,
    ref_time=None, stats_nsim=ptmcurve::stats::DEFAULT_N_SIM, kernel="matern52", scale="ml", fixed_hyper=None,
    hierarchical=false, num_tune=500, num_draws=500, num_chains=4, max_tree_depth=8, keep_draws=100,
    no_plot=false, progress=None,
))]
#[allow(clippy::too_many_arguments)]
fn run_smooth(
    py: Python<'_>,
    input: PathBuf,
    out: PathBuf,
    design: Option<PathBuf>,
    entity_kind: &str,
    id_map: Option<PathBuf>,
    min_localization_prob: f64,
    value_type: Option<&str>,
    time_unit: Option<String>,
    dataset_id: String,
    log_warp_offset: Option<f64>,
    mean_model: Option<&str>,
    grid: Option<Vec<f64>>,
    extrapolate: bool,
    samples: usize,
    covariance: bool,
    shapes: bool,
    seed: u64,
    no_stats: bool,
    ref_time: Option<f64>,
    stats_nsim: usize,
    kernel: &str,
    scale: &str,
    fixed_hyper: Option<(f64, f64, f64)>,
    hierarchical: bool,
    num_tune: u64,
    num_draws: u64,
    num_chains: u64,
    max_tree_depth: u64,
    keep_draws: usize,
    no_plot: bool,
    progress: Option<Py<PyAny>>,
) -> PyResult<()> {
    // Argument checks the binary leaves to clap.
    let entity_kind = parse_entity_kind(entity_kind)?;
    let value_type = value_type.map(parse_value_type).transpose()?;
    let mean_model = match mean_model {
        None => None,
        Some("zero") => Some(MeanModel::Zero),
        Some("constant") => Some(MeanModel::Constant),
        Some(m) => {
            return Err(value_err(format!(
                "invalid mean_model {m:?} (possible values: zero, constant)"
            )));
        }
    };
    let kernel: KernelKind = kernel
        .parse()
        .map_err(|e: ptmcurve::Error| value_err(e.to_string()))?;
    let scale = match scale {
        "ml" => ScaleMode::Ml,
        "closed_form" => ScaleMode::ClosedForm,
        s => {
            return Err(value_err(format!(
                "invalid scale {s:?} (possible values: ml, closed_form)"
            )));
        }
    };
    if let Some((a, b, c)) = fixed_hyper
        && ![a, b, c].iter().all(|x| x.is_finite() && *x > 0.0)
    {
        return Err(value_err(
            "fixed_hyper: all three values must be positive".into(),
        ));
    }
    if fixed_hyper.is_some() && hierarchical {
        return Err(value_err(
            "fixed_hyper and hierarchical cannot be used together".into(),
        ));
    }
    if !(1..=20).contains(&max_tree_depth) {
        return Err(value_err(format!(
            "max_tree_depth {max_tree_depth} is not in 1..=20"
        )));
    }
    let reporter = PyProgress::new(progress);
    let rep = &reporter;
    let result = run(py, move || {
        let warp = log_warp_offset.map_or(Warp::Identity, |offset| Warp::Log { offset });
        let (ds, input_prov, mut ids) = if is_plain_long_table(&input)? {
            let value_type = match value_type {
                Some(vt) => vt,
                None => {
                    let name = declared(&input, "value_type")?
                        .ok_or("a plain long table needs --value-type or a value_type column")?;
                    serde_json::from_value(serde_json::Value::from(name.clone()))
                        .map_err(|_| format!("unknown value_type {name:?}"))?
                }
            };
            let time_unit = match time_unit {
                Some(u) => u,
                None => declared(&input, "time_unit")?
                    .ok_or("a plain long table needs --time-unit or a time_unit column")?,
            };
            let meta = DatasetMeta {
                dataset_id,
                time_unit,
                value_type,
                warp,
            };
            let mut prov = serde_json::json!({
                "source": { "tool": "long table", "file": input.display().to_string(),
                            "sha256": ingest::sha256_file(&input)? },
            });
            if meta.time_unit != "min" {
                prov["source"]["time_unit"] = serde_json::Value::from(meta.time_unit.as_str());
            }
            let ds = Dataset::read_table(&input, meta)?.into_minutes()?;
            let ids = Identifiers::from_long_table(&input, entity_kind, min_localization_prob)?;
            (ds, prov, ids)
        } else {
            if value_type.is_some() || time_unit.is_some() {
                return Err("--value-type/--time-unit apply only to a plain long table; for tool output they come from the file and the design".into());
            }
            let ing = ingest::read(&input)?;
            let d = design::resolve(&ing.samples, &input, design.as_deref())?;
            tracing::info!(tool = ing.source.tool, variant = ing.source.variant, design = ?d.source, "ingested");
            (
                ingest::to_dataset(&ing, &d, &dataset_id, warp)?,
                ingest::input_provenance(&ing, &d),
                Identifiers::from_ingested(&ing, entity_kind, min_localization_prob)?,
            )
        };
        if let Some(map) = &id_map {
            let sites = ds.observations.iter().map(|o| o.site_id.as_str()).collect();
            ids.apply_id_map(map, &sites)?;
        }
        let opts = SmoothOptions {
            grid,
            extrapolate,
            mean_model,
            hyper: match (fixed_hyper, hierarchical) {
                (Some((l, sf2, sn2)), _) => HyperMode::Fixed(Hyper {
                    length_scale: l,
                    signal_var: sf2,
                    noise_var: sn2,
                    kernel,
                }),
                (None, true) => hierarchical_mode(
                    (num_tune, num_draws, num_chains),
                    max_tree_depth,
                    keep_draws,
                    seed,
                )?,
                (None, false) => HyperMode::default(),
            },
            n_samples: samples,
            keep_covariance: covariance,
            seed,
            shapes,
            kernel,
            scale,
            ..Default::default()
        };
        let res = smooth_with_progress(&ds, &opts, rep)?;
        let stats_opts = if no_stats {
            ptmcurve::stats::StatsOptions {
                ref_time,
                ..ptmcurve::stats::StatsOptions::disabled()
            }
        } else {
            ptmcurve::stats::StatsOptions {
                enabled: true,
                n_sim: stats_nsim,
                seed,
                ref_time,
            }
        };
        let stats = ptmcurve::stats::compute(&ds, &res, &stats_opts)?;
        match &stats.status {
            ptmcurve::stats::StatsStatus::Enabled => tracing::info!(
                patterns = stats.n_patterns,
                seconds = stats.runtime_s,
                "statistics"
            ),
            ptmcurve::stats::StatsStatus::Disabled { reason } => {
                tracing::info!("statistics off: {reason}")
            }
        }
        for d in &stats.diagnostics {
            if let Some(w) = &d.warning {
                tracing::warn!(test = d.test, condition = d.condition, "{w}");
            }
        }
        ptmcurve::bundle::write_bundle_with_ids(&out, &ds, &res, Some(&input_prov), &stats, &ids)?;
        tracing::info!(
            series = res.series.len(),
            not_smoothable = res.series.iter().filter(|s| s.not_smoothable).count(),
            constrained = res.series.iter().filter(|s| s.constrained).count(),
            hyper = ?res.hyper,
            "wrote bundle to {}",
            out.display()
        );
        if hierarchical && !no_plot {
            tracing::info!("no figures for a hierarchical bundle");
        } else if !no_plot {
            draw(&out, None, &ptmcurve::plot::PlotOptions::default())?;
        }
        Ok(())
    });
    if let Some(e) = reporter.take_error() {
        return Err(e);
    }
    result
}

/// The binary's `draw`: draws `bundle` to `out` (default `<bundle>/figures/curves`), logs what was written and
/// returns the SVG, PDF and HTML paths.
fn draw(
    bundle: &Path,
    out: Option<&Path>,
    opts: &ptmcurve::plot::PlotOptions,
) -> BoxResult<(PathBuf, PathBuf, PathBuf)> {
    let stem = out.map_or_else(|| bundle.join("figures").join("curves"), Path::to_path_buf);
    let r = ptmcurve::plot::plot_bundle(bundle, &stem, opts)?;
    if opts.sites.is_empty() {
        tracing::info!(
            eligible = r.eligible,
            drawn = r.sites.len(),
            "ranked sites by {:?}",
            opts.rank
        );
    }
    tracing::info!(
        max_difference = format!("{:.2e}", r.max_difference),
        "wrote {}, {} and {}",
        r.svg.display(),
        r.pdf.display(),
        r.html.display()
    );
    Ok((r.svg, r.pdf, r.html))
}

/// `ptmcurve plot BUNDLE [--out OUT] ...`, every option with the binary's default. Returns (svg, pdf, html).
#[pyfunction]
#[pyo3(signature = (
    bundle, out=None, *, sites=Vec::new(), top=12, rank="change", min_times=2, conditions=Vec::new(), columns=3,
    length_scales=Vec::new(), log_time=None, linear_time=false, slider=true,
))]
#[allow(clippy::too_many_arguments)]
fn run_plot(
    py: Python<'_>,
    bundle: PathBuf,
    out: Option<PathBuf>,
    sites: Vec<String>,
    top: usize,
    rank: &str,
    min_times: usize,
    conditions: Vec<String>,
    columns: usize,
    length_scales: Vec<f64>,
    log_time: Option<f64>,
    linear_time: bool,
    slider: bool,
) -> PyResult<(PathBuf, PathBuf, PathBuf)> {
    use ptmcurve::plot::{PlotOptions, Rank, TimeAxis};
    let rank = match rank {
        "change" => Rank::Change,
        "bend" => Rank::Bend,
        r => {
            return Err(value_err(format!(
                "invalid rank {r:?} (possible values: change, bend)"
            )));
        }
    };
    if log_time.is_some() && linear_time {
        return Err(value_err(
            "log_time and linear_time cannot be used together".into(),
        ));
    }
    let opts = PlotOptions {
        sites,
        top,
        rank,
        min_times,
        conditions,
        columns,
        length_scales,
        slider,
        time_axis: match (log_time, linear_time) {
            (Some(off), _) => TimeAxis::Log(off),
            (None, true) => TimeAxis::Linear,
            (None, false) => TimeAxis::Auto,
        },
    };
    run(py, move || draw(&bundle, out.as_deref(), &opts))
}

/// `ptmcurve inspect FILE [--design D]`: the report the binary prints, as JSON text.
#[pyfunction]
#[pyo3(signature = (file, design=None))]
fn run_inspect(py: Python<'_>, file: PathBuf, design: Option<PathBuf>) -> PyResult<String> {
    run(py, move || {
        let ing = ingest::read(&file)?;
        let design = design::resolve(&ing.samples, &file, design.as_deref());
        let n_missing = ing.rows.iter().filter(|r| r.value.is_nan()).count();
        let report = serde_json::json!({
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
        });
        Ok(serde_json::to_string(&report)?)
    })
}

#[pymodule]
fn _ptmcurve(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = m.py();
    init_logging();
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("DEFAULT_N_SIM", ptmcurve::stats::DEFAULT_N_SIM)?;
    m.add(
        "DEFAULT_MIN_LOCALIZATION",
        ptmcurve::identifiers::DEFAULT_MIN_LOCALIZATION,
    )?;
    m.add("PtmcurveError", py.get_type::<PtmcurveError>())?;
    m.add_function(wrap_pyfunction!(run_convert, m)?)?;
    m.add_function(wrap_pyfunction!(run_entities, m)?)?;
    m.add_function(wrap_pyfunction!(run_smooth, m)?)?;
    m.add_function(wrap_pyfunction!(run_plot, m)?)?;
    m.add_function(wrap_pyfunction!(run_inspect, m)?)?;
    Ok(())
}
