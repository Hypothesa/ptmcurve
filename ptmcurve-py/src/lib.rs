//! The compiled half of the `ptmcurve` Python package (`ptmcurve._ptmcurve`).
//!
//! This layer is thin on purpose. `inspect`, `convert`, `entities`, `smooth` and `plot` call the core crate's
//! `ptmcurve::pipeline`, the same functions the `ptmcurve` binary calls, with the binary's defaults; this layer only
//! checks the arguments clap checks for the binary. The parity tests (`ptmcurve-py/tests/test_parity.py`) run the
//! binary and these functions on the same invented input and compare every file they write.
//!
//! Logging: the core and this layer log through `tracing`, as the binary does. A process-wide subscriber, formatted
//! like the binary's lines without time, level and target, hands each line to the Python logger `ptmcurve` at the
//! matching level. `RUST_LOG` still sets the filter (default `info`, as for the binary).

use ptmcurve::data::ValueType;
use ptmcurve::design;
use ptmcurve::gp::MeanModel;
use ptmcurve::identifiers::EntityKind;
use ptmcurve::kernel::KernelKind;
use ptmcurve::pipeline;
use ptmcurve::progress::{Progress, ProgressUpdate, Stage};
use ptmcurve::smooth::{NoiseMode, ScaleMode};
use pyo3::create_exception;
use pyo3::exceptions::{PyException, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::PathBuf;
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

impl pipeline::Observer for PyProgress {}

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
        let (ing, p) = pipeline::convert(&file, &out, &pipeline::Quiet)?;
        let design = match &design {
            Some(d) => serde_json::to_value(design::resolve(&ing.samples, &file, Some(d))?)?,
            None => serde_json::Value::Null,
        };
        let report = serde_json::json!({
            "path": out.display().to_string(),
            "provenance": p.display().to_string(),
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
        Ok(pipeline::entities(&input, entity_kind, &out)?)
    })
}

/// `ptmcurve smooth --input INPUT --out OUT ...`, every option with the binary's default.
#[pyfunction]
#[pyo3(signature = (
    input, out, *, design=None, entity_kind="ptm_site", id_map=None,
    min_localization_prob=ptmcurve::identifiers::DEFAULT_MIN_LOCALIZATION,
    value_type=None, time_unit=None, dataset_id="unnamed".to_string(), log_warp_offset=None, mean_model=None,
    grid=None, extrapolate=false, samples=0, covariance=false, shapes=false, seed=0, no_stats=false,
    ref_time=None, stats_nsim=ptmcurve::stats::DEFAULT_N_SIM, kernel="matern52", scale="ml", noise="pooled", fixed_hyper=None,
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
    noise: &str,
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
    let noise = match noise {
        "pooled" => NoiseMode::Pooled,
        "per_series" => NoiseMode::PerSeries,
        n => {
            return Err(value_err(format!(
                "invalid noise {n:?} (possible values: pooled, per_series)"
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
    let req = pipeline::SmoothRequest {
        input,
        out,
        design,
        entity_kind,
        id_map,
        min_localization_prob,
        value_type,
        time_unit,
        dataset_id,
        log_warp_offset,
        mean_model,
        grid,
        extrapolate,
        samples,
        covariance,
        shapes,
        seed,
        no_stats,
        ref_time,
        stats_nsim,
        kernel,
        scale,
        noise,
        fixed_hyper: fixed_hyper.map(|(l, sf2, sn2)| [l, sf2, sn2]),
        hierarchical,
        nuts: pipeline::NutsSettings {
            num_tune,
            num_draws,
            num_chains,
            max_tree_depth,
            keep_draws,
        },
        figures: !no_plot,
    };
    let result = run(py, move || Ok(pipeline::smooth(&req, rep)?));
    if let Some(e) = reporter.take_error() {
        return Err(e);
    }
    result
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
    run(py, move || {
        let r = pipeline::draw(&bundle, out.as_deref(), &opts, &pipeline::Quiet)?;
        Ok((r.svg, r.pdf, r.html))
    })
}

/// `ptmcurve inspect FILE [--design D]`: the report the binary prints, as JSON text.
#[pyfunction]
#[pyo3(signature = (file, design=None))]
fn run_inspect(py: Python<'_>, file: PathBuf, design: Option<PathBuf>) -> PyResult<String> {
    run(py, move || {
        Ok(serde_json::to_string(&pipeline::inspect(
            &file,
            design.as_deref(),
        )?)?)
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
