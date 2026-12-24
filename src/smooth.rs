//! Smoothing driver: pooled hyperparameters, then one GP posterior per
//! (site, condition) series, evaluated on a caller-supplied grid.
//!
//! # Flags
//!
//! * `interpolated[j]` is `true` when no finite observation of the series
//!   lies at grid time `j`. Every value on the grid is a model estimate; this
//!   only marks where there is no data at all.
//! * `not_smoothable` (series): fewer than 2 distinct observed times. No curve
//!   is produced.
//! * `constrained` (series): the mean posterior SD of the curve over the
//!   reported grid is at most `constrained_sd_ratio` × \\(\sigma_f\\) (default
//!   0.5). This is this package's own heuristic, not a published rule: it says
//!   the data, not the prior, set the band width.
//!
//! # Extrapolation
//!
//! By default grid points before the first or after the last observed time of
//! a series are not reported. Set [`SmoothOptions::extrapolate`] to report them.

use faer::Mat;
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};
use rand_distr::StandardNormal;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::data::{Dataset, Series, SeriesKey, Warp};
use crate::error::{Error, Result};
use crate::gp::{GpPosterior, Hyper, MeanModel, ReplicateNoise, SeriesData};
use crate::hyper::{HyperFit, HyperPrior, initial_guess};
use crate::kernel::KernelKind;
use crate::linalg::cholesky_jitter;

/// How hyperparameters are chosen.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum HyperMode {
    /// Pooled empirical Bayes over all series (default). `prior: None` uses
    /// the data-driven default from [`initial_guess`].
    Pooled {
        /// Prior override.
        prior: Option<HyperPrior>,
        /// L-BFGS iteration cap.
        max_iters: u64,
    },
    /// Use these values as given (e.g. transferred from a dense reference dataset).
    Fixed(Hyper),
    /// Full-Bayes hierarchical model sampled with NUTS (feature `bayes`).
    #[cfg(feature = "bayes")]
    Hierarchical(crate::bayes::BayesOptions),
}

impl Default for HyperMode {
    fn default() -> Self {
        HyperMode::Pooled {
            prior: None,
            max_iters: 200,
        }
    }
}

/// How each series' signal variance is set.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ScaleMode {
    /// Pooled empirical Bayes (the default): every series uses the pooled
    /// \\(\sigma_f^2\\), \\(\sigma_n^2\\) and replicate variances.
    #[default]
    Ml,
    /// **Experimental.** \\(\ell\\) and the noise-to-signal ratios
    /// \\(\eta_n, \eta_b, \eta_e\\) come from the pooled fit; each series gets
    /// its own \\(s^2\\) in closed form ([`crate::gp::closed_form_signal_var`]),
    /// and its noise variances are \\(\eta\,s^2\\). So the noise scales with
    /// the series (a different noise model from [`ScaleMode::Ml`]), no
    /// shrinkage is applied, and with 2–3 points \\(s^2\\) rests on 1–2 degrees
    /// of freedom and is very noisy. Not available with known
    /// per-observation variances or in hierarchical mode.
    ClosedForm,
}

/// The noise model of each series.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NoiseMode {
    /// One pooled noise level per dataset (the default): every series uses
    /// the pooled \\(\sigma_n^2\\) and replicate variances.
    #[default]
    Pooled,
    /// **Opt-in.** Each series' noise terms are the pooled ones times a factor
    /// from its own replicate spread, shrunk to the pooled level with a
    /// scaled inverse \\(\chi^2\\) prior ([`crate::noise`]); signal
    /// variance and length-scale stay pooled. Not with known
    /// per-observation variances, the closed_form scale or hierarchical mode.
    /// The statistics are not computed ([`PER_SERIES_NOISE_STATS_DISABLED`]).
    PerSeries,
}

impl NoiseMode {
    /// Whether this is the default, [`NoiseMode::Pooled`].
    pub fn is_pooled(&self) -> bool {
        *self == NoiseMode::Pooled
    }
}

/// Reason recorded when the statistics ([`crate::stats::compute`]) are
/// disabled under [`NoiseMode::PerSeries`]: their null references assume
/// the pooled noise.
pub const PER_SERIES_NOISE_STATS_DISABLED: &str = "statistics not validated for per_series noise";

/// Lower bound on the closed-form \\(s^2\\), relative to the pooled
/// \\(\sigma_f^2\\): an exactly flat series has \\(Q = 0\\), and \\(K = 0\\) cannot be
/// factored. The value used is reported per series (`signal_var`).
pub const CLOSED_FORM_FLOOR: f64 = 1e-12;

/// Reason recorded when the statistics ([`crate::stats::compute`]) are
/// disabled under [`ScaleMode::ClosedForm`].
pub const CLOSED_FORM_STATS_DISABLED: &str = "statistics not validated for closed_form scale";

/// Options for [`smooth`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SmoothOptions {
    /// Grid in original time units. `None`: 50 evenly spaced points over the
    /// dataset's observed time range.
    pub grid: Option<Vec<f64>>,
    /// Report grid points outside each series' observed time range.
    pub extrapolate: bool,
    /// Mean model; `None` = default for the dataset's value type.
    pub mean_model: Option<MeanModel>,
    /// Hyperparameter mode.
    pub hyper: HyperMode,
    /// Posterior curve samples per series (0 = none).
    pub n_samples: usize,
    /// Keep the full posterior covariance of each curve.
    pub keep_covariance: bool,
    /// RNG seed for samples; series `i` uses `seed + i`.
    pub seed: u64,
    /// Threshold for the `constrained` flag.
    pub constrained_sd_ratio: f64,
    /// Also fit the parametric shape families of [`crate::shapes`] (comparison).
    #[serde(default)]
    pub shapes: bool,
    /// Kernel family ([`crate::kernel`]): a run-level setting, never fitted
    /// per series. [`HyperMode::Fixed`] values must name the same kernel.
    #[serde(default)]
    pub kernel: KernelKind,
    /// Per-series scale ([`ScaleMode`]); default [`ScaleMode::Ml`].
    #[serde(default)]
    pub scale: ScaleMode,
    /// Noise model ([`NoiseMode`]); default [`NoiseMode::Pooled`] (then not
    /// written to `metadata.json`, so default bundles are unchanged).
    #[serde(default, skip_serializing_if = "NoiseMode::is_pooled")]
    pub noise: NoiseMode,
}

impl Default for SmoothOptions {
    fn default() -> Self {
        Self {
            grid: None,
            extrapolate: false,
            mean_model: None,
            hyper: HyperMode::default(),
            n_samples: 0,
            keep_covariance: false,
            seed: 0,
            constrained_sd_ratio: 0.5,
            shapes: false,
            kernel: KernelKind::default(),
            scale: ScaleMode::default(),
            noise: NoiseMode::default(),
        }
    }
}

/// Smoothed output of one series.
#[derive(Debug, Clone)]
pub struct SeriesResult {
    /// Identifier.
    pub key: SeriesKey,
    /// Number of input rows (incl. missing).
    pub n_rows: usize,
    /// Rows with a missing value.
    pub n_missing: usize,
    /// Distinct observed times.
    pub n_distinct_times: usize,
    /// First / last observed time.
    pub t_range: Option<(f64, f64)>,
    /// Fewer than 2 distinct observed times: no curve.
    pub not_smoothable: bool,
    /// See module docs.
    pub constrained: bool,
    /// Mean posterior SD over the reported grid divided by \\(\sigma_f\\).
    pub mean_sd_ratio: f64,
    /// Estimated baseline (constant mean model), else 0.
    pub baseline: f64,
    /// Jitter added to factor K.
    pub jitter: f64,
    /// Reported grid times (original units).
    pub time: Vec<f64>,
    /// Posterior mean of the curve.
    pub mean: Vec<f64>,
    /// Posterior SD of the curve.
    pub sd: Vec<f64>,
    /// Posterior mean of \\(df/dt\\) (original time units).
    pub velocity_mean: Vec<f64>,
    /// Posterior SD of \\(df/dt\\).
    pub velocity_sd: Vec<f64>,
    /// No observation at this grid time.
    pub interpolated: Vec<bool>,
    /// Full posterior covariance of the curve, if requested.
    pub covariance: Option<Mat<f64>>,
    /// Per-series signal variance \\(s^2\\) under [`ScaleMode::ClosedForm`]
    /// (`None` under [`ScaleMode::Ml`] and for series not smoothed).
    pub signal_var: Option<f64>,
    /// Factor on every noise term of this series under
    /// [`NoiseMode::PerSeries`] (`None` under [`NoiseMode::Pooled`]); set for
    /// every series, smoothable or not.
    pub noise_factor: Option<f64>,
    /// Posterior samples of the curve (`n_samples` × grid), if requested.
    pub samples: Option<Vec<Vec<f64>>>,
    /// Parametric model-averaged comparison on the same grid, if requested.
    pub shapes: Option<crate::shapes::ShapePrediction>,
}

/// Output of [`smooth`].
#[derive(Debug, Clone)]
pub struct SmoothResult {
    /// Hyperparameters used. In hierarchical mode: exp of the posterior mean
    /// of the global location parameters (a summary only; curves use all draws).
    pub hyper: Hyper,
    /// Fit details (pooled mode only).
    pub hyper_fit: Option<HyperFit>,
    /// Nested replicate-noise variances used (pooled mode; zero otherwise).
    pub replicate_noise: ReplicateNoise,
    /// Prior of the per-series noise factors under [`NoiseMode::PerSeries`]
    /// (`None` otherwise, or when no series has replicate spread).
    pub noise_prior: Option<crate::noise::NoisePrior>,
    /// Sampler details (hierarchical mode only).
    #[cfg(feature = "bayes")]
    pub bayes_fit: Option<crate::bayes::BayesFit>,
    /// Mean model used.
    pub mean_model: MeanModel,
    /// The grid requested (before per-series range restriction).
    pub grid: Vec<f64>,
    /// Per-series results, in [`Dataset::series`] order.
    pub series: Vec<SeriesResult>,
    /// Options used.
    pub options: SmoothOptions,
}

#[cfg(feature = "bayes")]
type BayesFitOpt = Option<crate::bayes::BayesFit>;
#[cfg(not(feature = "bayes"))]
type BayesFitOpt = Option<()>;

fn default_grid(ds: &Dataset) -> Vec<f64> {
    let (lo, hi) = ds
        .observations
        .iter()
        .filter(|o| o.value.is_finite())
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), o| {
            (a.min(o.time), b.max(o.time))
        });
    if !lo.is_finite() || hi <= lo {
        return vec![];
    }
    (0..50).map(|i| lo + (hi - lo) * i as f64 / 49.0).collect()
}

/// Smooth every series of a dataset.
///
/// ```
/// use ptmcurve::data::*;
/// use ptmcurve::smooth::{smooth, SmoothOptions};
/// let meta = DatasetMeta { dataset_id: "toy".into(), time_unit: "min".into(),
///     value_type: ValueType::Log2Intensity, warp: Warp::Identity };
/// let mut obs = vec![];
/// for s in 0..20 {
///     for (t, y) in [(0.0, 20.0), (15.0, 21.0), (60.0, 20.5)] {
///         obs.push(Observation { site_id: format!("s{s}"), condition: "A".into(),
///             replicate: "1".into(), time: t, value: y + 0.1 * s as f64, sigma: None, tech_replicate: None });
///     }
/// }
/// let ds = Dataset::new(meta, obs).unwrap();
/// let res = smooth(&ds, &SmoothOptions::default()).unwrap();
/// assert_eq!(res.series.len(), 20);
/// assert!(!res.series[0].not_smoothable);
/// ```
pub fn smooth(ds: &Dataset, opts: &SmoothOptions) -> Result<SmoothResult> {
    smooth_with_progress(ds, opts, &crate::progress::NoProgress)
}

/// [`smooth`], reporting progress: [`Stage::Setup`], then the pooled fit
/// ([`Stage::HyperFit`]), then one [`Stage::Smooth`] unit per series.
///
/// [`Stage::Setup`]: crate::progress::Stage::Setup
/// [`Stage::HyperFit`]: crate::progress::Stage::HyperFit
/// [`Stage::Smooth`]: crate::progress::Stage::Smooth
pub fn smooth_with_progress(
    ds: &Dataset,
    opts: &SmoothOptions,
    progress: &dyn crate::progress::Progress,
) -> Result<SmoothResult> {
    use crate::progress::{ProgressUpdate, Stage};
    use std::sync::atomic::AtomicU64;
    progress.update(&ProgressUpdate {
        stage: Stage::Setup,
        done: 0,
        total: None,
        non_converged: 0,
    });
    let mean_model = opts
        .mean_model
        .unwrap_or(ds.meta.value_type.default_mean_model());
    let series = ds.series();
    // index into `data` for each smoothable series
    let mut data_idx = vec![usize::MAX; series.len()];
    let mut data: Vec<&SeriesData> = Vec::new();
    for (i, s) in series.iter().enumerate() {
        if s.n_distinct_times >= 2 {
            data_idx[i] = data.len();
            data.push(&s.data);
        }
    }
    if opts.scale == ScaleMode::ClosedForm {
        #[cfg(feature = "bayes")]
        if matches!(opts.hyper, HyperMode::Hierarchical(_)) {
            return Err(Error::InvalidInput(
                "the closed_form scale is not available in hierarchical mode".into(),
            ));
        }
        if data.iter().any(|d| d.obs_var.iter().any(|&v| v > 0.0)) {
            return Err(Error::InvalidInput(
                "the closed_form scale needs every noise term proportional to the signal \
                 variance, but the input has known per-observation sigma (absolute \
                 variances): use --scale ml"
                    .into(),
            ));
        }
    }
    if opts.noise == NoiseMode::PerSeries {
        if opts.scale == ScaleMode::ClosedForm {
            return Err(Error::InvalidInput(
                "per_series noise and the closed_form scale cannot be combined".into(),
            ));
        }
        #[cfg(feature = "bayes")]
        if matches!(opts.hyper, HyperMode::Hierarchical(_)) {
            return Err(Error::InvalidInput(
                "per_series noise is not available in hierarchical mode".into(),
            ));
        }
        // every series, smoothable or not: noise_sd is written for all of them
        if series
            .iter()
            .any(|s| s.data.obs_var.iter().any(|&v| v > 0.0))
        {
            return Err(Error::InvalidInput(
                "per_series noise scales the fitted noise terms, but the input has known \
                 per-observation sigma: use the pooled noise"
                    .into(),
            ));
        }
    }
    #[allow(unused_mut)]
    let mut bayes_fit: BayesFitOpt = None;
    let (hyper, hyper_fit) = match &opts.hyper {
        HyperMode::Fixed(h) if h.kernel != opts.kernel => {
            return Err(Error::InvalidInput(format!(
                "fixed hyperparameters are for the {} kernel but the run uses {}",
                h.kernel, opts.kernel
            )));
        }
        HyperMode::Fixed(h) => (*h, None),
        HyperMode::Pooled { prior, max_iters } => {
            if series.iter().all(|s| s.n_distinct_times <= 2) {
                tracing::warn!(
                    "no series has more than 2 distinct time points: the length-scale is not \
                     identified and is set by its prior (centred on half the median span); \
                     the bands are calibrated only if the true dynamics match that scale \
                     (see the limitations guide)"
                );
            }
            let (init, default_prior) = initial_guess(&data, mean_model, opts.kernel);
            let fit = crate::hyper::fit_pooled_with_progress(
                &data,
                mean_model,
                init,
                prior.unwrap_or(default_prior),
                *max_iters,
                progress,
            )?;
            tracing::info!(?fit.hyper, iterations = fit.iterations, "pooled hyperparameters");
            (fit.hyper, Some(fit))
        }
        #[cfg(feature = "bayes")]
        HyperMode::Hierarchical(_) if data.iter().any(|d| !d.bio.is_empty()) => {
            return Err(Error::InvalidInput(
                "hierarchical mode does not model nested replicate noise; \
                 use pooled hyperparameters for designs with several measurements \
                 per (time, replicate)"
                    .into(),
            ));
        }
        #[cfg(feature = "bayes")]
        HyperMode::Hierarchical(bo) => {
            let fit = crate::bayes::fit_hierarchical(&data, mean_model, opts.kernel, bo)?;
            let g = fit.global_mean;
            tracing::info!(rhat = ?fit.rhat, divergences = fit.divergences, "hierarchical posterior");
            let h = Hyper::from_log(opts.kernel, &[g[0], g[2], g[4]]);
            bayes_fit = Some(fit);
            (h, None)
        }
    };
    let rep = hyper_fit
        .as_ref()
        .map(|f| f.replicate_noise)
        .unwrap_or_default();
    let (noise_factors, noise_prior) = match opts.noise {
        NoiseMode::Pooled => (None, None),
        NoiseMode::PerSeries => {
            let (f, p) = crate::noise::factors(&series, hyper, rep);
            match &p {
                Some(p) => tracing::info!(
                    d0 = p.d0,
                    scale = p.scale,
                    series = p.n_used,
                    "per-series noise prior"
                ),
                None => tracing::info!(
                    "per-series noise: fewer than two series with replicate spread; every series keeps the pooled noise"
                ),
            }
            (Some(f), p)
        }
    };
    let grid = match &opts.grid {
        Some(g) => {
            if g.iter().any(|t| !t.is_finite()) {
                return Err(Error::InvalidInput("grid must be finite".into()));
            }
            let mut g = g.clone();
            g.sort_by(|a, b| a.partial_cmp(b).unwrap());
            g.dedup();
            g
        }
        None => default_grid(ds),
    };
    let shape_opts = opts
        .shapes
        .then(|| shape_options(ds, &series, hyper, mean_model));
    let n_series = series.len() as u64;
    let done = AtomicU64::new(0);
    progress.update(&ProgressUpdate {
        stage: Stage::Smooth,
        done: 0,
        total: Some(n_series),
        non_converged: 0,
    });
    let results = series
        .par_iter()
        .enumerate()
        .map(|(i, s)| {
            let _tick = Tick(&done, progress, n_series);
            let hypers: Vec<Hyper> = match &bayes_fit {
                #[cfg(feature = "bayes")]
                Some(f) if data_idx[i] != usize::MAX => {
                    let f: &crate::bayes::BayesFit = f;
                    f.draws.iter().map(|d| d[data_idx[i]]).collect()
                }
                _ => vec![hyper],
            };
            // Closed-form scale: this series' s², noise at the pooled ratios.
            let (hypers, rep_s, s2) = match opts.scale {
                ScaleMode::ClosedForm if s.n_distinct_times >= 2 => {
                    let s2 = crate::gp::closed_form_signal_var(&s.data, hyper, rep, mean_model)?
                        // An exactly flat series has Q = 0; keep K positive definite.
                        .max(CLOSED_FORM_FLOOR * hyper.signal_var);
                    let f = s2 / hyper.signal_var;
                    let h = Hyper {
                        signal_var: s2,
                        noise_var: hyper.noise_var * f,
                        ..hyper
                    };
                    let r = ReplicateNoise {
                        bio_var: rep.bio_var * f,
                        tech_var: rep.tech_var * f,
                    };
                    (vec![h], r, Some(s2))
                }
                _ => (hypers, rep, None),
            };
            let factor = noise_factors.as_ref().map(|f| f[i]);
            let (hypers, rep_s) = match factor {
                Some(f) => {
                    let (h, r) = crate::noise::scaled(hyper, rep, f);
                    (vec![h], r)
                }
                None => (hypers, rep_s),
            };
            let mut r = smooth_series(
                s,
                ds.meta.warp,
                (&hypers, rep_s),
                mean_model,
                &grid,
                opts,
                opts.seed.wrapping_add(i as u64),
            )?;
            r.signal_var = s2;
            r.noise_factor = factor;
            if let (Some(so), false) = (&shape_opts, r.not_smoothable) {
                // per_series noise: the shape fits get the series' noise too
                let scaled;
                let so = match factor {
                    Some(f) => {
                        scaled = crate::shapes::ShapeOptions {
                            noise_var: so.noise_var * f,
                            ..so.clone()
                        };
                        &scaled
                    }
                    None => so,
                };
                r.shapes = Some(crate::shapes::fit_shapes(
                    &s.times,
                    &s.data.y,
                    &s.data.obs_var,
                    &r.time,
                    so,
                )?);
            }
            Ok(r)
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(SmoothResult {
        hyper,
        hyper_fit,
        replicate_noise: rep,
        noise_prior,
        #[cfg(feature = "bayes")]
        bayes_fit,
        mean_model,
        grid,
        series: results,
        options: opts.clone(),
    })
}

/// Priors for the parametric comparison, set from dataset-level quantities:
/// level ~ N(median value, (5σ_f)²) for a constant mean (N(0, (5σ_f)²) for zero
/// mean), amplitude ~ N(0, (2σ_f)²), noise σ_n² from the GP hyperparameters,
/// τ on 30 log-spaced values from half the smallest time step to twice the
/// largest span.
fn shape_options(
    ds: &Dataset,
    series: &[Series],
    h: Hyper,
    mean: MeanModel,
) -> crate::shapes::ShapeOptions {
    let mut vals: Vec<f64> = ds
        .observations
        .iter()
        .map(|o| o.value)
        .filter(|v| v.is_finite())
        .collect();
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let level_mean = match mean {
        MeanModel::Constant if !vals.is_empty() => vals[vals.len() / 2],
        _ => 0.0,
    };
    let mut min_step = f64::INFINITY;
    let mut max_span: f64 = 0.0;
    for s in series {
        for w in s.times.windows(2) {
            if w[1] > w[0] {
                min_step = min_step.min(w[1] - w[0]);
            }
        }
        if let (Some(a), Some(b)) = (s.t_first(), s.t_last()) {
            max_span = max_span.max(b - a);
        }
    }
    if !min_step.is_finite() {
        min_step = 1.0;
    }
    let sf = h.signal_var.sqrt();
    crate::shapes::ShapeOptions {
        level_mean,
        level_sd: 5.0 * sf,
        amplitude_sd: 2.0 * sf,
        noise_var: h.noise_var,
        tau_grid: crate::shapes::log_grid(0.5 * min_step, 2.0 * max_span.max(min_step), 30),
    }
}

/// Posterior of one series under each hyperparameter draw, combined by the
/// law of total variance. With one draw this is the plain GP posterior.
fn smooth_series(
    s: &Series,
    warp: Warp,
    (hypers, rep): (&[Hyper], ReplicateNoise),
    mean: MeanModel,
    grid: &[f64],
    opts: &SmoothOptions,
    seed: u64,
) -> Result<SeriesResult> {
    let t_range = s.t_first().zip(s.t_last());
    let mut out = SeriesResult {
        key: s.key.clone(),
        n_rows: s.rows.len(),
        n_missing: s.n_missing,
        n_distinct_times: s.n_distinct_times,
        t_range,
        not_smoothable: s.n_distinct_times < 2,
        constrained: false,
        mean_sd_ratio: f64::NAN,
        baseline: 0.0,
        jitter: 0.0,
        time: vec![],
        mean: vec![],
        sd: vec![],
        velocity_mean: vec![],
        velocity_sd: vec![],
        interpolated: vec![],
        covariance: None,
        signal_var: None,
        noise_factor: None,
        samples: None,
        shapes: None,
    };
    if out.not_smoothable {
        return Ok(out);
    }
    let (lo, hi) = t_range.expect("non-empty");
    let span = (hi - lo).abs().max(1.0);
    let tol = 1e-9 * span;
    let time: Vec<f64> = grid
        .iter()
        .copied()
        .filter(|&t| opts.extrapolate || (t >= lo - tol && t <= hi + tol))
        .collect();
    let m = time.len();
    let u: Vec<f64> = time.iter().map(|&t| warp.apply(t)).collect();
    let gprime: Vec<f64> = time.iter().map(|&t| warp.derivative(t)).collect();
    let nd = hypers.len() as f64;

    let mut f_mean = vec![0.0; m];
    let mut f_cov = Mat::<f64>::zeros(m, m);
    let mut v_mean = vec![0.0; m];
    let mut v_var = vec![0.0; m];
    let mut parts = Vec::with_capacity(hypers.len());
    for &h in hypers {
        let post = GpPosterior::fit_rep(&s.data, h, rep, mean)?;
        let p = post.predict(&u);
        out.baseline += post.baseline() / nd;
        out.jitter = out.jitter.max(post.jitter());
        for j in 0..m {
            f_mean[j] += p.f_mean[j] / nd;
            v_mean[j] += p.v_mean[j] / nd;
            v_var[j] += p.v_var[j] / nd;
            for i in 0..m {
                f_cov[(i, j)] += p.f_cov[(i, j)] / nd;
            }
        }
        parts.push(p);
    }
    if hypers.len() > 1 {
        // between-draw terms of the law of total variance
        for p in &parts {
            for j in 0..m {
                let dv = p.v_mean[j] - v_mean[j];
                v_var[j] += dv * dv / nd;
                let dj = p.f_mean[j] - f_mean[j];
                for i in 0..m {
                    f_cov[(i, j)] += (p.f_mean[i] - f_mean[i]) * dj / nd;
                }
            }
        }
    }
    let sd: Vec<f64> = (0..m).map(|j| f_cov[(j, j)].max(0.0).sqrt()).collect();
    out.velocity_mean = (0..m).map(|j| v_mean[j] * gprime[j]).collect();
    out.velocity_sd = (0..m)
        .map(|j| v_var[j].max(0.0).sqrt() * gprime[j].abs())
        .collect();
    out.interpolated = time
        .iter()
        .map(|&t| !s.times.iter().any(|&o| (o - t).abs() <= tol))
        .collect();
    let sf = (hypers.iter().map(|h| h.signal_var).sum::<f64>() / nd).sqrt();
    out.mean_sd_ratio = if sd.is_empty() {
        f64::NAN
    } else {
        sd.iter().sum::<f64>() / sd.len() as f64 / sf
    };
    out.constrained = out.mean_sd_ratio <= opts.constrained_sd_ratio;
    if opts.n_samples > 0 && m > 0 {
        // exact mixture samples: sample k uses draw k mod D
        let mut samples = Vec::with_capacity(opts.n_samples);
        let per = opts.n_samples.div_ceil(parts.len());
        for (d, p) in parts.iter().enumerate() {
            let want = per.min(opts.n_samples - samples.len());
            if want == 0 {
                break;
            }
            samples.extend(draw_samples(
                &p.f_mean,
                &p.f_cov,
                want,
                seed.wrapping_mul(1_000_003).wrapping_add(d as u64),
                hypers[d].signal_var,
            )?);
        }
        out.samples = Some(samples);
    }
    if opts.keep_covariance {
        out.covariance = Some(f_cov);
    }
    out.time = time;
    out.mean = f_mean;
    out.sd = sd;
    Ok(out)
}

/// Draw `n` samples from \\(\mathcal N(\mu, \Sigma)\\) using a jittered Cholesky factor.
fn draw_samples(
    mu: &[f64],
    cov: &Mat<f64>,
    n: usize,
    seed: u64,
    scale: f64,
) -> Result<Vec<Vec<f64>>> {
    let m = mu.len();
    let (l, _) = cholesky_jitter(cov, scale.max(1e-12) * 1e2)?;
    let mut rng = StdRng::seed_from_u64(seed);
    let mut z = vec![0.0; m];
    Ok((0..n)
        .map(|_| {
            for zi in z.iter_mut() {
                *zi = rng.sample(StandardNormal);
            }
            (0..m)
                .map(|i| mu[i] + (0..=i).map(|k| l[(i, k)] * z[k]).sum::<f64>())
                .collect()
        })
        .collect())
}

/// Reports one finished series when dropped (also on early return).
struct Tick<'a>(
    &'a std::sync::atomic::AtomicU64,
    &'a dyn crate::progress::Progress,
    u64,
);

impl Drop for Tick<'_> {
    fn drop(&mut self) {
        let d = self.0.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
        self.1.update(&crate::progress::ProgressUpdate {
            stage: crate::progress::Stage::Smooth,
            done: d,
            total: Some(self.2),
            non_converged: 0,
        });
    }
}
