//! Figures of a bundle: SVG, PDF and one self-contained HTML page with a
//! live length-scale slider (feature `plot`).
//!
//! `ptmcurve smooth` calls [`plot_bundle`] after writing a bundle, so every
//! run's output holds `figures/curves.svg`, `.pdf` and `.html`;
//! `ptmcurve plot <bundle>` redraws with other sites or options.
//!
//! The bundle is read back into a [`Dataset`]. Every curve drawn at a
//! length-scale other than the fitted one is computed by the library's own
//! [`GpPosterior`], with the other hyperparameters at their fitted values.
//! Before writing anything, the fitted curves are recomputed and compared
//! with the bundle's `curves.csv`; a difference above 1e-8 is an error.
//!
//! # The HTML page
//!
//! One file, no network access: the SVG inline, the curve tables and series
//! inputs as JSON, a small script, and the GP posterior compiled to
//! WebAssembly ([`WASM`], from the `ptmcurve-wasm` crate in the repository).
//! Moving the slider recomputes every curve in the browser with that module;
//! next to it, a chart shows the pooled log posterior of the dataset at each
//! length-scale relative to the fitted value (other hyperparameters fixed).
//! Hover a panel for values. The y axes stay fixed.
//!
//! # Time axis
//!
//! [`TimeAxis::Auto`] draws time linearly, or as log10(time + c) when the
//! bundle was smoothed under a log warp with offset c. On a log axis the
//! page labels the ticks in time units, at the observed time points.
//!
//! # Fonts
//!
//! charton embeds the Inter font (SIL Open Font License 1.1) in the PDF.

mod figure;
mod html;

use crate::data::{Dataset, DatasetMeta, Observation, Series, SeriesKey, ValueType, Warp};
use crate::gp::{GpPosterior, Hyper, MeanModel, ReplicateNoise, log_marginal_likelihood_rep};
use crate::kernel::KernelKind;
use crate::smooth::ScaleMode;
use crate::{Error, Result};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

type BoxResult<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// Largest allowed difference between `curves.csv` and the recomputed curve.
const CHECK_TOL: f64 = 1e-8;

/// The GP posterior compiled to WebAssembly (`ptmcurve-wasm`, profile
/// `wasm`), embedded in every HTML page for the length-scale slider.
///
/// It exports `alloc`, `dealloc` and `posterior` over `f64` buffers. A test
/// runs it against the native posterior, so a stale module fails CI;
/// rebuild it with
/// `cargo build -p ptmcurve-wasm --target wasm32-unknown-unknown --profile wasm`
/// and copy `target/wasm32-unknown-unknown/wasm/ptmcurve_wasm.wasm` here.
pub const WASM: &[u8] = include_bytes!("posterior.wasm");

/// How to pick sites when none are named.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Rank {
    /// Largest change from the first time point, beyond one posterior SD.
    #[default]
    Change,
    /// Largest departure from a straight line between the end points, beyond one SD.
    Bend,
}

/// How to draw the time axis.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum TimeAxis {
    /// Linear, or log10(time + c) when the bundle used a log warp with offset c.
    #[default]
    Auto,
    /// Linear time.
    Linear,
    /// log10(time + offset); the offset is in time units and must be > 0.
    Log(f64),
}

/// What to draw.
#[derive(Clone, Debug)]
pub struct PlotOptions {
    /// Sites to plot. Empty: the best [`top`](Self::top) sites by [`rank`](Self::rank).
    pub sites: Vec<String>,
    /// Number of sites when `sites` is empty.
    pub top: usize,
    /// How to rank sites when `sites` is empty.
    pub rank: Rank,
    /// Rank only sites observed at at least this many distinct times in every drawn condition.
    pub min_times: usize,
    /// Conditions to draw. Empty: all.
    pub conditions: Vec<String>,
    /// Panels per row.
    pub columns: usize,
    /// Also draw every site at these fixed length-scales, next to the fitted
    /// one. The page then has no slider.
    pub length_scales: Vec<f64>,
    /// Embed the WebAssembly module and the length-scale slider in the HTML.
    pub slider: bool,
    /// Time axis.
    pub time_axis: TimeAxis,
}

impl Default for PlotOptions {
    fn default() -> Self {
        Self {
            sites: Vec::new(),
            top: 12,
            rank: Rank::Change,
            min_times: 2,
            conditions: Vec::new(),
            columns: 3,
            length_scales: Vec::new(),
            slider: true,
            time_axis: TimeAxis::Auto,
        }
    }
}

/// What [`plot_bundle`] wrote.
#[derive(Clone, Debug)]
pub struct PlotReport {
    /// The SVG figure.
    pub svg: PathBuf,
    /// The same figure as PDF.
    pub pdf: PathBuf,
    /// The self-contained HTML page.
    pub html: PathBuf,
    /// Sites drawn, in order.
    pub sites: Vec<String>,
    /// Sites eligible for ranking (0 when sites were named).
    pub eligible: usize,
    /// Largest difference between `curves.csv` and the recomputed fitted curves.
    pub max_difference: f64,
}

/// One point of a curve table.
#[derive(Clone, Copy, serde::Serialize)]
struct Pt {
    t: f64,
    mean: f64,
    sd: f64,
}

/// One observation.
#[derive(Clone, Copy, serde::Serialize)]
struct Obs {
    t: f64,
    y: f64,
}

/// Inputs of one series' posterior, for the WebAssembly module.
#[derive(serde::Serialize)]
struct SeriesInput {
    u: Vec<f64>,
    y: Vec<f64>,
    v: Vec<f64>,
    b: Vec<f64>,
    e: Vec<f64>,
}

/// One panel: a site at one length-scale.
#[derive(serde::Serialize)]
struct Panel {
    id: String,
    length_scale: f64,
    curves: BTreeMap<String, Vec<Pt>>,
    obs: BTreeMap<String, Vec<Obs>>,
    series: BTreeMap<String, SeriesInput>,
}

/// What the figure and the viewer need from a bundle.
struct Bundle {
    meta: DatasetMeta,
    ds: Dataset,
    hyper: Hyper,
    rep: ReplicateNoise,
    mean: MeanModel,
    /// Normal prior on log length-scale (mean, SD), if the fit used one.
    prior: Option<(f64, f64)>,
    /// Scale mode of the run (`ml` when the bundle predates format 2).
    scale: ScaleMode,
    /// Per-series signal variance under the closed_form scale (series.csv).
    series_scale: BTreeMap<SeriesKey, f64>,
    curves: BTreeMap<SeriesKey, Vec<Pt>>,
}

fn num(s: &str) -> BoxResult<f64> {
    Ok(if s.is_empty() { f64::NAN } else { s.parse()? })
}

fn read_bundle(dir: &Path) -> BoxResult<Bundle> {
    let m: serde_json::Value =
        serde_json::from_reader(std::fs::File::open(dir.join("metadata.json"))?)?;
    if m["bayes_fit"].is_object() {
        return Err("figures of a hierarchical (full-Bayes) bundle are not supported".into());
    }
    let meta: DatasetMeta = serde_json::from_value(m["dataset"].clone())?;
    let hyper: Hyper = serde_json::from_value(m["hyper"].clone())?;
    let mean: MeanModel = serde_json::from_value(m["mean_model"].clone())?;
    let rep: ReplicateNoise = match m["hyper_fit"]["replicate_noise"].clone() {
        serde_json::Value::Null => ReplicateNoise::default(),
        v => serde_json::from_value(v)?,
    };
    let scale: ScaleMode = match m["scale"].clone() {
        serde_json::Value::Null => ScaleMode::Ml,
        v => serde_json::from_value(v)?,
    };
    let mut series_scale = BTreeMap::new();
    if scale == ScaleMode::ClosedForm {
        let mut rd = csv::Reader::from_path(dir.join("series.csv"))?;
        let h = rd.headers()?.clone();
        let col = |name: &str| {
            h.iter()
                .position(|c| c == name)
                .ok_or_else(|| format!("series.csv has no column {name}"))
        };
        let (cs, cc, cv) = (col("site_id")?, col("condition")?, col("signal_var")?);
        for r in rd.records() {
            let r = r?;
            let v = num(&r[cv])?;
            if v.is_finite() {
                series_scale.insert(
                    SeriesKey {
                        site_id: r[cs].to_string(),
                        condition: r[cc].to_string(),
                    },
                    v,
                );
            }
        }
    }
    let prior = m["hyper_fit"]["prior"]["log_length_scale"]
        .as_array()
        .and_then(|a| Some((a.first()?.as_f64()?, a.get(1)?.as_f64()?)));

    let mut rd = csv::Reader::from_path(dir.join("observations.csv"))?;
    let h = rd.headers()?.clone();
    let col = |name: &str| {
        h.iter()
            .position(|c| c == name)
            .ok_or_else(|| format!("observations.csv has no column {name}"))
    };
    let (cs, cc, cr, ct, cv, cg) = (
        col("site_id")?,
        col("condition")?,
        col("replicate")?,
        col("time")?,
        col("value")?,
        col("sigma")?,
    );
    let ctech = h.iter().position(|c| c == "tech_replicate");
    if ctech.is_none() && rep.tech_var > 0.0 {
        return Err(
            "the fit has a technical-replicate variance, but this bundle's \
                    observations.csv has no tech_replicate column (an older bundle): \
                    rerun `ptmcurve smooth`"
                .into(),
        );
    }
    let mut obs = Vec::new();
    for r in rd.records() {
        let r = r?;
        let sigma = num(&r[cg])?;
        obs.push(Observation {
            site_id: r[cs].to_string(),
            condition: r[cc].to_string(),
            replicate: r[cr].to_string(),
            time: num(&r[ct])?,
            value: num(&r[cv])?,
            sigma: sigma.is_finite().then_some(sigma),
            tech_replicate: ctech
                .map(|i| &r[i])
                .filter(|t| !t.is_empty())
                .map(str::to_string),
        });
    }
    let ds = Dataset::new(meta.clone(), obs)?;

    let mut curves: BTreeMap<SeriesKey, Vec<Pt>> = BTreeMap::new();
    let mut rd = csv::Reader::from_path(dir.join("curves.csv"))?;
    let h = rd.headers()?.clone();
    let col = |name: &str| {
        h.iter()
            .position(|c| c == name)
            .ok_or_else(|| format!("curves.csv has no column {name}"))
    };
    let (cs, cc, ct, cm, cd) = (
        col("site_id")?,
        col("condition")?,
        col("time")?,
        col("mean")?,
        col("sd")?,
    );
    for r in rd.records() {
        let r = r?;
        curves
            .entry(SeriesKey {
                site_id: r[cs].to_string(),
                condition: r[cc].to_string(),
            })
            .or_default()
            .push(Pt {
                t: num(&r[ct])?,
                mean: num(&r[cm])?,
                sd: num(&r[cd])?,
            });
    }
    Ok(Bundle {
        meta,
        ds,
        hyper,
        rep,
        mean,
        prior,
        scale,
        series_scale,
        curves,
    })
}

/// Hyperparameters one series was smoothed with, at length-scale `l`: the
/// pooled ones, or under the closed_form scale the series' own signal
/// variance with every noise term at the pooled ratio.
fn series_hyper(b: &Bundle, k: &SeriesKey, l: f64) -> BoxResult<(Hyper, ReplicateNoise)> {
    let h = Hyper {
        length_scale: l,
        ..b.hyper
    };
    if b.scale == ScaleMode::Ml {
        return Ok((h, b.rep));
    }
    let s2 = *b.series_scale.get(k).ok_or_else(|| {
        format!(
            "closed_form bundle: no signal_var for site {} in condition {}",
            k.site_id, k.condition
        )
    })?;
    let f = s2 / h.signal_var;
    Ok((
        Hyper {
            signal_var: s2,
            noise_var: h.noise_var * f,
            ..h
        },
        ReplicateNoise {
            bio_var: b.rep.bio_var * f,
            tech_var: b.rep.tech_var * f,
        },
    ))
}

/// Posterior mean and SD of one series at times `t`, as `ptmcurve smooth` computes them.
fn curve(b: &Bundle, s: &Series, l: f64, t: &[f64]) -> BoxResult<Vec<Pt>> {
    let (h, rep) = series_hyper(b, &s.key, l)?;
    let post = GpPosterior::fit_rep(&s.data, h, rep, b.mean)?;
    let u: Vec<f64> = t.iter().map(|&t| b.meta.warp.apply(t)).collect();
    let p = post.predict(&u);
    Ok(t.iter()
        .enumerate()
        .map(|(j, &t)| Pt {
            t,
            mean: p.f_mean[j],
            sd: p.f_cov[(j, j)].max(0.0).sqrt(),
        })
        .collect())
}

fn score(c: &[Pt], rank: Rank) -> f64 {
    let (Some(a), Some(z)) = (c.first(), c.last()) else {
        return f64::NEG_INFINITY;
    };
    c.iter()
        .map(|p| match rank {
            Rank::Change => (p.mean - a.mean).abs() - p.sd,
            Rank::Bend if z.t > a.t => {
                let line = a.mean + (z.mean - a.mean) * (p.t - a.t) / (z.t - a.t);
                (p.mean - line).abs() - p.sd
            }
            Rank::Bend => f64::NEG_INFINITY,
        })
        .fold(f64::NEG_INFINITY, f64::max)
}

/// Pooled log posterior of the length-scale on a log grid around the fitted
/// value, all other hyperparameters at their fitted values: Σ log marginal
/// likelihood over the series the fit used, plus the log prior on log ℓ.
fn profile(b: &Bundle, series: &[Series]) -> BoxResult<(Vec<f64>, Vec<f64>)> {
    let data: Vec<_> = series
        .iter()
        .filter(|s| s.n_distinct_times >= 2)
        .map(|s| &s.data)
        .collect();
    let objective = |l: f64| -> BoxResult<f64> {
        let h = Hyper {
            length_scale: l,
            ..b.hyper
        };
        let parts: Vec<f64> = data
            .par_iter()
            .map(|s| log_marginal_likelihood_rep(s, h, b.rep, b.mean).map(|r| r.0))
            .collect::<std::result::Result<_, _>>()?;
        let lp = b
            .prior
            .map_or(0.0, |(mu, sd)| -0.5 * ((l.ln() - mu) / sd).powi(2));
        Ok(parts.iter().sum::<f64>() + lp)
    };
    let l0 = b.hyper.length_scale;
    let at_fit = objective(l0)?;
    let n = 61;
    let ls: Vec<f64> = (0..n)
        .map(|i| l0 * (30f64).powf(2.0 * i as f64 / (n - 1) as f64 - 1.0))
        .collect();
    let d = ls
        .iter()
        .map(|&l| Ok(objective(l)? - at_fit))
        .collect::<BoxResult<Vec<f64>>>()?;
    Ok((ls, d))
}

/// `<stem>.<ext>`, keeping any dots in the stem.
fn ext(stem: &Path, e: &str) -> PathBuf {
    let mut s = stem.as_os_str().to_owned();
    s.push(".");
    s.push(e);
    PathBuf::from(s)
}

fn value_label(v: ValueType) -> &'static str {
    match v {
        ValueType::Log2Intensity => "log2 intensity",
        ValueType::Log2Ratio => "log2 ratio",
        ValueType::Log2Fc => "log2 fold change",
    }
}

/// Draws a bundle written by `ptmcurve smooth` (or [`crate::bundle::write_bundle`]):
/// writes `<out_stem>.svg`, `<out_stem>.pdf` and `<out_stem>.html`.
///
/// Fails, writing nothing, if the bundle's fitted curves are not reproduced
/// to 1e-8, if the bundle is hierarchical, or if a named site or condition
/// has no smoothed series.
pub fn plot_bundle(bundle: &Path, out_stem: &Path, opts: &PlotOptions) -> Result<PlotReport> {
    run(bundle, out_stem, opts).map_err(|e| Error::Plot(e.to_string()))
}

fn run(dir: &Path, out: &Path, opts: &PlotOptions) -> BoxResult<PlotReport> {
    let b = read_bundle(dir)?;
    let series = b.ds.series();
    let by_key: BTreeMap<&SeriesKey, &Series> = series.iter().map(|s| (&s.key, s)).collect();
    let conditions: Vec<String> = if opts.conditions.is_empty() {
        series
            .iter()
            .map(|s| s.key.condition.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect()
    } else {
        opts.conditions.clone()
    };
    let key = |site: &str, c: &str| SeriesKey {
        site_id: site.to_string(),
        condition: c.to_string(),
    };

    let mut eligible = 0;
    let sites: Vec<String> = if opts.sites.is_empty() {
        let all: BTreeSet<&str> = series.iter().map(|s| s.key.site_id.as_str()).collect();
        let mut ranked: Vec<(f64, &str)> = all
            .into_iter()
            .filter(|site| {
                conditions.iter().all(|c| {
                    by_key.get(&key(site, c)).is_some_and(|s| {
                        s.n_distinct_times >= opts.min_times.max(2)
                            && b.curves.contains_key(&key(site, c))
                    })
                })
            })
            .map(|site| {
                let sc = conditions
                    .iter()
                    .map(|c| {
                        b.curves
                            .get(&key(site, c))
                            .map_or(f64::NEG_INFINITY, |cu| score(cu, opts.rank))
                    })
                    .fold(f64::NEG_INFINITY, f64::max);
                (sc, site)
            })
            .collect();
        ranked.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(y.1)));
        eligible = ranked.len();
        ranked
            .iter()
            .take(opts.top)
            .map(|r| r.1.to_string())
            .collect()
    } else {
        opts.sites.clone()
    };
    if sites.is_empty() {
        return Err("no site to plot".into());
    }

    let unit = &b.meta.time_unit;
    // ℓ lives on the smoothing axis: time, or log(time + offset) under a warp.
    let ell_unit = match b.meta.warp {
        Warp::Log { offset } => format!("on log(t + {offset} {unit})"),
        Warp::Identity => unit.to_string(),
    };
    let log_time = match (opts.time_axis, b.meta.warp) {
        (TimeAxis::Log(off), _) => Some(off),
        (TimeAxis::Auto, Warp::Log { offset }) => Some(offset),
        _ => None,
    };
    let fitted = b.hyper.length_scale;
    let multi = !opts.length_scales.is_empty();
    let scales: Vec<Option<f64>> = std::iter::once(None)
        .chain(opts.length_scales.iter().map(|&l| Some(l)))
        .collect();
    let mut panels = Vec::new();
    let mut worst = 0.0f64;
    for site in &sites {
        for &ls in &scales {
            let id = match (multi, ls) {
                (false, _) => site.clone(),
                (true, None) => format!("{site} · ℓ = {fitted:.3} {ell_unit} (fitted)"),
                (true, Some(l)) => format!("{site} · ℓ = {l} {ell_unit} (fixed)"),
            };
            let mut p = Panel {
                id,
                length_scale: ls.unwrap_or(fitted),
                curves: BTreeMap::new(),
                obs: BTreeMap::new(),
                series: BTreeMap::new(),
            };
            for c in &conditions {
                let k = key(site, c);
                let s = by_key
                    .get(&k)
                    .ok_or_else(|| format!("no series for site {site} in condition {c}"))?;
                let table = b.curves.get(&k).ok_or_else(|| {
                    format!("no curve for site {site} in condition {c} (not smoothable?)")
                })?;
                let t: Vec<f64> = table.iter().map(|p| p.t).collect();
                let fit = curve(&b, s, fitted, &t)?;
                for (x, y) in table.iter().zip(&fit) {
                    worst = worst.max((x.mean - y.mean).abs()).max((x.sd - y.sd).abs());
                }
                let cu = match ls {
                    None => table.clone(),
                    Some(l) => curve(&b, s, l, &t)?,
                };
                p.curves.insert(c.clone(), cu);
                p.obs.insert(
                    c.clone(),
                    s.times
                        .iter()
                        .zip(&s.data.y)
                        .map(|(&t, &y)| Obs { t, y })
                        .collect(),
                );
                p.series.insert(
                    c.clone(),
                    SeriesInput {
                        u: s.data.u.clone(),
                        y: s.data.y.clone(),
                        v: s.data.obs_var.clone(),
                        b: if s.data.bio.is_empty() {
                            vec![-1.0; s.data.len()]
                        } else {
                            s.data.bio.iter().map(|&x| x as f64).collect()
                        },
                        e: if s.data.tech.is_empty() {
                            vec![-1.0; s.data.len()]
                        } else {
                            s.data.tech.iter().map(|&x| x as f64).collect()
                        },
                    },
                );
            }
            panels.push(p);
        }
    }
    if worst > CHECK_TOL {
        return Err(format!(
            "the bundle's curves are not reproduced (max difference {worst:.2e} > {CHECK_TOL:e}); not plotting"
        )
        .into());
    }

    let kernel = b.hyper.kernel;
    let title = match b.scale {
        ScaleMode::Ml => format!(
            "{}: {}, fitted ℓ = {fitted:.3} {ell_unit}",
            b.meta.dataset_id,
            kernel.label()
        ),
        ScaleMode::ClosedForm => format!(
            "{}: {}, fitted ℓ = {fitted:.3} {ell_unit}, closed-form scale per series (experimental)",
            b.meta.dataset_id,
            kernel.label()
        ),
    };
    let columns = if multi { scales.len() } else { opts.columns };
    if let Some(off) = log_time {
        let first = panels
            .iter()
            .flat_map(|p| {
                let c = p.curves.values().flatten().map(|q| q.t);
                c.chain(p.obs.values().flatten().map(|o| o.t))
            })
            .fold(f64::INFINITY, f64::min);
        if !(off > 0.0 && first + off > 0.0) {
            return Err(format!(
                "log time axis with offset {off}: need an offset > 0 with time + offset > 0 (earliest time {first})"
            )
            .into());
        }
    }
    let labels = figure::Labels {
        x: match log_time {
            Some(off) => format!("log10(time + {off} {unit})"),
            None => format!("time ({unit})"),
        },
        y: value_label(b.meta.value_type).to_string(),
    };
    if let Some(parent) = out.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::create_dir_all(parent)?;
    }
    let (svg, pdf, html_path) = (ext(out, "svg"), ext(out, "pdf"), ext(out, "html"));
    figure::write(
        &panels,
        &conditions,
        columns,
        &labels,
        log_time,
        (&svg, &pdf),
    )?;

    // The slider's pooled profile and refit assume the pooled scale; a
    // closed_form bundle gets the static figure only.
    let slider = opts.slider && !multi && b.scale == ScaleMode::Ml;
    let prof = if slider {
        Some(profile(&b, &series)?)
    } else {
        None
    };
    let view = html::View {
        title: &title,
        time_unit: unit,
        ell_unit: &ell_unit,
        log_time,
        value_label: &labels.y,
        conditions: &conditions,
        kernel: KernelKind::ALL
            .iter()
            .position(|&k| k == kernel)
            .expect("kind is in ALL") as u32,
        kernel_label: kernel.label(),
        mean_constant: b.mean == MeanModel::Constant,
        warp_offset: match b.meta.warp {
            Warp::Log { offset } => offset,
            Warp::Identity => 0.0,
        },
        hyper: [
            fitted,
            b.hyper.signal_var,
            b.hyper.noise_var,
            b.rep.bio_var,
            b.rep.tech_var,
        ],
        n_series: series.iter().filter(|s| s.n_distinct_times >= 2).count(),
        profile: prof,
        panels: &panels,
    };
    html::write(
        &view,
        &std::fs::read_to_string(&svg)?,
        slider.then_some(WASM),
        &html_path,
    )?;
    Ok(PlotReport {
        svg,
        pdf,
        html: html_path,
        sites,
        eligible,
        max_difference: worst,
    })
}
