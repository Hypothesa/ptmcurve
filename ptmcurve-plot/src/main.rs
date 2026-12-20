//! `ptmcurve-plot`: figures (SVG, PDF) and a self-contained HTML viewer for
//! a bundle written by `ptmcurve smooth`.
//!
//! The bundle is read back into a [`ptmcurve::data::Dataset`], so every
//! curve drawn at another length-scale is computed by the library's own
//! [`GpPosterior`], and the curves drawn at the fitted length-scale are
//! checked against the bundle's `curves.csv` before anything is written.
//! See `README.md` in this directory.

mod figure;
mod html;

use clap::{Parser, ValueEnum};
use ptmcurve::data::{Dataset, DatasetMeta, Observation, Series, SeriesKey, ValueType, Warp};
use ptmcurve::gp::{GpPosterior, Hyper, MeanModel, ReplicateNoise, log_marginal_likelihood_rep};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

type BoxResult<T> = Result<T, Box<dyn std::error::Error>>;

/// Largest allowed difference between `curves.csv` and the recomputed curve.
const CHECK_TOL: f64 = 1e-8;

#[derive(Parser)]
#[command(
    version,
    about = "Figures (SVG, PDF) and a self-contained HTML viewer for a ptmcurve bundle"
)]
struct Cli {
    /// Bundle directory written by `ptmcurve smooth`.
    bundle: PathBuf,
    /// Output stem: writes <OUT>.svg, <OUT>.pdf and <OUT>.html.
    #[arg(long)]
    out: PathBuf,
    /// Sites to plot, comma-separated. Default: the best --top sites by --rank.
    #[arg(long, value_delimiter = ',')]
    sites: Vec<String>,
    /// Number of sites when --sites is not given.
    #[arg(long, default_value_t = 12)]
    top: usize,
    /// How to rank sites when --sites is not given.
    #[arg(long, value_enum, default_value = "change")]
    rank: Rank,
    /// Rank only sites observed at at least this many distinct times in every plotted condition.
    #[arg(long, default_value_t = 2)]
    min_times: usize,
    /// Conditions to draw, comma-separated. Default: all.
    #[arg(long, value_delimiter = ',')]
    conditions: Vec<String>,
    /// Panels per row.
    #[arg(long, default_value_t = 3)]
    columns: usize,
    /// Also draw every site at these fixed length-scales (time units), next to
    /// the fitted one; all other hyperparameters stay at their fitted values.
    #[arg(long, value_delimiter = ',')]
    length_scales: Vec<f64>,
    /// `ptmcurve-wasm` module to embed: adds a length-scale control to the HTML.
    #[arg(long)]
    wasm: Option<PathBuf>,
    /// Draw time on a log axis, as log10(time + OFFSET) (time units, > 0).
    /// Useful for uneven designs such as 0, 10, 45 min and 24 h. The HTML
    /// viewer labels the ticks in time units, at the observed time points.
    #[arg(long, value_name = "OFFSET")]
    log_time: Option<f64>,
}

#[derive(Clone, Copy, ValueEnum)]
enum Rank {
    /// Largest change from the first time point, beyond one posterior SD.
    Change,
    /// Largest departure from a straight line between the end points, beyond one SD.
    Bend,
}

/// One point of a curve table.
#[derive(Clone, Copy, serde::Serialize)]
pub struct Pt {
    pub t: f64,
    pub mean: f64,
    pub sd: f64,
}

/// One observation.
#[derive(Clone, Copy, serde::Serialize)]
pub struct Obs {
    pub t: f64,
    pub y: f64,
}

/// Inputs of one series' posterior, for the WebAssembly module.
#[derive(serde::Serialize)]
pub struct SeriesInput {
    u: Vec<f64>,
    y: Vec<f64>,
    v: Vec<f64>,
    b: Vec<f64>,
    e: Vec<f64>,
}

/// One panel: a site at one length-scale.
#[derive(serde::Serialize)]
pub struct Panel {
    pub id: String,
    pub length_scale: f64,
    pub curves: BTreeMap<String, Vec<Pt>>,
    pub obs: BTreeMap<String, Vec<Obs>>,
    pub series: BTreeMap<String, SeriesInput>,
}

/// What the figure and the viewer need from a bundle.
pub struct Bundle {
    pub meta: DatasetMeta,
    pub ds: Dataset,
    pub hyper: Hyper,
    pub rep: ReplicateNoise,
    pub mean: MeanModel,
    /// Normal prior on log length-scale (mean, SD), if the fit used one.
    pub prior: Option<(f64, f64)>,
    pub curves: BTreeMap<SeriesKey, Vec<Pt>>,
}

fn num(s: &str) -> BoxResult<f64> {
    Ok(if s.is_empty() { f64::NAN } else { s.parse()? })
}

fn read_bundle(dir: &Path) -> BoxResult<Bundle> {
    let m: serde_json::Value =
        serde_json::from_reader(std::fs::File::open(dir.join("metadata.json"))?)?;
    let meta: DatasetMeta = serde_json::from_value(m["dataset"].clone())?;
    let hyper: Hyper = serde_json::from_value(m["hyper"].clone())?;
    let mean: MeanModel = serde_json::from_value(m["mean_model"].clone())?;
    let rep: ReplicateNoise = match m["hyper_fit"]["replicate_noise"].clone() {
        serde_json::Value::Null => ReplicateNoise::default(),
        v => serde_json::from_value(v)?,
    };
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
        curves,
    })
}

/// Posterior mean and SD of one series at times `t`, as `ptmcurve smooth` computes them.
fn curve(b: &Bundle, s: &Series, h: Hyper, t: &[f64]) -> BoxResult<Vec<Pt>> {
    let post = GpPosterior::fit_rep(&s.data, h, b.rep, b.mean)?;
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
            .collect::<Result<_, _>>()?;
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

fn main() -> std::process::ExitCode {
    match run() {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            std::process::ExitCode::FAILURE
        }
    }
}

fn run() -> BoxResult<()> {
    let cli = Cli::parse();
    let b = read_bundle(&cli.bundle)?;
    let series = b.ds.series();
    let by_key: BTreeMap<&SeriesKey, &Series> = series.iter().map(|s| (&s.key, s)).collect();
    let conditions: Vec<String> = if cli.conditions.is_empty() {
        series
            .iter()
            .map(|s| s.key.condition.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect()
    } else {
        cli.conditions.clone()
    };
    let key = |site: &str, c: &str| SeriesKey {
        site_id: site.to_string(),
        condition: c.to_string(),
    };

    let sites: Vec<String> = if cli.sites.is_empty() {
        let all: BTreeSet<&str> = series.iter().map(|s| s.key.site_id.as_str()).collect();
        let mut ranked: Vec<(f64, &str)> = all
            .into_iter()
            .filter(|site| {
                conditions.iter().all(|c| {
                    by_key
                        .get(&key(site, c))
                        .is_some_and(|s| s.n_distinct_times >= cli.min_times.max(2))
                })
            })
            .map(|site| {
                let sc = conditions
                    .iter()
                    .map(|c| {
                        b.curves
                            .get(&key(site, c))
                            .map_or(f64::NEG_INFINITY, |cu| score(cu, cli.rank))
                    })
                    .fold(f64::NEG_INFINITY, f64::max);
                (sc, site)
            })
            .collect();
        ranked.sort_by(|x, y| y.0.total_cmp(&x.0).then(x.1.cmp(y.1)));
        eprintln!(
            "{} eligible sites; plotting the best {}",
            ranked.len(),
            cli.top.min(ranked.len())
        );
        ranked
            .iter()
            .take(cli.top)
            .map(|r| r.1.to_string())
            .collect()
    } else {
        cli.sites.clone()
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
    let fitted = b.hyper.length_scale;
    let multi = !cli.length_scales.is_empty();
    let scales: Vec<Option<f64>> = std::iter::once(None)
        .chain(cli.length_scales.iter().map(|&l| Some(l)))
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
                let fit = curve(&b, s, b.hyper, &t)?;
                for (x, y) in table.iter().zip(&fit) {
                    worst = worst.max((x.mean - y.mean).abs()).max((x.sd - y.sd).abs());
                }
                let cu = match ls {
                    None => table.clone(),
                    Some(l) => curve(
                        &b,
                        s,
                        Hyper {
                            length_scale: l,
                            ..b.hyper
                        },
                        &t,
                    )?,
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
    eprintln!("recomputed fitted curves vs curves.csv: max |difference| {worst:.2e}");
    if worst > CHECK_TOL {
        return Err(format!(
            "the bundle's curves are not reproduced (max difference {worst:.2e} > {CHECK_TOL:e}); not plotting"
        )
        .into());
    }

    let title = format!("{}: fitted ℓ = {fitted:.3} {ell_unit}", b.meta.dataset_id);
    let columns = if multi { scales.len() } else { cli.columns };
    if let Some(off) = cli.log_time {
        let first = panels
            .iter()
            .flat_map(|p| {
                let c = p.curves.values().flatten().map(|q| q.t);
                c.chain(p.obs.values().flatten().map(|o| o.t))
            })
            .fold(f64::INFINITY, f64::min);
        if !(off > 0.0 && first + off > 0.0) {
            return Err(format!("--log-time {off}: need an offset > 0 with time + offset > 0 (earliest time {first})").into());
        }
    }
    let labels = figure::Labels {
        x: match cli.log_time {
            Some(off) => format!("log10(time + {off} {unit})"),
            None => format!("time ({unit})"),
        },
        y: value_label(b.meta.value_type).to_string(),
    };
    let svg_path = ext(&cli.out, "svg");
    figure::write(
        &panels,
        &conditions,
        columns,
        &labels,
        cli.log_time,
        (&svg_path, &ext(&cli.out, "pdf")),
    )?;

    let wasm = cli.wasm.as_deref().map(std::fs::read).transpose()?;
    let prof = match (&wasm, multi) {
        (Some(_), false) => Some(profile(&b, &series)?),
        _ => None,
    };
    let view = html::View {
        title: &title,
        time_unit: unit,
        ell_unit: &ell_unit,
        log_time: cli.log_time,
        value_label: &labels.y,
        conditions: &conditions,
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
        &std::fs::read_to_string(&svg_path)?,
        if multi { None } else { wasm.as_deref() },
        &ext(&cli.out, "html"),
    )?;
    eprintln!(
        "wrote {}, {} and {}",
        svg_path.display(),
        ext(&cli.out, "pdf").display(),
        ext(&cli.out, "html").display()
    );
    Ok(())
}
