//! Command-line interface (feature `cli`).

use std::path::{Path, PathBuf};

mod progress;

use clap::{Args, Parser, Subcommand, ValueEnum};
use ptmcurve::data::{Dataset, DatasetMeta, ValueType, Warp};
use ptmcurve::gp::{Hyper, MeanModel};
use ptmcurve::identifiers::{EntityKind, Identifiers};
use ptmcurve::kernel::KernelKind;
use ptmcurve::smooth::{HyperMode, ScaleMode, SmoothOptions, smooth_with_progress};
use ptmcurve::{design, ingest};

type BoxResult<T> = Result<T, Box<dyn std::error::Error>>;

#[derive(Parser)]
#[command(
    version,
    about = "Smooth curves with calibrated uncertainty for sparse PTM time series"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
    /// Only warnings and errors; no progress display (`RUST_LOG` still overrides the log level).
    #[arg(long, short, global = true)]
    quiet: bool,
    /// Progress display on stderr: bars (only when stderr is a terminal), JSON lines, or none.
    #[arg(long, value_enum, default_value = "auto", global = true)]
    progress: progress::Mode,
}

#[derive(Clone, Copy, ValueEnum)]
#[allow(clippy::enum_variant_names)]
enum VT {
    Log2Intensity,
    Log2Ratio,
    Log2Fc,
}

#[derive(Clone, Copy, ValueEnum)]
enum MM {
    Zero,
    Constant,
}

#[derive(Args)]
struct DesignArgs {
    /// Design file: SDRF-Proteomics, or a table with sample, condition, replicate, time, time_unit (one unit per file; times are converted to minutes).
    /// Default: an *.sdrf.tsv next to the input, else inferred from unambiguous sample names.
    #[arg(long)]
    design: Option<PathBuf>,
}

#[derive(Subcommand)]
enum Cmd {
    /// Report the detected tool and version, sites and samples, dropped rows and the design.
    Inspect {
        /// Quantified output of any supported tool.
        file: PathBuf,
        #[command(flatten)]
        design: DesignArgs,
    },
    /// Convert a quantified file to the canonical long table (+ <out>.provenance.json).
    Convert {
        /// Quantified output of any supported tool.
        file: PathBuf,
        /// Output CSV.
        #[arg(long)]
        out: PathBuf,
    },
    /// Write the entity table for `ptmweave map --key site_id` (site_id,
    /// protein, gene, residue, position, ptm; one row per site). Give the
    /// result to `smooth --id-map`.
    Entities {
        /// The same input as for `smooth`.
        #[arg(long)]
        input: PathBuf,
        /// What site_id names: ptm_site (default), protein or transcript.
        #[arg(long, default_value = "ptm_site", value_parser = parse_entity_kind)]
        entity_kind: EntityKind,
        /// Output CSV.
        #[arg(long)]
        out: PathBuf,
    },
    /// Smooth and write an output bundle.
    Smooth {
        /// Quantified output of any supported tool, or a long table with
        /// site_id, condition, replicate, time, value[, sigma, …] (value type and
        /// time unit from --value-type and --time-unit, or from columns of those names).
        #[arg(long)]
        input: PathBuf,
        #[command(flatten)]
        design: DesignArgs,
        /// Output bundle directory.
        #[arg(long)]
        out: PathBuf,
        /// What site_id names: ptm_site (default), protein or transcript.
        #[arg(long, default_value = "ptm_site", value_parser = parse_entity_kind)]
        entity_kind: EntityKind,
        /// Canonical ids: what `ptmweave map --key site_id` wrote for `ptmcurve entities` of
        /// this input, or a CSV/TSV with site_id and any of ptm_id, protein,
        /// gene, residue, position, ptm, reason.
        #[arg(long)]
        id_map: Option<PathBuf>,
        /// Lowest localisation probability for a site to get a ptm_id.
        #[arg(long, default_value_t = ptmcurve::identifiers::DEFAULT_MIN_LOCALIZATION)]
        min_localization_prob: f64,
        /// Value type, only for a plain long table.
        #[arg(long, value_enum)]
        value_type: Option<VT>,
        /// Time unit of a plain long table: s, min, h or d (spellings such as
        /// hours are accepted). The bundle is written in minutes.
        #[arg(long)]
        time_unit: Option<String>,
        /// Dataset identifier recorded in the provenance.
        #[arg(long, default_value = "unnamed")]
        dataset_id: String,
        /// Apply u = ln(t + OFFSET) before the GP (t and OFFSET in minutes).
        #[arg(long)]
        log_warp_offset: Option<f64>,
        /// Override the mean model implied by the value type.
        #[arg(long, value_enum)]
        mean_model: Option<MM>,
        /// Comma-separated grid times; in minutes; default 50 points over the observed range.
        #[arg(long, value_delimiter = ',')]
        grid: Option<Vec<f64>>,
        /// Report grid points outside each series' observed range.
        #[arg(long)]
        extrapolate: bool,
        /// Posterior curve samples per series.
        #[arg(long, default_value_t = 0)]
        samples: usize,
        /// Write the full posterior covariance of each curve.
        #[arg(long)]
        covariance: bool,
        /// Also fit parametric shape families (comparison, shapes.csv).
        #[arg(long)]
        shapes: bool,
        /// RNG seed (posterior samples, NUTS, and the null simulations of the
        /// statistics; recorded in metadata.json).
        #[arg(long, default_value_t = 0)]
        seed: u64,
        /// Do not compute statistics (stats.csv, contrasts.csv). They are on
        /// by default.
        #[arg(long)]
        no_stats: bool,
        /// Reference time (minutes) of the contrasts f(t) - f(t_ref);
        /// default: each series' earliest observed time.
        #[arg(long)]
        ref_time: Option<f64>,
        /// Null simulations per design pattern for the log-likelihood-ratio
        /// p-values.
        #[arg(long, default_value_t = ptmcurve::stats::DEFAULT_N_SIM)]
        stats_nsim: usize,
        /// Kernel: matern52 (default), matern32 (once differentiable: velocity
        /// only), matern72, or se (squared exponential: reference, outside
        /// theory). A run-level setting; never fitted per series.
        #[arg(long, default_value = "matern52", value_parser = parse_kernel)]
        kernel: KernelKind,
        /// Per-series scale: ml (default: pooled signal and noise variances) or
        /// closed_form (EXPERIMENTAL: each series gets its own signal variance in
        /// closed form, its noise at the pooled noise-to-signal ratios; 1-2
        /// degrees of freedom at 2-3 points, no shrinkage; not with known sigma).
        #[arg(long, value_enum, default_value = "ml")]
        scale: ScaleArg,
        /// Fixed hyperparameters "length_scale,signal_var,noise_var" (skips the pooled fit).
        #[arg(long, value_name = "L,SF2,SN2", value_parser = parse_hyper3)]
        fixed_hyper: Option<[f64; 3]>,
        /// Full-Bayes hierarchical mode with NUTS (needs the `bayes` feature).
        #[arg(long, conflicts_with = "fixed_hyper")]
        hierarchical: bool,
        /// NUTS warm-up iterations per chain.
        #[arg(long, default_value_t = 500)]
        num_tune: u64,
        /// NUTS draws per chain.
        #[arg(long, default_value_t = 500)]
        num_draws: u64,
        /// NUTS chains.
        #[arg(long, default_value_t = 4)]
        num_chains: u64,
        /// Largest NUTS tree depth (at most 2^depth leapfrog steps per draw).
        #[arg(long, default_value_t = 8, value_parser = clap::value_parser!(u64).range(1..=20))]
        max_tree_depth: u64,
        /// Posterior draws kept for curve averaging.
        #[arg(long, default_value_t = 100)]
        keep_draws: usize,
        /// Do not write figures/ (curves.svg, curves.pdf, curves.html) into the bundle.
        #[arg(long)]
        no_plot: bool,
    },
    /// Draw a bundle: SVG, PDF and an HTML page with a live length-scale slider.
    Plot {
        /// Bundle directory written by `ptmcurve smooth`.
        bundle: PathBuf,
        /// Output stem: writes <OUT>.svg, <OUT>.pdf and <OUT>.html. Default: <BUNDLE>/figures/curves.
        #[arg(long)]
        out: Option<PathBuf>,
        /// Sites to plot, comma-separated. Default: the best --top sites by --rank.
        #[arg(long, value_delimiter = ',')]
        sites: Vec<String>,
        /// Number of sites when --sites is not given.
        #[arg(long, default_value_t = 12)]
        top: usize,
        /// How to rank sites when --sites is not given.
        #[arg(long, value_enum, default_value = "change")]
        rank: RankArg,
        /// Rank only sites observed at at least this many distinct times in every drawn condition.
        #[arg(long, default_value_t = 2)]
        min_times: usize,
        /// Conditions to draw, comma-separated. Default: all.
        #[arg(long, value_delimiter = ',')]
        conditions: Vec<String>,
        /// Panels per row.
        #[arg(long, default_value_t = 3)]
        columns: usize,
        /// Also draw every site at these fixed length-scales, next to the fitted
        /// one (other hyperparameters at their fitted values; no slider).
        #[arg(long, value_delimiter = ',')]
        length_scales: Vec<f64>,
        /// Draw time as log10(time + OFFSET) (time units, > 0). Default: log
        /// with the warp offset for a log-warped bundle, else linear.
        #[arg(long, value_name = "OFFSET", conflicts_with = "linear_time")]
        log_time: Option<f64>,
        /// Draw time linearly, also for a log-warped bundle.
        #[arg(long)]
        linear_time: bool,
        /// Leave the length-scale slider (and its WebAssembly module) out of the HTML.
        #[arg(long)]
        no_slider: bool,
    },
}

#[derive(Clone, Copy, ValueEnum)]
enum ScaleArg {
    /// Pooled empirical Bayes (default).
    Ml,
    /// Experimental per-series closed-form signal variance.
    #[value(name = "closed_form")]
    ClosedForm,
}

#[derive(Clone, Copy, ValueEnum)]
enum RankArg {
    /// Largest change from the first time point, beyond one posterior SD.
    Change,
    /// Largest departure from a straight line between the end points, beyond one SD.
    Bend,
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

fn inspect(file: &Path, design_path: Option<&Path>) -> BoxResult<()> {
    let ing = ingest::read(file)?;
    let design = design::resolve(&ing.samples, file, design_path);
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
    println!("{}", serde_json::to_string_pretty(&report)?);
    Ok(())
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
    let reporter = std::sync::Arc::new(progress::Reporter::new(cli.progress, cli.quiet));
    let logs = reporter.clone();
    tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::try_from_default_env()
                .unwrap_or_else(|_| (if cli.quiet { "warn" } else { "info" }).into()),
        )
        .with_writer(move || logs.log_writer())
        .with_ansi(std::io::IsTerminal::is_terminal(&std::io::stderr()))
        .init();
    let reporter = &*reporter;
    let result = run_cmd(cli.cmd, reporter);
    reporter.finish();
    result
}

fn run_cmd(cmd: Cmd, reporter: &progress::Reporter) -> BoxResult<()> {
    match cmd {
        Cmd::Inspect { file, design } => inspect(&file, design.design.as_deref())?,
        Cmd::Convert { file, out } => {
            let spin = reporter.spinner(&format!("reading {}", file.display()));
            let ing = ingest::read(&file)?;
            if let Some(s) = spin {
                s.finish_and_clear();
            }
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
        }
        Cmd::Entities {
            input,
            entity_kind,
            out,
        } => {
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
        }
        Cmd::Smooth {
            input,
            design,
            out,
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
            fixed_hyper,
            hierarchical,
            kernel,
            scale,
            num_tune,
            num_draws,
            num_chains,
            max_tree_depth,
            keep_draws,
            no_plot,
        } => {
            let warp = log_warp_offset.map_or(Warp::Identity, |offset| Warp::Log { offset });
            let (ds, input_prov, mut ids) = if is_plain_long_table(&input)? {
                let value_type = match value_type {
                    Some(vt) => match vt {
                        VT::Log2Intensity => ValueType::Log2Intensity,
                        VT::Log2Ratio => ValueType::Log2Ratio,
                        VT::Log2Fc => ValueType::Log2Fc,
                    },
                    None => {
                        let name = declared(&input, "value_type")?.ok_or(
                            "a plain long table needs --value-type or a value_type column",
                        )?;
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
                let prov = serde_json::json!({
                    "source": { "tool": "long table", "file": input.display().to_string(),
                                "sha256": ingest::sha256_file(&input)? },
                });
                // the table is read in its own unit (a time_unit column must
                // agree with it), then converted
                let mut prov = prov;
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
                let spin = reporter.spinner(&format!("reading {}", input.display()));
                let ing = ingest::read(&input)?;
                if let Some(s) = spin {
                    s.finish_and_clear();
                }
                let d = design::resolve(&ing.samples, &input, design.design.as_deref())?;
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
                mean_model: mean_model.map(|m| match m {
                    MM::Zero => MeanModel::Zero,
                    MM::Constant => MeanModel::Constant,
                }),
                hyper: match (fixed_hyper, hierarchical) {
                    (Some(v), _) => HyperMode::Fixed(Hyper {
                        length_scale: v[0],
                        signal_var: v[1],
                        noise_var: v[2],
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
                scale: match scale {
                    ScaleArg::Ml => ScaleMode::Ml,
                    ScaleArg::ClosedForm => ScaleMode::ClosedForm,
                },
                ..Default::default()
            };
            let res = smooth_with_progress(&ds, &opts, reporter)?;
            reporter.finish();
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
            let spin = (!no_stats)
                .then(|| reporter.spinner("statistics"))
                .flatten();
            let stats = ptmcurve::stats::compute(&ds, &res, &stats_opts)?;
            if let Some(s) = spin {
                s.finish_and_clear();
            }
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
            ptmcurve::bundle::write_bundle_with_ids(
                &out,
                &ds,
                &res,
                Some(&input_prov),
                &stats,
                &ids,
            )?;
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
                draw(
                    &out,
                    None,
                    &ptmcurve::plot::PlotOptions::default(),
                    reporter,
                )?;
            }
        }
        Cmd::Plot {
            bundle,
            out,
            sites,
            top,
            rank,
            min_times,
            conditions,
            columns,
            length_scales,
            log_time,
            linear_time,
            no_slider,
        } => {
            use ptmcurve::plot::{PlotOptions, Rank, TimeAxis};
            let opts = PlotOptions {
                sites,
                top,
                rank: match rank {
                    RankArg::Change => Rank::Change,
                    RankArg::Bend => Rank::Bend,
                },
                min_times,
                conditions,
                columns,
                length_scales,
                slider: !no_slider,
                time_axis: match (log_time, linear_time) {
                    (Some(off), _) => TimeAxis::Log(off),
                    (None, true) => TimeAxis::Linear,
                    (None, false) => TimeAxis::Auto,
                },
            };
            draw(&bundle, out.as_deref(), &opts, reporter)?;
        }
    }
    Ok(())
}

/// Draws `bundle` to `out` (default `<bundle>/figures/curves`) and logs what was written.
fn draw(
    bundle: &Path,
    out: Option<&Path>,
    opts: &ptmcurve::plot::PlotOptions,
    reporter: &progress::Reporter,
) -> BoxResult<()> {
    let stem = out.map_or_else(|| bundle.join("figures").join("curves"), Path::to_path_buf);
    let spin = reporter.spinner("drawing figures");
    let r = ptmcurve::plot::plot_bundle(bundle, &stem, opts);
    if let Some(s) = spin {
        s.finish_and_clear();
    }
    let r = r?;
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
    Ok(())
}

/// Parse an entity kind; the error lists the valid ones.
fn parse_entity_kind(s: &str) -> std::result::Result<EntityKind, String> {
    s.parse::<EntityKind>().map_err(|e| e.to_string())
}

/// Parse a kernel name; the error lists the valid ones.
fn parse_kernel(s: &str) -> std::result::Result<KernelKind, String> {
    s.parse::<KernelKind>().map_err(|e| e.to_string())
}

/// Parse "a,b,c" into three positive numbers.
fn parse_hyper3(s: &str) -> std::result::Result<[f64; 3], String> {
    let v: Vec<f64> = s
        .split(',')
        .map(|x| x.trim().parse::<f64>().map_err(|e| format!("{x:?}: {e}")))
        .collect::<std::result::Result<_, _>>()?;
    match v.as_slice() {
        [a, b, c] if v.iter().all(|x| x.is_finite() && *x > 0.0) => Ok([*a, *b, *c]),
        [_, _, _] => Err("all three values must be positive".into()),
        _ => Err(format!(
            "expected 3 comma-separated values, got {}",
            v.len()
        )),
    }
}
