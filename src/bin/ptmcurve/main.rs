//! Command-line interface (feature `cli`).

use std::path::PathBuf;

mod progress;

use clap::{Args, Parser, Subcommand, ValueEnum};
use ptmcurve::data::ValueType;
use ptmcurve::gp::MeanModel;
use ptmcurve::identifiers::EntityKind;
use ptmcurve::kernel::KernelKind;
use ptmcurve::pipeline;
use ptmcurve::smooth::{NoiseMode, ScaleMode};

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
        /// Noise model: pooled (default: one noise level per dataset) or
        /// per_series (OPT-IN: each series' noise terms scaled by a factor from
        /// its own replicate spread, shrunk to the pooled level; signal variance
        /// and length-scale stay pooled; no statistics; not with known sigma,
        /// closed_form or --hierarchical).
        #[arg(long, value_enum, default_value = "pooled")]
        noise: NoiseArg,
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
enum NoiseArg {
    /// One pooled noise level per dataset (default).
    Pooled,
    /// Opt-in: a noise factor per series, shrunk to the pooled level.
    #[value(name = "per_series")]
    PerSeries,
}

#[derive(Clone, Copy, ValueEnum)]
enum RankArg {
    /// Largest change from the first time point, beyond one posterior SD.
    Change,
    /// Largest departure from a straight line between the end points, beyond one SD.
    Bend,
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
        Cmd::Inspect { file, design } => {
            let report = pipeline::inspect(&file, design.design.as_deref())?;
            println!("{}", serde_json::to_string_pretty(&report)?);
        }
        Cmd::Convert { file, out } => {
            pipeline::convert(&file, &out, reporter)?;
        }
        Cmd::Entities {
            input,
            entity_kind,
            out,
        } => {
            pipeline::entities(&input, entity_kind, &out)?;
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
            noise,
            num_tune,
            num_draws,
            num_chains,
            max_tree_depth,
            keep_draws,
            no_plot,
        } => {
            let req = pipeline::SmoothRequest {
                input,
                out,
                design: design.design,
                entity_kind,
                id_map,
                min_localization_prob,
                value_type: value_type.map(|vt| match vt {
                    VT::Log2Intensity => ValueType::Log2Intensity,
                    VT::Log2Ratio => ValueType::Log2Ratio,
                    VT::Log2Fc => ValueType::Log2Fc,
                }),
                time_unit,
                dataset_id,
                log_warp_offset,
                mean_model: mean_model.map(|m| match m {
                    MM::Zero => MeanModel::Zero,
                    MM::Constant => MeanModel::Constant,
                }),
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
                scale: match scale {
                    ScaleArg::Ml => ScaleMode::Ml,
                    ScaleArg::ClosedForm => ScaleMode::ClosedForm,
                },
                noise: match noise {
                    NoiseArg::Pooled => NoiseMode::Pooled,
                    NoiseArg::PerSeries => NoiseMode::PerSeries,
                },
                fixed_hyper,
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
            pipeline::smooth(&req, reporter)?;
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
            pipeline::draw(&bundle, out.as_deref(), &opts, reporter)?;
        }
    }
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
