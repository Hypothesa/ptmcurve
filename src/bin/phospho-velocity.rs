//! Command-line interface (feature `cli`).

use std::path::PathBuf;

use clap::{Parser, Subcommand, ValueEnum};
use phospho_velocity::data::{Dataset, DatasetMeta, ValueType, Warp};
use phospho_velocity::gp::{Hyper, MeanModel};
use phospho_velocity::maxquant::{self, AdapterOptions, ValueTransform};
use phospho_velocity::smooth::{HyperMode, SmoothOptions, smooth};

#[derive(Parser)]
#[command(
    version,
    about = "Smooth sparse phosphoproteomics time series with honest uncertainty"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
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

#[derive(Subcommand)]
enum Cmd {
    /// Smooth a long table and write an output bundle.
    Smooth {
        /// Long table (CSV, or TSV for .tsv/.txt): site_id, condition, replicate, time, value[, sigma].
        #[arg(long)]
        input: PathBuf,
        /// Output bundle directory.
        #[arg(long)]
        out: PathBuf,
        /// What the value column is.
        #[arg(long, value_enum)]
        value_type: VT,
        /// Unit of the time column.
        #[arg(long)]
        time_unit: String,
        /// Dataset identifier recorded in the provenance.
        #[arg(long, default_value = "unnamed")]
        dataset_id: String,
        /// Apply u = ln(t + OFFSET) before the GP.
        #[arg(long)]
        log_warp_offset: Option<f64>,
        /// Override the mean model implied by --value-type.
        #[arg(long, value_enum)]
        mean_model: Option<MM>,
        /// Comma-separated grid times; default 50 points over the observed range.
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
        /// RNG seed.
        #[arg(long, default_value_t = 0)]
        seed: u64,
        /// Fixed hyperparameters "length_scale,signal_var,noise_var" (skips the pooled fit).
        #[arg(long, value_delimiter = ',', num_args = 3)]
        fixed_hyper: Option<Vec<f64>>,
        /// Also fit parametric shape families (comparison, shapes.csv).
        #[arg(long)]
        shapes: bool,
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
        /// Posterior draws kept for curve averaging.
        #[arg(long, default_value_t = 100)]
        keep_draws: usize,
    },
    /// Convert a MaxQuant Phospho (STY)Sites.txt into a long table using a sample sheet.
    Maxquant {
        /// MaxQuant sites table.
        #[arg(long)]
        input: PathBuf,
        /// Sample sheet with columns: column, condition, replicate, time.
        #[arg(long)]
        sample_sheet: PathBuf,
        /// Output long table (.csv or .tsv). A <out>.report.json is written next to it.
        #[arg(long)]
        out: PathBuf,
        /// Use values as is instead of log2.
        #[arg(long)]
        no_log2: bool,
        /// Drop sites with Localization prob below this value.
        #[arg(long)]
        min_localization_prob: Option<f64>,
    },
}

#[cfg(feature = "bayes")]
fn hierarchical_mode(
    num_tune: u64,
    num_draws: u64,
    num_chains: u64,
    keep_draws: usize,
    seed: u64,
) -> Result<HyperMode, Box<dyn std::error::Error>> {
    Ok(HyperMode::Hierarchical(
        phospho_velocity::bayes::BayesOptions {
            num_tune,
            num_draws,
            num_chains,
            keep_draws,
            seed,
            ..Default::default()
        },
    ))
}

#[cfg(not(feature = "bayes"))]
fn hierarchical_mode(
    _: u64,
    _: u64,
    _: u64,
    _: usize,
    _: u64,
) -> Result<HyperMode, Box<dyn std::error::Error>> {
    Err("--hierarchical needs phospho-velocity built with the `bayes` feature".into())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::try_from_default_env().unwrap_or_else(|_| "info".into()),
        )
        .with_writer(std::io::stderr)
        .init();
    match Cli::parse().cmd {
        Cmd::Smooth {
            input,
            out,
            value_type,
            time_unit,
            dataset_id,
            log_warp_offset,
            mean_model,
            grid,
            extrapolate,
            samples,
            covariance,
            seed,
            fixed_hyper,
            shapes,
            hierarchical,
            num_tune,
            num_draws,
            num_chains,
            keep_draws,
        } => {
            let meta = DatasetMeta {
                dataset_id,
                time_unit,
                value_type: match value_type {
                    VT::Log2Intensity => ValueType::Log2Intensity,
                    VT::Log2Ratio => ValueType::Log2Ratio,
                    VT::Log2Fc => ValueType::Log2Fc,
                },
                warp: log_warp_offset.map_or(Warp::Identity, |offset| Warp::Log { offset }),
            };
            let ds = Dataset::read_table(&input, meta)?;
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
                    }),
                    (None, true) => {
                        hierarchical_mode(num_tune, num_draws, num_chains, keep_draws, seed)?
                    }
                    (None, false) => HyperMode::default(),
                },
                n_samples: samples,
                keep_covariance: covariance,
                seed,
                shapes,
                ..Default::default()
            };
            let res = smooth(&ds, &opts)?;
            phospho_velocity::bundle::write_bundle(&out, &ds, &res)?;
            let n_ns = res.series.iter().filter(|s| s.not_smoothable).count();
            let n_c = res.series.iter().filter(|s| s.constrained).count();
            tracing::info!(
                series = res.series.len(),
                not_smoothable = n_ns,
                constrained = n_c,
                hyper = ?res.hyper,
                "wrote bundle to {}",
                out.display()
            );
        }
        Cmd::Maxquant {
            input,
            sample_sheet,
            out,
            no_log2,
            min_localization_prob,
        } => {
            let sheet = maxquant::read_sample_sheet(&sample_sheet)?;
            let opts = AdapterOptions {
                transform: if no_log2 {
                    ValueTransform::Identity
                } else {
                    ValueTransform::Log2
                },
                min_localization_prob,
            };
            let (obs, report) = maxquant::read_sites(&input, &sheet, &opts)?;
            maxquant::write_long_table(&out, &obs)?;
            let mut rp = out.clone().into_os_string();
            rp.push(".report.json");
            serde_json::to_writer_pretty(std::fs::File::create(&rp)?, &report)?;
            tracing::info!(
                sites = report.n_sites,
                observations = report.n_observations,
                missing = report.n_missing,
                contaminant = report.n_contaminant,
                reverse = report.n_reverse,
                "wrote {}",
                out.display()
            );
        }
    }
    Ok(())
}
