//! Does the smoother invent dynamics? Smooth every series of a long table
//! (log2 fold changes against t0) on its observed times only, and count the
//! series whose 90 % band for the curve, or for its velocity, excludes 0 at
//! some observed time after t0. Run on a no-stimulus control and on the
//! stimulated series restricted to the same time points, and compare with
//! the raw share of series with a ≥ 2-fold change.

use std::path::PathBuf;

use clap::Parser;
use phospho_velocity::data::{Dataset, DatasetMeta, ValueType, Warp};
use phospho_velocity::smooth::{SmoothOptions, smooth};

#[derive(Parser)]
struct Args {
    /// Long table with value_type log2_fc.
    input: PathBuf,
    #[arg(long)]
    id: String,
    /// Keep only these times (e.g. the control's time points).
    #[arg(long, value_delimiter = ',')]
    times: Option<Vec<f64>>,
    #[arg(long)]
    out: PathBuf,
}

const Z90: f64 = 1.644_853_626_951_472_2;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a = Args::parse();
    let mut ds = Dataset::read_table(
        &a.input,
        DatasetMeta {
            dataset_id: a.id.clone(),
            time_unit: "min".into(),
            value_type: ValueType::Log2Fc,
            warp: Warp::Identity,
        },
    )?;
    if let Some(t) = &a.times {
        ds.observations.retain(|o| t.contains(&o.time));
    }
    let mut times: Vec<f64> = ds.observations.iter().map(|o| o.time).collect();
    times.sort_by(|x, y| x.partial_cmp(y).unwrap());
    times.dedup();
    let res = smooth(
        &ds,
        &SmoothOptions {
            grid: Some(times.clone()),
            ..Default::default()
        },
    )?;
    let series = ds.series();
    let (mut n, mut curve, mut vel, mut raw2) = (0usize, 0usize, 0usize, 0usize);
    for (s, r) in series.iter().zip(&res.series) {
        if r.not_smoothable {
            continue;
        }
        n += 1;
        let after0 = |j: usize| r.time[j] > 0.0;
        curve +=
            usize::from((0..r.time.len()).any(|j| after0(j) && r.mean[j].abs() > Z90 * r.sd[j]));
        vel += usize::from(
            (0..r.time.len())
                .any(|j| after0(j) && r.velocity_mean[j].abs() > Z90 * r.velocity_sd[j]),
        );
        raw2 += usize::from(s.data.y.iter().any(|y| y.abs() >= 1.0));
    }
    let share = |k: usize| k as f64 / n as f64;
    let report = serde_json::json!({
        "dataset": a.id,
        "times": times,
        "n_series_smoothed": n,
        "hyper": res.hyper,
        "hyper_fit": res.hyper_fit,
        "share_curve_band_excludes_0": share(curve),
        "share_velocity_band_excludes_0": share(vel),
        "share_raw_abs_log2fc_ge_1": share(raw2),
    });
    println!("{}", serde_json::to_string_pretty(&report)?);
    std::fs::write(&a.out, serde_json::to_string_pretty(&report)?)?;
    Ok(())
}
