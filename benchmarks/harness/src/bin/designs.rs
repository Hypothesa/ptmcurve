//! Design audit of one dataset (statistics brief, step 1): series, distinct
//! times per series, series with within-time replicates (residual df > 0),
//! value type, and the number of distinct design patterns (times, known
//! variances and replicate labels), which bounds the null simulations the
//! statistics need.

use std::collections::{BTreeMap, HashSet};

use clap::Parser;
use ptmcurve_bench::load::{DataArgs, load};

#[derive(Parser)]
struct Args {
    #[command(flatten)]
    data: DataArgs,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a = Args::parse();
    let (ds, _) = load(&a.data)?;
    let series = ds.series();
    let mut by_times: BTreeMap<usize, usize> = BTreeMap::new();
    let (mut n_resid, mut n_smooth, mut n_sigma) = (0usize, 0usize, 0usize);
    let mut patterns: HashSet<Vec<u64>> = HashSet::new();
    let mut d_total = 0usize;
    for s in &series {
        *by_times.entry(s.n_distinct_times).or_default() += 1;
        // residual df: sum over times of (n_t - 1)
        let mut per_t: BTreeMap<u64, usize> = BTreeMap::new();
        for t in &s.times {
            *per_t.entry(t.to_bits()).or_default() += 1;
        }
        let d: usize = per_t.values().map(|&n| n - 1).sum();
        if d > 0 {
            n_resid += 1;
        }
        d_total += d;
        if s.data.obs_var.iter().any(|&v| v > 0.0) {
            n_sigma += 1;
        }
        if s.n_distinct_times >= 2 {
            n_smooth += 1;
            let mut key: Vec<u64> = s.data.u.iter().map(|u| u.to_bits()).collect();
            key.push(u64::MAX);
            key.extend(s.data.obs_var.iter().map(|v| v.to_bits()));
            key.push(u64::MAX);
            key.extend(s.data.bio.iter().map(|&b| b as u64));
            key.push(u64::MAX);
            key.extend(s.data.tech.iter().map(|&b| b as u64));
            patterns.insert(key);
        }
    }
    let out = serde_json::json!({
        "dataset": ds.meta.dataset_id,
        "value_type": ds.meta.value_type,
        "mean_model": ds.meta.value_type.default_mean_model(),
        "n_series": series.len(),
        "n_smoothable": n_smooth,
        "distinct_times_per_series": by_times,
        "n_series_resid_df_pos": n_resid,
        "mean_resid_df": d_total as f64 / series.len().max(1) as f64,
        "n_series_with_sigma": n_sigma,
        "n_design_patterns": patterns.len(),
    });
    println!("{}", serde_json::to_string(&out)?);
    Ok(())
}
