//! Real-data summary of the statistics (gate, step 7) for one dataset and
//! kernel: the default smoothing run, then the statistics, both timed.
//!
//! Writes a JSON summary (series with q < 0.05 per test and condition, pi0,
//! p-value histograms and warnings, the moderated-t prior, the overlap of
//! log-likelihood-ratio and moderated-F hits, runtimes). With `--fixture`,
//! also merges this dataset's design patterns and this kernel's pooled fit
//! into the gate fixture read by `tests/stats_gate.rs`.
//!
//! The design patterns kept in the fixture are those of up to
//! `--max-patterns` series drawn at random (fixed seed) from the smoothable
//! series, with their counts in that draw: a sample of the dataset's
//! pattern distribution, so a draw from the fixture weighted by the counts
//! is a draw of a real design. Values are not stored.

use std::collections::BTreeMap;
use std::path::PathBuf;
use std::time::Instant;

use clap::Parser;
use ptmcurve::kernel::KernelKind;
use ptmcurve::smooth::{SmoothOptions, smooth};
use ptmcurve::stats::{Moderated, StatsOptions, compute};
use ptmcurve_bench::load::{DataArgs, load};
use rand::SeedableRng;
use rand::rngs::StdRng;
use rand::seq::SliceRandom;

#[derive(Parser)]
struct Args {
    /// Print every kernel name (KernelKind::ALL), one per line, and exit.
    #[arg(long)]
    list_kernels: bool,
    #[command(flatten)]
    data: DataArgs,
    /// Kernel of the run.
    #[arg(long, default_value = "matern52")]
    kernel: KernelKind,
    /// Null simulations per pattern.
    #[arg(long, default_value_t = ptmcurve::stats::DEFAULT_N_SIM)]
    nsim: usize,
    /// Seed of the statistics.
    #[arg(long, default_value_t = 0)]
    seed: u64,
    /// JSON summary.
    #[arg(long)]
    out: PathBuf,
    /// Gate fixture to create or update.
    #[arg(long)]
    fixture: Option<PathBuf>,
    /// Series sampled for the fixture's design patterns.
    #[arg(long, default_value_t = 400)]
    max_patterns: usize,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args().any(|x| x == "--list-kernels") {
        for k in KernelKind::ALL {
            println!("{}", k.name());
        }
        return Ok(());
    }
    let a = Args::parse();
    let (ds, _) = load(&a.data)?;
    let opts = SmoothOptions {
        kernel: a.kernel,
        ..Default::default()
    };
    let t0 = Instant::now();
    let res = smooth(&ds, &opts)?;
    let smooth_s = t0.elapsed().as_secs_f64();
    let fit = res.hyper_fit.as_ref().ok_or("no pooled fit")?;
    if !fit.converged {
        return Err("pooled fit did not converge".into());
    }
    let so = StatsOptions {
        n_sim: a.nsim,
        seed: a.seed,
        ..Default::default()
    };
    let t1 = Instant::now();
    let st = compute(&ds, &res, &so)?;
    let stats_s = t1.elapsed().as_secs_f64();

    // Overlap of hits (q < 0.05) among series tested by both.
    let (mut both, mut llr_only, mut f_only, mut n_both_tested) = (0, 0, 0, 0);
    for s in &st.series {
        if let (Some(ql), Some(qf)) = (s.q_llr, s.q_mod_f) {
            n_both_tested += 1;
            match (ql < 0.05, qf < 0.05) {
                (true, true) => both += 1,
                (true, false) => llr_only += 1,
                (false, true) => f_only += 1,
                _ => {}
            }
        }
    }
    let moderated = match &st.moderated {
        Moderated::NotAvailable => serde_json::json!("not_available"),
        Moderated::Estimated(p) => serde_json::json!({
            "d0": if p.d0.is_infinite() { serde_json::json!("inf") } else { serde_json::json!(p.d0) },
            "s0_sq": p.s0_sq, "n_used": p.n_used, "n_zero_var": p.n_zero_var,
        }),
    };
    let summary = serde_json::json!({
        "dataset": ds.meta.dataset_id,
        "kernel": a.kernel.name(),
        "mean_model": res.mean_model,
        "hyper": res.hyper,
        "replicate_noise": res.replicate_noise,
        "n_series": st.series.len(),
        "n_tested_llr": st.series.iter().filter(|s| s.p_llr.is_some()).count(),
        "n_low_power": st.series.iter().filter(|s| s.low_power).count(),
        "n_design_patterns": st.n_patterns,
        "n_sim": a.nsim,
        "seed": a.seed,
        "smooth_s": smooth_s,
        "stats_s": stats_s,
        "stats_over_smooth": stats_s / smooth_s,
        "moderated": moderated,
        "diagnostics": st.diagnostics,
        "overlap_llr_modf": {
            "n_tested_by_both": n_both_tested, "both": both,
            "llr_only": llr_only, "modf_only": f_only,
        },
    });
    std::fs::write(&a.out, serde_json::to_string_pretty(&summary)?)?;
    eprintln!(
        "{} {}: smooth {smooth_s:.1} s, statistics {stats_s:.1} s, {} patterns",
        ds.meta.dataset_id, a.kernel, st.n_patterns
    );

    if let Some(path) = &a.fixture {
        let mut fx: serde_json::Value = match std::fs::read_to_string(path) {
            Ok(t) => serde_json::from_str(&t)?,
            Err(_) => serde_json::json!({}),
        };
        let series = ds.series();
        if fx.get("patterns").is_none() {
            let mut idx: Vec<usize> = (0..series.len())
                .filter(|&i| series[i].n_distinct_times >= 2)
                .collect();
            let mut rng = StdRng::seed_from_u64(20261221);
            idx.shuffle(&mut rng);
            idx.truncate(a.max_patterns);
            let mut counts: BTreeMap<String, (usize, serde_json::Value)> = BTreeMap::new();
            for &i in &idx {
                let d = &series[i].data;
                if d.obs_var.iter().any(|&v| v > 0.0) {
                    return Err(
                        "known per-observation variances are not stored in the fixture".into(),
                    );
                }
                let p = serde_json::json!({ "u": d.u, "bio": d.bio, "tech": d.tech });
                let key = p.to_string();
                counts.entry(key).or_insert((0, p)).0 += 1;
            }
            let patterns: Vec<serde_json::Value> = counts
                .into_values()
                .map(|(c, mut p)| {
                    p["count"] = serde_json::json!(c);
                    p
                })
                .collect();
            fx["dataset"] = serde_json::json!(ds.meta.dataset_id);
            fx["mean_model"] = serde_json::json!(res.mean_model);
            fx["n_series_sampled"] = serde_json::json!(idx.len());
            fx["patterns"] = serde_json::json!(patterns);
        }
        fx["fits"][a.kernel.name()] = serde_json::json!({
            "hyper": res.hyper,
            "replicate_noise": res.replicate_noise,
        });
        std::fs::write(path, serde_json::to_string(&fx)?)?;
    }
    Ok(())
}
