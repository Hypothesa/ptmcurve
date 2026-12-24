//! Compare `subsample` runs of one dataset (kernels, scale modes) by a
//! paired bootstrap over series.
//!
//! Input: the JSON reports of `subsample`, each with its `--series-out` TSV
//! next to it (same stem, `.tsv`). The first report is the reference.
//! Only series scored by every variant are used (the count left out is
//! reported). For each k and for all k together, B bootstrap resamples of
//! the series (with replacement, seed fixed and recorded) are drawn once
//! and applied to every variant, giving:
//!
//! * per variant: 50 % / 90 % coverage and RMSE, with the bootstrap SD;
//! * per variant against the reference: the change in |coverage − nominal|
//!   and in RMSE, with a 95 % percentile interval.
//!
//! The bootstrap treats series as independent. Sites of one protein are
//! not, so the intervals are optimistic.

use std::collections::BTreeMap;
use std::path::PathBuf;

use clap::Parser;
use rand::rngs::StdRng;
use rand::{RngExt, SeedableRng};

#[derive(Parser)]
struct Args {
    /// `subsample` reports; the first is the reference.
    reports: Vec<PathBuf>,
    #[arg(long, default_value_t = 2000)]
    b: usize,
    #[arg(long, default_value_t = 20261220)]
    seed: u64,
    /// JSON summary.
    #[arg(long)]
    out: PathBuf,
    /// Also write the tables as Markdown.
    #[arg(long)]
    markdown: Option<PathBuf>,
}

fn label(v: &str) -> String {
    let (k, s) = v.split_once(' ').unwrap_or((v, "ml"));
    let k = match k.parse::<ptmcurve::kernel::KernelKind>() {
        Ok(k) => k.label().to_string(),
        Err(_) => k.to_string(),
    };
    let (s, noise) = s.split_once(' ').unwrap_or((s, "pooled"));
    let s = match s {
        "ml" => format!("{k}, ml"),
        _ => format!("{k}, {s} (experimental)"),
    };
    match noise {
        "pooled" => s,
        n => format!("{s}, noise {n} (opt-in)"),
    }
}

/// Markdown tables of one dataset (as committed under benchmarks/results/kernels).
fn markdown(reports: &[serde_json::Value], names: &[String], out: &serde_json::Value) -> String {
    use std::fmt::Write;
    let cov = out["coverage_assessable"].as_bool().unwrap_or(false);
    let r0 = &reports[0];
    let mut m = String::new();
    let _ = writeln!(m, "### {}\n", out["dataset"].as_str().unwrap_or_default());
    let _ = writeln!(
        m,
        "{} series; times {}; coverage assessable: {}. Bootstrap: {} paired resamples of series, seed {}. \
         Δ columns: variant minus {}, with the 95 % paired-bootstrap interval; ** = the interval excludes 0. \
         Series of one protein are not independent, so the intervals are optimistic.\n",
        r0["n_series"],
        serde_json::to_string(&r0["times"])
            .unwrap_or_default()
            .replace(',', ", "),
        if cov { "True" } else { "False" },
        out["bootstrap"]["resamples"],
        out["bootstrap"]["seed"],
        label(&names[0]),
    );
    let _ = writeln!(m, "Fit status and runtime:\n");
    let _ = writeln!(
        m,
        "| variant | subsets fitted / total (per k) | runtime (s) |\n|---|---|---|"
    );
    for (r, n) in reports.iter().zip(names) {
        let st: Vec<String> = r["per_k"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|p| {
                let t = p["n_subsets"].as_u64().unwrap_or(0);
                let f = p["n_subsets_fit_failed"].as_u64().unwrap_or(0);
                format!("k={}: {}/{t}", p["k"], t - f)
            })
            .collect();
        let _ = writeln!(
            m,
            "| {} | {} | {:.0} |",
            label(n),
            st.join(", "),
            r["runtime_s"].as_f64().unwrap_or(f64::NAN)
        );
    }
    let ci = |t: &serde_json::Value| -> String {
        match t.as_array() {
            Some(a) => {
                let (p, lo, hi) = (
                    a[0].as_f64().unwrap(),
                    a[1].as_f64().unwrap(),
                    a[2].as_f64().unwrap(),
                );
                let mark = if lo > 0.0 || hi < 0.0 { " **" } else { "" };
                format!("{p:+.4} [{lo:+.4}, {hi:+.4}]{mark}")
            }
            None => "n/a".into(),
        }
    };
    let pm = |t: &serde_json::Value, d: usize| -> String {
        match t.as_array() {
            Some(a) => format!(
                "{:.d$} ± {:.d$}",
                a[0].as_f64().unwrap(),
                a[1].as_f64().unwrap()
            ),
            None => "n/a".into(),
        }
    };
    for g in out["groups"].as_array().into_iter().flatten() {
        let _ = writeln!(
            m,
            "\n**{}** ({} series scored by every variant)\n",
            g["group"].as_str().unwrap_or(""),
            g["n_series"]
        );
        let _ = writeln!(
            m,
            "| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\\|cov50−0.5\\| | Δ\\|cov90−0.9\\| | ΔRMSE |\n|---|---|---|---|---|---|---|---|"
        );
        for (i, v) in g["variants"].as_array().into_iter().flatten().enumerate() {
            let vr = &v["vs_reference"];
            let (d50, d90, dr) = if i == 0 {
                ("—".into(), "—".into(), "—".into())
            } else {
                (
                    ci(&vr["abs_cov50_error"]),
                    ci(&vr["abs_cov90_error"]),
                    ci(&vr["rmse"]),
                )
            };
            let _ = writeln!(
                m,
                "| {} | {} | {} | {} | {:.3} | {d50} | {d90} | {dr} |",
                label(&names[i]),
                pm(&v["coverage50"], 3),
                pm(&v["coverage90"], 3),
                pm(&v["rmse"], 4),
                v["mean_width90"][0].as_f64().unwrap_or(f64::NAN),
            );
            if v["series_left_out"].as_u64().unwrap_or(0) > 0 {
                let _ = writeln!(
                    m,
                    "| ({} series of this variant not scored by all variants, left out) | | | | | | | |",
                    v["series_left_out"]
                );
            }
        }
    }
    m
}

#[derive(Clone, Copy, Default)]
struct S {
    n: f64,
    sq: f64,
    i50: f64,
    i90: f64,
    w90: f64,
}

impl S {
    fn add(&mut self, o: &S) {
        self.n += o.n;
        self.sq += o.sq;
        self.i50 += o.i50;
        self.i90 += o.i90;
        self.w90 += o.w90;
    }
    /// coverage50, coverage90, RMSE, mean 90 % interval width
    fn stats(&self) -> [f64; 4] {
        [
            self.i50 / self.n,
            self.i90 / self.n,
            (self.sq / self.n).sqrt(),
            self.w90 / self.n,
        ]
    }
}

type Key = (String, String);

fn read_tsv(p: &PathBuf) -> Result<BTreeMap<usize, BTreeMap<Key, S>>, Box<dyn std::error::Error>> {
    let mut out: BTreeMap<usize, BTreeMap<Key, S>> = BTreeMap::new();
    for line in std::fs::read_to_string(p)?.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != 9 {
            return Err(format!("{}: bad line {line:?}", p.display()).into());
        }
        out.entry(f[0].parse()?).or_default().insert(
            (f[1].to_string(), f[2].to_string()),
            S {
                n: f[3].parse()?,
                sq: f[4].parse()?,
                i50: f[5].parse()?,
                i90: f[6].parse()?,
                w90: f[8].parse()?,
            },
        );
    }
    Ok(out)
}

fn sd(v: &[f64]) -> f64 {
    let m = v.iter().sum::<f64>() / v.len() as f64;
    (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() - 1) as f64).sqrt()
}

fn pct(v: &mut [f64], q: f64) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[((v.len() - 1) as f64 * q).round() as usize]
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a = Args::parse();
    let mut names = Vec::new();
    let mut reports = Vec::new();
    let mut data = Vec::new();
    let mut coverage = true;
    let mut dataset = String::new();
    for r in &a.reports {
        let j: serde_json::Value = serde_json::from_reader(std::fs::File::open(r)?)?;
        dataset = j["dataset"].as_str().unwrap_or_default().to_string();
        coverage &= j["coverage_assessable"].as_bool().unwrap_or(false);
        names.push(format!(
            "{} {} {}",
            j["options"]["kernel"].as_str().unwrap_or("matern52"),
            j["options"]["scale"].as_str().unwrap_or("ml"),
            j["options"]["noise"].as_str().unwrap_or("pooled")
        ));
        data.push(read_tsv(&r.with_extension("tsv"))?);
        reports.push(j);
    }
    let ks: Vec<usize> = data[0].keys().copied().collect();
    let mut groups: Vec<(String, Vec<BTreeMap<Key, S>>)> = ks
        .iter()
        .map(|k| {
            (
                format!("k={k}"),
                data.iter()
                    .map(|d| d.get(k).cloned().unwrap_or_default())
                    .collect(),
            )
        })
        .collect();
    // All k: per series, summed over k.
    let all: Vec<BTreeMap<Key, S>> = data
        .iter()
        .map(|d| {
            let mut m: BTreeMap<Key, S> = BTreeMap::new();
            for per in d.values() {
                for (key, s) in per {
                    m.entry(key.clone()).or_default().add(s);
                }
            }
            m
        })
        .collect();
    groups.push(("all k".into(), all));

    let mut rng = StdRng::seed_from_u64(a.seed);
    let mut report = Vec::new();
    for (label, per_variant) in &groups {
        let common: Vec<Key> = per_variant[0]
            .keys()
            .filter(|k| per_variant.iter().all(|v| v.contains_key(*k)))
            .cloned()
            .collect();
        let left_out: Vec<usize> = per_variant.iter().map(|v| v.len() - common.len()).collect();
        let rows: Vec<Vec<S>> = per_variant
            .iter()
            .map(|v| common.iter().map(|k| v[k]).collect())
            .collect();
        let n = common.len();
        let point: Vec<[f64; 4]> = rows
            .iter()
            .map(|r| {
                let mut t = S::default();
                r.iter().for_each(|s| t.add(s));
                t.stats()
            })
            .collect();
        // boot[v][b] = stats of variant v in resample b
        let mut boot = vec![Vec::with_capacity(a.b); rows.len()];
        for _ in 0..a.b {
            let idx: Vec<usize> = (0..n).map(|_| rng.random_range(0..n)).collect();
            for (v, r) in rows.iter().enumerate() {
                let mut t = S::default();
                idx.iter().for_each(|&i| t.add(&r[i]));
                boot[v].push(t.stats());
            }
        }
        let mut variants = Vec::new();
        for v in 0..rows.len() {
            let col = |j: usize| boot[v].iter().map(|s| s[j]).collect::<Vec<f64>>();
            // paired differences against the reference (variant 0)
            let diff = |f: &dyn Fn(&[f64; 4]) -> f64| {
                let mut d: Vec<f64> = boot[v]
                    .iter()
                    .zip(&boot[0])
                    .map(|(x, y)| f(x) - f(y))
                    .collect();
                let p = f(&point[v]) - f(&point[0]);
                serde_json::json!([p, pct(&mut d, 0.025), pct(&mut d, 0.975)])
            };
            variants.push(serde_json::json!({
                "variant": names[v],
                "series_left_out": left_out[v],
                "coverage50": coverage.then(|| serde_json::json!([point[v][0], sd(&col(0))])),
                "coverage90": coverage.then(|| serde_json::json!([point[v][1], sd(&col(1))])),
                "rmse": [point[v][2], sd(&col(2))],
                "mean_width90": [point[v][3], sd(&col(3))],
                "vs_reference": {
                    "abs_cov50_error": coverage.then(|| diff(&|s| (s[0] - 0.5).abs())),
                    "abs_cov90_error": coverage.then(|| diff(&|s| (s[1] - 0.9).abs())),
                    "rmse": diff(&|s| s[2]),
                },
            }));
        }
        report.push(serde_json::json!({"group": label, "n_series": n, "variants": variants}));
    }
    let out = serde_json::json!({
        "dataset": dataset,
        "reference": names[0],
        "bootstrap": {"resamples": a.b, "seed": a.seed, "unit": "series (site, condition); paired across variants",
                      "caveat": "series of one protein are not independent: intervals are optimistic"},
        "coverage_assessable": coverage,
        "groups": report,
    });
    std::fs::write(&a.out, serde_json::to_string_pretty(&out)?)?;
    if let Some(p) = &a.markdown {
        std::fs::write(p, markdown(&reports, &names, &out))?;
    }
    Ok(())
}
