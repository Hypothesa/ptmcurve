//! `--noise per_series` (opt-in, [`NoiseMode::PerSeries`]): a noise factor per
//! series, shrunk to the pooled level. The default stays the pooled model.

use ptmcurve::data::{Dataset, DatasetMeta, Observation, ValueType, Warp};
use ptmcurve::gp::GpPosterior;
use ptmcurve::smooth::{NoiseMode, ScaleMode, SmoothOptions, smooth};

/// 40 series, 4 times, 3 replicates; even series have noise SD 0.1, odd 0.4.
fn observations(sigma: bool) -> Vec<Observation> {
    let mut obs = vec![];
    let mut k = 0u64;
    for s in 0..40 {
        let sd = if s % 2 == 0 { 0.1 } else { 0.4 };
        for t in [0.0, 10.0, 30.0, 60.0] {
            for r in 0..3 {
                // deterministic pseudo-noise in [-1, 1]
                k = k
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let z = ((k >> 33) as f64 / (1u64 << 31) as f64) * 2.0 - 1.0;
                obs.push(Observation {
                    site_id: format!("s{s}"),
                    condition: "A".into(),
                    replicate: r.to_string(),
                    time: t,
                    value: 20.0 + 0.5 * (t / 20.0f64).sin() + sd * 1.7 * z,
                    sigma: sigma.then_some(0.1),
                    tech_replicate: None,
                });
            }
        }
    }
    obs
}

fn dataset(sigma: bool) -> Dataset {
    let meta = DatasetMeta {
        dataset_id: "noise".into(),
        time_unit: "min".into(),
        value_type: ValueType::Log2Intensity,
        warp: Warp::Identity,
    };
    Dataset::new(meta, observations(sigma)).unwrap()
}

#[test]
fn factors_separate_quiet_and_noisy_series_and_scale_the_posterior() {
    let ds = dataset(false);
    let pooled = smooth(&ds, &SmoothOptions::default()).unwrap();
    let opts = SmoothOptions {
        noise: NoiseMode::PerSeries,
        ..Default::default()
    };
    let res = smooth(&ds, &opts).unwrap();
    // the pooled fit is the same; only the noise per series changes
    assert_eq!(res.hyper, pooled.hyper);
    assert!(pooled.series.iter().all(|s| s.noise_factor.is_none()));
    let prior = res.noise_prior.expect("prior");
    assert_eq!(prior.n_used, 40);
    // series are in site_id order (s0, s1, s10, ...): split by the site number
    let odd =
        |r: &ptmcurve::smooth::SeriesResult| r.key.site_id[1..].parse::<u32>().unwrap() % 2 == 1;
    let mean = |noisy: bool| {
        let f: Vec<f64> = res
            .series
            .iter()
            .filter(|r| odd(r) == noisy)
            .map(|r| r.noise_factor.unwrap())
            .collect();
        f.iter().sum::<f64>() / f.len() as f64
    };
    let (quiet, noisy) = (mean(false), mean(true));
    assert!(quiet < 0.3 && noisy > 1.5, "quiet {quiet}, noisy {noisy}");
    // each series' curve is the GP posterior with its noise terms scaled
    let series = ds.series();
    for (s, r) in series.iter().zip(&res.series) {
        let (h, rep) =
            ptmcurve::noise::scaled(res.hyper, res.replicate_noise, r.noise_factor.unwrap());
        let p = GpPosterior::fit_rep(&s.data, h, rep, res.mean_model)
            .unwrap()
            .predict(&r.time);
        for j in 0..r.time.len() {
            assert!((p.f_mean[j] - r.mean[j]).abs() < 1e-9);
            assert!((p.f_cov[(j, j)].sqrt() - r.sd[j]).abs() < 1e-9);
        }
    }
    // a noisy series' band is wider than under the pooled noise, a quiet one's narrower
    let w = |res: &ptmcurve::smooth::SmoothResult, i: usize| res.series[i].sd.iter().sum::<f64>();
    let (q, n) = (0, 1); // s0 (quiet), s1 (noisy)
    assert!(w(&res, q) < w(&pooled, q));
    assert!(w(&res, n) > w(&pooled, n));
}

#[test]
fn unavailable_with_known_sigma_and_closed_form() {
    let e = smooth(
        &dataset(true),
        &SmoothOptions {
            noise: NoiseMode::PerSeries,
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(e.to_string().contains("known per-observation sigma"), "{e}");
    let e = smooth(
        &dataset(false),
        &SmoothOptions {
            noise: NoiseMode::PerSeries,
            scale: ScaleMode::ClosedForm,
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(e.to_string().contains("cannot be combined"), "{e}");
}

#[test]
fn known_sigma_on_a_series_too_small_to_smooth_is_also_refused() {
    let mut obs = observations(false);
    // a series observed at one time only, with sigma: not smoothed, but its
    // noise_sd would carry the factor
    for r in 0..3 {
        obs.push(Observation {
            site_id: "lonely".into(),
            condition: "A".into(),
            replicate: r.to_string(),
            time: 10.0,
            value: 20.0 + r as f64 * 0.1,
            sigma: Some(0.2),
            tech_replicate: None,
        });
    }
    let meta = DatasetMeta {
        dataset_id: "noise".into(),
        time_unit: "min".into(),
        value_type: ValueType::Log2Intensity,
        warp: Warp::Identity,
    };
    let ds = Dataset::new(meta, obs).unwrap();
    let e = smooth(
        &ds,
        &SmoothOptions {
            noise: NoiseMode::PerSeries,
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(e.to_string().contains("known per-observation sigma"), "{e}");
    // the shape comparison runs under per_series noise too
    let res = smooth(
        &dataset(false),
        &SmoothOptions {
            noise: NoiseMode::PerSeries,
            shapes: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(res.series.iter().all(|s| s.shapes.is_some()));
}

/// The command line (feature `cli`).
#[cfg(feature = "cli")]
mod cli {
    use super::*;
    use std::path::{Path, PathBuf};
    use std::process::Command;

    fn tmp(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("ptmcurve_noise_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn write_table(dir: &Path) -> PathBuf {
        let p = dir.join("in.csv");
        let mut w = csv::Writer::from_path(&p).unwrap();
        w.write_record(["site_id", "condition", "replicate", "time", "value"])
            .unwrap();
        for o in observations(false) {
            w.write_record([
                o.site_id,
                o.condition,
                o.replicate,
                o.time.to_string(),
                o.value.to_string(),
            ])
            .unwrap();
        }
        w.flush().unwrap();
        p
    }

    fn cli_smooth(input: &Path, out: &Path, extra: &[&str]) {
        let o = Command::new(env!("CARGO_BIN_EXE_ptmcurve"))
            .args([
                "smooth",
                "-q",
                "--value-type",
                "log2-intensity",
                "--time-unit",
                "min",
                "--input",
            ])
            .arg(input)
            .arg("--out")
            .arg(out)
            .args(extra)
            .output()
            .unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    }

    fn header(p: &Path) -> Vec<String> {
        let mut r = csv::Reader::from_path(p).unwrap();
        r.headers().unwrap().iter().map(String::from).collect()
    }

    #[test]
    fn cli_writes_the_factor_only_when_asked() {
        let d = tmp("cli");
        let input = write_table(&d);
        cli_smooth(&input, &d.join("pooled"), &[]);
        cli_smooth(&input, &d.join("per"), &["--noise", "per_series"]);

        let mp: serde_json::Value =
            serde_json::from_reader(std::fs::File::open(d.join("pooled/metadata.json")).unwrap())
                .unwrap();
        let m: serde_json::Value =
            serde_json::from_reader(std::fs::File::open(d.join("per/metadata.json")).unwrap())
                .unwrap();
        // default: no trace of the option, same format version
        assert!(mp.get("noise").is_none());
        assert!(mp["options"].get("noise").is_none());
        assert!(!header(&d.join("pooled/series.csv")).contains(&"noise_factor".to_string()));
        assert!(d.join("pooled/stats.csv").exists());
        // opt-in: marked in metadata.json, a series.csv column, no statistics
        assert_eq!(m["format_version"], mp["format_version"]);
        assert_eq!(m["noise"]["mode"], "per_series");
        assert_eq!(m["options"]["noise"], "per_series");
        assert!(m["noise"]["prior"]["scale"].as_f64().unwrap() > 0.0);
        assert_eq!(m["statistics"]["status"], "disabled");
        assert!(!d.join("per/stats.csv").exists());
        let h = header(&d.join("per/series.csv"));
        let pos = |c: &str| h.iter().position(|x| x == c).unwrap();
        assert_eq!(pos("noise_factor") + 1, pos("ptm_id"));

        // noise_sd = pooled noise_sd × sqrt(factor), row by row
        let factors: std::collections::HashMap<String, f64> =
            csv::Reader::from_path(d.join("per/series.csv"))
                .unwrap()
                .records()
                .map(|r| {
                    let r = r.unwrap();
                    (r[0].to_string(), r[pos("noise_factor")].parse().unwrap())
                })
                .collect();
        let read = |p: &Path| -> Vec<(String, f64)> {
            let mut rd = csv::Reader::from_path(p).unwrap();
            let h = rd.headers().unwrap().clone();
            let c = h.iter().position(|x| x == "noise_sd").unwrap();
            rd.records()
                .map(|r| {
                    let r = r.unwrap();
                    (r[0].to_string(), r[c].parse().unwrap())
                })
                .collect()
        };
        for ((site, a), (_, b)) in read(&d.join("pooled/observations.csv"))
            .into_iter()
            .zip(read(&d.join("per/observations.csv")))
        {
            assert!(
                (b - a * factors[&site].sqrt()).abs() < 1e-12,
                "{site}: {a} {b}"
            );
        }
        // the figures reproduce the per-series curves (plot checks this) and have no slider
        let html = std::fs::read_to_string(d.join("per/figures/curves.html")).unwrap();
        assert!(html.contains("noise per series (opt-in)"));
        // no slider: the WebAssembly posterior is not embedded
        let wasm = html
            .split(r#"<script type="application/octet-stream" id="wasm">"#)
            .nth(1)
            .map(|rest| rest.split("</script>").next().unwrap_or(""));
        assert_eq!(wasm, Some(""), "per_series figure embeds the slider");
        let pooled = std::fs::read_to_string(d.join("pooled/figures/curves.html")).unwrap();
        assert!(
            !pooled.contains(r#"id="wasm"></script>"#),
            "the default figure has the slider"
        );
    }
}
