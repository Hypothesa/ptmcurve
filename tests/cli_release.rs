//! What a consumer of a bundle relies on: every used row has `noise_sd`, a
//! series too small to smooth or test is kept with and without statistics,
//! and times are in minutes.

#![cfg(feature = "cli")]

use std::path::{Path, PathBuf};
use std::process::Command;

fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("ptmcurve-rel-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Three series of four times with replicates, and `one`: a single time.
fn input(d: &Path) -> PathBuf {
    let mut text = String::from("site_id,condition,replicate,time,value,sigma\n");
    for (s, k) in [("a", 1.0), ("b", -0.5), ("c", 0.2)] {
        for (t, x) in [(0.0, 0.0), (1.0, 0.4), (2.0, 0.9), (4.0, 0.7)] {
            text.push_str(&format!("{s},c,r1,{t},{},\n", k * x + 0.03));
            text.push_str(&format!("{s},c,r2,{t},{},\n", k * x - 0.02 * t));
        }
    }
    text.push_str("one,c,r1,2,0.5,0.3\none,c,r2,2,0.6,\n");
    let p = d.join("in.csv");
    std::fs::write(&p, text).unwrap();
    p
}

fn smooth(input: &Path, out: &Path, unit: &str, extra: &[&str]) -> Result<(), String> {
    let o = Command::new(env!("CARGO_BIN_EXE_ptmcurve"))
        .args(["smooth", "-q", "--no-plot", "--value-type", "log2-fc"])
        .args(["--time-unit", unit, "--stats-nsim", "199"])
        .args(extra)
        .arg("--input")
        .arg(input)
        .arg("--out")
        .arg(out)
        .output()
        .unwrap();
    o.status
        .success()
        .then_some(())
        .ok_or_else(|| String::from_utf8_lossy(&o.stderr).into_owned())
}

/// Rows of a bundle table as (column -> text) maps.
fn table(path: &Path) -> Vec<std::collections::BTreeMap<String, String>> {
    let mut r = csv::Reader::from_path(path).unwrap();
    let header = r.headers().unwrap().clone();
    r.records()
        .map(|rec| {
            header
                .iter()
                .map(String::from)
                .zip(rec.unwrap().iter().map(String::from))
                .collect()
        })
        .collect()
}

fn json(path: &Path) -> serde_json::Value {
    serde_json::from_slice(&std::fs::read(path).unwrap()).unwrap()
}

#[test]
fn a_series_too_small_is_kept_and_has_pooled_noise() {
    let d = dir("small");
    let input = input(&d);
    let (on, off) = (d.join("on"), d.join("off"));
    smooth(&input, &on, "min", &[]).unwrap();
    smooth(&input, &off, "min", &["--no-stats"]).unwrap();

    // the same series and rows with and without statistics
    for f in ["series.csv", "observations.csv"] {
        assert_eq!(
            std::fs::read(on.join(f)).unwrap(),
            std::fs::read(off.join(f)).unwrap(),
            "{f}"
        );
    }
    let contrasts = table(&on.join("contrasts.csv"));
    let one: Vec<_> = contrasts.iter().filter(|r| r["site_id"] == "one").collect();
    assert_eq!(one.len(), 1);
    assert_eq!(
        (one[0]["time"].as_str(), one[0]["ref_time"].as_str()),
        ("2.0", "2.0")
    );
    for col in [
        "contrast_mean",
        "contrast_sd",
        "p_gt0",
        "p_velocity_gt0",
        "mod_t",
        "q_mod_t",
    ] {
        assert_eq!(one[0][col], "", "{col}");
    }
    let stats = table(&on.join("stats.csv"));
    let s = stats.iter().find(|r| r["site_id"] == "one").unwrap();
    assert_eq!((s["llr"].as_str(), s["mod_f"].as_str()), ("", ""));

    let meta = json(&on.join("metadata.json"));
    let noise = meta["hyper"]["noise_var"].as_f64().unwrap();
    let observations = table(&on.join("observations.csv"));
    for r in &observations {
        assert_eq!(r["used"], "true");
        assert!(!r["noise_sd"].is_empty(), "{r:?}");
    }
    // pooled noise plus sigma (plus the pooled replicate components)
    let sd: Vec<f64> = observations
        .iter()
        .filter(|r| r["site_id"] == "one")
        .map(|r| r["noise_sd"].parse().unwrap())
        .collect();
    assert!(
        (sd[0] * sd[0] - sd[1] * sd[1] - 0.09).abs() < 1e-9,
        "{sd:?}"
    );
    assert!(sd[1] * sd[1] >= noise - 1e-12);
    assert_eq!(meta["noise_sd"]["n_series_not_smoothed"], 1);
    assert_eq!(meta["noise_sd"]["n_rows_not_smoothed"], 2);
    std::fs::remove_dir_all(&d).ok();
}

#[test]
fn times_are_written_in_minutes_and_unknown_units_are_refused() {
    let d = dir("units");
    let input = input(&d);
    for (unit, factor) in [
        ("h", 60.0),
        ("hours", 60.0),
        ("s", 1.0 / 60.0),
        ("day", 1440.0),
    ] {
        let out = d.join(unit);
        smooth(&input, &out, unit, &["--no-stats"]).unwrap();
        let meta = json(&out.join("metadata.json"));
        assert_eq!(meta["dataset"]["time_unit"], "min", "{unit}");
        assert_eq!(meta["input"]["source"]["time_unit"], unit);
        let last = table(&out.join("series.csv"))[0]["t_last"]
            .parse::<f64>()
            .unwrap();
        assert!((last - 4.0 * factor).abs() < 1e-9, "{unit}: {last}");
    }
    for unit in ["week", "fortnight", ""] {
        let e = smooth(&input, &d.join("bad"), unit, &["--no-stats"]).unwrap_err();
        assert!(e.contains("accepted: s, min, h, d"), "{unit:?}: {e}");
    }
    std::fs::remove_dir_all(&d).ok();
}
