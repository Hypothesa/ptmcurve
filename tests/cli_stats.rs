//! Statistics in the CLI: on by default, `--no-stats` regression against the
//! kernel task's output, flags recorded, disabled under the closed-form scale.
//!
//! `tests/fixtures/bundle_kernels/` was written by `ptmcurve smooth
//! --no-plot` at commit 3793242 (kernel task, before the statistics module)
//! from `tests/fixtures/bundle_v030_input.csv`, run inside `tests/fixtures/`.

#![cfg(feature = "cli")]

mod common;

use std::path::{Path, PathBuf};
use std::process::Command;

const FIXTURES: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures");

fn run(name: &str, extra: &[&str]) -> PathBuf {
    let out =
        std::env::temp_dir().join(format!("ptmcurve-cli-stats-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&out);
    let st = Command::new(env!("CARGO_BIN_EXE_ptmcurve"))
        .current_dir(FIXTURES)
        .args([
            "smooth",
            "--input",
            "bundle_v030_input.csv",
            "--value-type",
            "log2-intensity",
            "--time-unit",
            "min",
            "--no-plot",
            "-q",
            "--out",
        ])
        .arg(&out)
        .args(extra)
        .status()
        .expect("run ptmcurve");
    assert!(st.success());
    out
}

fn read(p: &Path) -> String {
    std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

/// The tables are byte-identical to the kernel task's, and metadata.json is
/// the kernel task's with one `statistics` entry appended (on the platform
/// the fixture was written on; elsewhere to `common::CROSS_TOL`).
fn assert_kernel_output_unchanged(dir: &Path) -> serde_json::Value {
    let fixture = Path::new(FIXTURES).join("bundle_kernels");
    for f in ["curves.csv", "series.csv", "observations.csv"] {
        common::assert_csv_close(&read(&dir.join(f)), &read(&fixture.join(f)), f);
    }
    let old = read(&fixture.join("metadata.json"));
    // A build with the `bayes` feature also writes `"bayes_fit": null`; the
    // fixture was written without it.
    // The fixture was written by 0.3.0: the package version is the expected
    // difference.
    let new = read(&dir.join("metadata.json"))
        .replace("  \"bayes_fit\": null,\n", "")
        .replacen(
            &format!("\"version\": \"{}\"", env!("CARGO_PKG_VERSION")),
            "\"version\": \"0.3.0\"",
            1,
        )
        // bundle format 3 (the fixture is format 2)
        .replacen("\"format_version\": 3", "\"format_version\": 2", 1);
    let mut v: serde_json::Value = serde_json::from_str(&new).unwrap();
    if !common::reference_platform() {
        let stats = v
            .as_object_mut()
            .unwrap()
            .remove("statistics")
            .expect("statistics entry");
        for key in ["entity_kind", "ref_time", "identifiers", "noise_sd"] {
            v.as_object_mut()
                .unwrap()
                .remove(key)
                .expect("format-3 entry");
        }
        let want: serde_json::Value = serde_json::from_str(&old).unwrap();
        common::assert_json_close(&v, &want, "metadata.json");
        return stats;
    }
    let body = old.trim_end().strip_suffix('}').unwrap().trim_end();
    assert!(
        new.starts_with(body),
        "metadata.json differs before `statistics`"
    );
    assert!(
        new[body.len()..].starts_with(",\n  \"statistics\": {"),
        "{}",
        &new[body.len()..]
    );
    v["statistics"].take()
}

#[test]
fn no_stats_output_is_the_kernel_output_plus_the_flag() {
    let dir = run("off", &["--no-stats"]);
    let st = assert_kernel_output_unchanged(&dir);
    assert_eq!(st["status"], "disabled");
    assert!(st["reason"].as_str().unwrap().contains("--no-stats"));
    assert!(!dir.join("stats.csv").exists() && !dir.join("contrasts.csv").exists());
}

#[test]
fn statistics_are_on_by_default_and_change_no_smoothing_number() {
    let dir = run("on", &[]);
    let st = assert_kernel_output_unchanged(&dir);
    assert_eq!(st["status"], "enabled");
    assert_eq!(st["kernel"], "matern52");
    assert_eq!(st["n_sim"], 9999);
    assert_eq!(st["seed"], 0);
    assert!(st["ref_time"].is_null());
    let stats = read(&dir.join("stats.csv"));
    assert!(stats.starts_with("site_id,condition,n_obs,n_distinct_times,d_resid,"));
    let contrasts = read(&dir.join("contrasts.csv"));
    assert!(contrasts.lines().count() > 1);
}

#[test]
fn flags_are_recorded() {
    let dir = run(
        "flags",
        &[
            "--ref-time",
            "5",
            "--stats-nsim",
            "199",
            "--seed",
            "7",
            "--kernel",
            "matern32",
        ],
    );
    let v: serde_json::Value = serde_json::from_str(&read(&dir.join("metadata.json"))).unwrap();
    let st = &v["statistics"];
    assert_eq!(st["status"], "enabled");
    assert_eq!(st["kernel"], "matern32");
    assert_eq!(st["n_sim"], 199);
    assert_eq!(st["seed"], 7);
    assert_eq!(st["ref_time"], 5.0);
    let c = read(&dir.join("contrasts.csv"));
    let mut rows = c.lines();
    let header: Vec<&str> = rows.next().unwrap().split(',').collect();
    let col = header.iter().position(|&h| h == "ref_time").unwrap();
    assert!(rows.all(|r| r.split(',').nth(col) == Some("5.0")));
}

#[test]
fn closed_form_scale_disables_statistics() {
    let dir = run("cf", &["--scale", "closed_form"]);
    let v: serde_json::Value = serde_json::from_str(&read(&dir.join("metadata.json"))).unwrap();
    assert_eq!(v["statistics"]["status"], "disabled");
    assert_eq!(
        v["statistics"]["reason"],
        ptmcurve::smooth::CLOSED_FORM_STATS_DISABLED
    );
    assert!(!dir.join("stats.csv").exists());
}

#[test]
fn ref_time_is_recorded_without_statistics() {
    // consumers read `statistics.ref_time` (null: the earliest time), so a
    // given `--ref-time` must not be lost when the statistics are off
    let d = std::env::temp_dir().join(format!("ptmcurve-reftime-{}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    let input = d.join("in.csv");
    let mut text = String::from("site_id,condition,replicate,time,value\n");
    for (i, t) in [0.0, 5.0, 15.0].iter().enumerate() {
        text.push_str(&format!("a,c,r1,{t},{i}\nb,c,r1,{t},{}\n", i * 2));
    }
    std::fs::write(&input, text).unwrap();
    let out = d.join("b");
    let status = std::process::Command::new(env!("CARGO_BIN_EXE_ptmcurve"))
        .args(["smooth", "-q", "--no-plot", "--no-stats", "--ref-time", "5"])
        .args(["--time-unit", "min", "--value-type", "log2-fc", "--input"])
        .arg(&input)
        .arg("--out")
        .arg(&out)
        .status()
        .unwrap();
    assert!(status.success());
    let m: serde_json::Value =
        serde_json::from_slice(&std::fs::read(out.join("metadata.json")).unwrap()).unwrap();
    assert_eq!(m["statistics"]["ref_time"], 5.0);
    assert_eq!(m["ref_time"], 5.0);
    std::fs::remove_dir_all(&d).ok();
}
