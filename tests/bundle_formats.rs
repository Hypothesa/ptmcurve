//! Bundle format 2: a round trip for every kernel and scale mode, and a
//! bundle written by ptmcurve 0.3.0 (format 1) still loads and plots.
//!
//! `tests/fixtures/bundle_v030/` was written by `ptmcurve smooth` 0.3.0
//! (`--no-plot`) from `tests/fixtures/bundle_v030_input.csv`; the only edit
//! is `input.source.file`, a local path, replaced by the input file's name
//! (its SHA-256 is unchanged).

#![cfg(feature = "plot")]

mod common;

use ptmcurve::data::{Dataset, DatasetMeta, ValueType, Warp};
use ptmcurve::gp::Hyper;
use ptmcurve::kernel::KernelKind;
use ptmcurve::plot::{PlotOptions, plot_bundle};
use ptmcurve::smooth::{ScaleMode, SmoothOptions, smooth};
use std::path::{Path, PathBuf};

const FIXTURE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures");

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("ptmcurve-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn metadata(dir: &Path) -> serde_json::Value {
    serde_json::from_reader(std::fs::File::open(dir.join("metadata.json")).unwrap()).unwrap()
}

fn input() -> Dataset {
    Dataset::read_table(
        format!("{FIXTURE}/bundle_v030_input.csv"),
        DatasetMeta {
            dataset_id: "small".into(),
            time_unit: "min".into(),
            value_type: ValueType::Log2Intensity,
            warp: Warp::Identity,
        },
    )
    .unwrap()
}

#[test]
fn every_kernel_and_scale_round_trips_and_plots() {
    let ds = input();
    for &kernel in KernelKind::ALL {
        for scale in [ScaleMode::Ml, ScaleMode::ClosedForm] {
            let opts = SmoothOptions {
                kernel,
                scale,
                ..Default::default()
            };
            let res = smooth(&ds, &opts).unwrap();
            assert_eq!(res.hyper.kernel, kernel);
            let dir = tmp(&format!("{kernel}-{scale:?}"));
            ptmcurve::bundle::write_bundle(&dir, &ds, &res).unwrap();

            let m = metadata(&dir);
            assert_eq!(m["format_version"], ptmcurve::bundle::FORMAT_VERSION);
            assert_eq!(m["kernel"], kernel.name());
            assert_eq!(m["kernel_label"], kernel.label());
            assert_eq!(m["hyper"]["kernel"], kernel.name());
            let h: Hyper = serde_json::from_value(m["hyper"].clone()).unwrap();
            // serde_json without `float_roundtrip` may read a float back 1 ulp off.
            let close = |a: f64, b: f64| (a - b).abs() <= 1e-15 * b.abs();
            assert_eq!(h.kernel, res.hyper.kernel);
            assert!(close(h.length_scale, res.hyper.length_scale));
            assert!(close(h.signal_var, res.hyper.signal_var));
            assert!(close(h.noise_var, res.hyper.noise_var));
            let o: SmoothOptions = serde_json::from_value(m["options"].clone()).unwrap();
            assert_eq!((o.kernel, o.scale), (kernel, scale));
            assert!(m["prior"]["log_length_scale"].is_array(), "{kernel}: prior");

            let header = std::fs::read_to_string(dir.join("series.csv")).unwrap();
            let header = header.lines().next().unwrap();
            assert_eq!(
                header.split(',').any(|c| c == "signal_var"),
                scale == ScaleMode::ClosedForm
            );

            // plot_bundle recomputes every drawn curve and refuses on a mismatch
            let rep = plot_bundle(&dir, &dir.join("figures/curves"), &PlotOptions::default())
                .unwrap_or_else(|e| panic!("{kernel} {scale:?}: {e}"));
            assert!(rep.max_difference < 1e-9, "{kernel} {scale:?}");
            let html = std::fs::read_to_string(&rep.html).unwrap();
            assert!(
                html.contains(kernel.label()),
                "{kernel}: label not on the page"
            );
            let svg = std::fs::read_to_string(&rep.svg).unwrap();
            assert!(!svg.contains("Matérn") || kernel.label().contains("Matérn"));
            let _ = std::fs::remove_dir_all(&dir);
        }
    }
}

#[test]
fn a_bundle_from_0_3_0_loads_and_plots_unchanged() {
    let dir = Path::new(FIXTURE).join("bundle_v030");
    let m = metadata(&dir);
    assert_eq!(m["format_version"], 1);
    assert!(m.get("scale").is_none() && m["hyper"].get("kernel").is_none());
    // Missing fields read as Matérn 5/2 and the ml scale.
    let h: Hyper = serde_json::from_value(m["hyper"].clone()).unwrap();
    assert_eq!(h.kernel, KernelKind::Matern52);
    let o: SmoothOptions = serde_json::from_value(m["options"].clone()).unwrap();
    assert_eq!((o.kernel, o.scale), (KernelKind::Matern52, ScaleMode::Ml));

    // The curves 0.3.0 wrote are reproduced by this version.
    let out = tmp("v030-plot");
    let rep = plot_bundle(&dir, &out.join("curves"), &PlotOptions::default()).unwrap();
    assert!(
        rep.max_difference < 1e-9,
        "max difference {}",
        rep.max_difference
    );
    let html = std::fs::read_to_string(&rep.html).unwrap();
    assert!(html.contains(KernelKind::Matern52.label()));
    let _ = std::fs::remove_dir_all(&out);

    // and smoothing its input again gives the same curves.csv
    let res = smooth(&input(), &SmoothOptions::default()).unwrap();
    let dir2 = tmp("v030-again");
    ptmcurve::bundle::write_bundle(&dir2, &input(), &res).unwrap();
    for f in ["curves.csv", "series.csv", "observations.csv"] {
        common::assert_csv_close(
            &std::fs::read_to_string(dir2.join(f)).unwrap(),
            &std::fs::read_to_string(dir.join(f)).unwrap(),
            &format!("{f} differs from 0.3.0"),
        );
    }
    let _ = std::fs::remove_dir_all(&dir2);
}

#[test]
fn a_format_2_bundle_from_0_4_0_loads_plots_and_is_reproduced() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/bundle_format2");
    let m = metadata(&dir);
    assert_eq!(m["format_version"], 2);
    assert!(m.get("entity_kind").is_none());
    let out = tmp("format2-plot");
    let rep = plot_bundle(&dir, &out.join("curves"), &PlotOptions::default()).unwrap();
    assert!(rep.max_difference < 1e-9);
    let _ = std::fs::remove_dir_all(&out);

    // the same run now: every format-2 column is unchanged
    let res = smooth(&input(), &SmoothOptions::default()).unwrap();
    let new = tmp("format2-again");
    ptmcurve::bundle::write_bundle(&new, &input(), &res).unwrap();
    for f in ["curves.csv", "series.csv", "observations.csv"] {
        common::assert_csv_close(
            &std::fs::read_to_string(new.join(f)).unwrap(),
            &std::fs::read_to_string(dir.join(f)).unwrap(),
            f,
        );
    }
    let _ = std::fs::remove_dir_all(&new);
}
