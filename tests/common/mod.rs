//! Comparison against fixtures written on another machine.
//!
//! The regression fixtures (`bundle_v030`, `bundle_kernels`,
//! `matern52_baseline.json`) were written on Linux x86-64. On that platform
//! they must be reproduced exactly (or to the test's strict tolerance). On
//! other platforms floating-point results differ in the last digits (fused
//! multiply-add on aarch64, other `exp`/`ln` implementations), and the
//! hyperparameter optimiser then stops a few ulps elsewhere: about 1e-9
//! relative in the curves. There numbers are compared to [`CROSS_TOL`] and
//! the optimiser's trace (iteration counts, per-start results, final
//! gradient norm) is skipped.
#![allow(dead_code)]

use serde_json::Value;

/// Relative tolerance (relative above 1) off the reference platform.
pub const CROSS_TOL: f64 = 1e-6;

/// The platform the fixtures were written on. `PTMCURVE_TEST_CROSS_PLATFORM=1`
/// forces the tolerant comparison, to exercise it on that platform.
pub fn reference_platform() -> bool {
    cfg!(all(target_os = "linux", target_arch = "x86_64"))
        && std::env::var_os("PTMCURVE_TEST_CROSS_PLATFORM").is_none()
}

/// The optimiser's trace (JSON keys, CSV columns), not compared off the
/// reference platform: iteration counts and the final gradient norm. The
/// convergence flag and every result are still compared.
const TRACE: [&str; 5] = [
    "iterations",
    "starts",
    "grad_norm",
    "fit_iterations",
    "fit_grad_norm",
];

fn close(x: f64, y: f64) -> bool {
    x == y || (x - y).abs() <= CROSS_TOL * y.abs().max(1.0)
}

/// Columns added by bundle format 3.
const FORMAT3: [&str; 8] = [
    "ptm_id",
    "protein",
    "gene",
    "residue",
    "position",
    "ptm",
    "noise_sd",
    "extrapolated",
];

/// `got` without the format-3 columns that the older table `want` lacks, so
/// that every column it has is compared unchanged.
fn as_older(got: &str, want: &str) -> String {
    let old: Vec<&str> = want.lines().next().unwrap_or("").split(',').collect();
    let header: Vec<&str> = got.lines().next().unwrap_or("").split(',').collect();
    let keep: Vec<bool> = header
        .iter()
        .map(|h| old.contains(h) || !FORMAT3.contains(h))
        .collect();
    got.lines()
        .map(|l| {
            let cells: Vec<&str> = l.split(',').collect();
            assert_eq!(cells.len(), keep.len(), "unexpected quoting: {l}");
            let kept: Vec<&str> = cells
                .iter()
                .zip(&keep)
                .filter_map(|(c, &k)| k.then_some(*c))
                .collect();
            kept.join(",") + "\n"
        })
        .collect()
}

/// Two CSV tables: identical on the reference platform; elsewhere the same
/// header and non-numeric fields, numbers to [`CROSS_TOL`].
pub fn assert_csv_close(got: &str, want: &str, what: &str) {
    let got = &as_older(got, want);
    if reference_platform() {
        assert_eq!(got, want, "{what}");
        return;
    }
    let (g, w): (Vec<_>, Vec<_>) = (got.lines().collect(), want.lines().collect());
    assert_eq!(g.len(), w.len(), "{what}: rows");
    assert_eq!(g.first(), w.first(), "{what}: header");
    let skip: Vec<bool> = w
        .first()
        .map(|h| h.split(',').map(|c| TRACE.contains(&c)).collect())
        .unwrap_or_default();
    for (i, (a, b)) in g.iter().zip(&w).enumerate() {
        let (fa, fb): (Vec<_>, Vec<_>) = (a.split(',').collect(), b.split(',').collect());
        assert_eq!(fa.len(), fb.len(), "{what}: line {i}: fields");
        for (j, (x, y)) in fa.iter().zip(&fb).enumerate() {
            if i > 0 && skip.get(j).copied().unwrap_or(false) {
                continue;
            }
            match (x.parse::<f64>(), y.parse::<f64>()) {
                (Ok(p), Ok(q)) if p.is_finite() && q.is_finite() => {
                    assert!(close(p, q), "{what}: line {i}: {x} vs {y}")
                }
                _ => assert_eq!(x, y, "{what}: line {i}"),
            }
        }
    }
}

/// Two JSON values: equal on the reference platform; elsewhere the same
/// keys and non-numeric values, numbers to [`CROSS_TOL`], trace skipped.
pub fn assert_json_close(got: &Value, want: &Value, path: &str) {
    if reference_platform() {
        assert_eq!(got, want, "{path}");
        return;
    }
    match (got, want) {
        (Value::Number(x), Value::Number(y)) => {
            let (x, y) = (x.as_f64().unwrap(), y.as_f64().unwrap());
            assert!(close(x, y), "{path}: {x:e} vs {y:e}");
        }
        (Value::Array(x), Value::Array(y)) => {
            assert_eq!(x.len(), y.len(), "{path}: length");
            for (i, (p, q)) in x.iter().zip(y).enumerate() {
                assert_json_close(p, q, &format!("{path}[{i}]"));
            }
        }
        (Value::Object(x), Value::Object(y)) => {
            assert_eq!(
                x.keys().collect::<Vec<_>>(),
                y.keys().collect::<Vec<_>>(),
                "{path}: keys"
            );
            for (k, p) in x {
                if !TRACE.contains(&k.as_str()) {
                    assert_json_close(p, &y[k], &format!("{path}.{k}"));
                }
            }
        }
        _ => assert_eq!(got, want, "{path}"),
    }
}
