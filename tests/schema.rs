//! Bundles validate against the JSON Schemas in `schema/`.
//!
//! The checker below covers the keywords those schemas use and fails on any
//! other, so a schema cannot gain a rule that is silently not tested.

use std::path::{Path, PathBuf};

use ptmcurve::data::{Dataset, DatasetMeta, ValueType, Warp};
use ptmcurve::smooth::{ScaleMode, SmoothOptions, smooth};
use serde_json::{Map, Value};

const TABLES: [&str; 8] = [
    "curves",
    "series",
    "observations",
    "covariance",
    "samples",
    "shapes",
    "stats",
    "contrasts",
];

fn schema(name: &str) -> Value {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("schema")
        .join(format!("{name}.schema.json"));
    serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap()
}

fn has_type(v: &Value, t: &str) -> bool {
    match t {
        "object" => v.is_object(),
        "array" => v.is_array(),
        "string" => v.is_string(),
        "number" => v.is_number(),
        "integer" => v.is_i64() || v.is_u64(),
        "boolean" => v.is_boolean(),
        "null" => v.is_null(),
        _ => panic!("unknown type {t}"),
    }
}

/// The only pattern used: the canonical ptm_id.
fn is_ptm_id(s: &str) -> bool {
    ptmcurve::identifiers::parse_ptm_id(s).is_some()
}

fn check(v: &Value, s: &Value, at: &str) -> Result<(), String> {
    let fail = |m: &str| Err(format!("{at}: {m}: {v}"));
    for (key, rule) in s.as_object().expect("schema object") {
        match key.as_str() {
            "$schema" | "$id" | "title" | "description" | "x-columns" => {}
            "type" => {
                let ok = match rule {
                    Value::String(t) => has_type(v, t),
                    Value::Array(ts) => ts.iter().any(|t| has_type(v, t.as_str().unwrap())),
                    _ => panic!("type"),
                };
                if !ok {
                    return fail("wrong type");
                }
            }
            "const" if v != rule => return fail("not the constant"),
            "const" => {}
            "enum" if !rule.as_array().unwrap().contains(v) => return fail("not allowed"),
            "enum" => {}
            "minimum" => {
                if v.as_f64().is_some_and(|x| x < rule.as_f64().unwrap()) {
                    return fail("below minimum");
                }
            }
            "pattern" => {
                if v.as_str().is_some_and(|x| !is_ptm_id(x)) {
                    return fail("not a ptm_id");
                }
            }
            "anyOf" => {
                if !rule
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|r| check(v, r, at).is_ok())
                {
                    return fail("matches no alternative");
                }
            }
            "required" => {
                for k in rule.as_array().unwrap() {
                    if v.as_object()
                        .is_some_and(|o| !o.contains_key(k.as_str().unwrap()))
                    {
                        return fail(&format!("missing {k}"));
                    }
                }
            }
            "properties" => {
                for (k, sub) in rule.as_object().unwrap() {
                    if let Some(x) = v.get(k) {
                        check(x, sub, &format!("{at}.{k}"))?;
                    }
                }
            }
            "additionalProperties" => {
                let named = s.get("properties").and_then(Value::as_object);
                for (k, x) in v.as_object().into_iter().flatten() {
                    if named.is_some_and(|p| p.contains_key(k)) {
                        continue;
                    }
                    match rule {
                        Value::Bool(true) => {}
                        Value::Bool(false) => return fail(&format!("unknown key {k}")),
                        sub => check(x, sub, &format!("{at}.{k}"))?,
                    }
                }
            }
            "propertyNames" => {
                for k in v.as_object().into_iter().flatten().map(|x| x.0) {
                    check(&Value::from(k.as_str()), rule, at)?;
                }
            }
            "items" => {
                for (i, x) in v.as_array().into_iter().flatten().enumerate() {
                    check(x, rule, &format!("{at}[{i}]"))?;
                }
            }
            other => panic!("schema keyword {other} is not tested"),
        }
    }
    Ok(())
}

/// A CSV field as the JSON value its column's schema expects.
fn value(field: &str, column: &Value) -> Value {
    if field.is_empty() {
        return Value::Null;
    }
    let types = column.get("type").map(Value::to_string).unwrap_or_default();
    if types.contains("string") {
        return field.into();
    }
    // numbers and booleans; anything else stays a string and fails the check
    serde_json::from_str(field).unwrap_or_else(|_| field.into())
}

fn check_table(dir: &Path, name: &str) -> usize {
    let s = schema(name);
    let props = s["properties"].as_object().unwrap();
    let mut rdr = csv::Reader::from_path(dir.join(format!("{name}.csv"))).unwrap();
    let header: Vec<String> = rdr.headers().unwrap().iter().map(str::to_string).collect();
    let expected: Vec<&str> = s["x-columns"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| c.as_str().unwrap())
        .filter(|c| {
            header.iter().any(|h| h == c)
                || s["required"].as_array().unwrap().iter().any(|r| r == c)
        })
        .collect();
    assert_eq!(header, expected, "{name}: columns");
    let mut n = 0;
    for rec in rdr.records() {
        let rec = rec.unwrap();
        let row: Map<String, Value> = header
            .iter()
            .zip(rec.iter())
            .map(|(h, f)| (h.clone(), value(f, &props[h])))
            .collect();
        check(&row.into(), &s, &format!("{name} row {n}")).unwrap();
        n += 1;
    }
    n
}

fn check_metadata(dir: &Path) -> Value {
    let m: Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("metadata.json")).unwrap()).unwrap();
    check(&m, &schema("metadata"), "metadata").unwrap();
    m
}

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("ptmcurve-schema-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

#[test]
fn every_table_and_the_metadata_validate() {
    let ds = Dataset::read_table(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/bundle_v030_input.csv"),
        DatasetMeta {
            dataset_id: "d".into(),
            time_unit: "min".into(),
            value_type: ValueType::Log2Intensity,
            warp: Warp::Log { offset: 1.0 },
        },
    )
    .unwrap();
    for scale in [ScaleMode::Ml, ScaleMode::ClosedForm] {
        let opts = SmoothOptions {
            scale,
            n_samples: 2,
            keep_covariance: true,
            shapes: true,
            ..Default::default()
        };
        let res = smooth(&ds, &opts).unwrap();
        let st = ptmcurve::stats::compute(&ds, &res, &Default::default()).unwrap();
        let dir = tmp(&format!("{scale:?}"));
        ptmcurve::bundle::write_bundle_with_stats(&dir, &ds, &res, None, &st).unwrap();
        check_metadata(&dir);
        for t in TABLES {
            if dir.join(format!("{t}.csv")).exists() {
                assert!(check_table(&dir, t) > 0, "{t}");
            } else {
                assert!(matches!(t, "stats" | "contrasts"), "{t} not written");
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[test]
fn the_checker_rejects_what_the_schema_forbids() {
    let s = schema("curves");
    let good = serde_json::json!({
        "site_id": "s", "condition": "c", "time": 1.0, "mean": 1.0, "sd": 0.1,
        "velocity_mean": 0.0, "velocity_sd": 0.1, "interpolated": false, "extrapolated": false
    });
    check(&good, &s, "row").unwrap();
    for (k, v) in [
        ("extrapolated", "no".into()),
        ("sd", Value::Null),
        ("x1", 1.into()),
    ] {
        let mut bad = good.clone();
        bad[k] = v;
        assert!(check(&bad, &s, "row").is_err(), "{k}");
    }
}
