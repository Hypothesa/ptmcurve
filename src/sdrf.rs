//! SDRF-Proteomics design reader.
//!
//! One SDRF row describes one sample–data-file (and label) combination.
//! Columns used (matched case-insensitively):
//!
//! * `comment[data file]`: raw file name, matched to the quantified file's
//!   sample names (by exact name or by file stem);
//! * `source name`: sample name, also tried for matching;
//! * time: the first present of [`TIME_COLUMNS`] (`factor value[…]` before
//!   `characteristics[…]`); each value must carry a unit (`15 minute`, `2 h`,
//!   `0 hour`). Unitless values (e.g. `1`, `2`, `3`) and reserved words such
//!   as `not available` are errors, never guessed;
//! * condition: all other `factor value[…]` columns joined with `|`
//!   (`"all"` if there are none);
//! * replicate: `characteristics[biological replicate]`.
//!
//! A sample matching zero or several SDRF rows with different designs is an
//! error (e.g. SILAC/TMT channels of one data file need per-channel samples).
//!
//! Column names follow SDRF-Proteomics (bigbio/proteomics-sample-metadata,
//! v2.0.0 draft; v1.0.0 release). The time-column spellings were collected
//! from real files in bigbio/sdrf-annotated-datasets; the standard term is
//! `characteristics[sampling time]` (EFO:0000689).

use std::collections::BTreeMap;
use std::path::Path;

use crate::design::{Design, DesignSource, SampleDesign};
use crate::error::{Error, Result};
use crate::ingest::RawTable;

fn stem(s: &str) -> &str {
    let base = s.rsplit(['/', '\\']).next().unwrap_or(s);
    match base.rfind('.') {
        Some(i) if i > 0 => &base[..i],
        _ => base,
    }
}

/// Accepted time columns, in priority order (lowercased).
pub const TIME_COLUMNS: [&str; 8] = [
    "factor value[sampling time]",
    "factor value[time]",
    "factor value[time point]",
    "factor value[timepoint]",
    "characteristics[sampling time]",
    "characteristics[time]",
    "characteristics[time point]",
    "characteristics[timepoint]",
];

/// Parse "15 minute", "2h", "30 min", "0.5 hour" → (value, unit).
pub(crate) fn parse_time_with_unit(s: &str) -> Option<(f64, &'static str)> {
    let s = s.trim().to_ascii_lowercase();
    let split = s.find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-'))?;
    let (num, unit) = s.split_at(split);
    let v: f64 = num.trim().parse().ok()?;
    Some((v, normalise_unit(unit)?))
}

/// Canonical spelling of a time unit (`"minutes"` → `"min"`), if known.
pub(crate) fn normalise_unit(unit: &str) -> Option<&'static str> {
    let unit = match unit.trim().to_ascii_lowercase().as_str() {
        "s" | "sec" | "second" | "seconds" => "s",
        "m" | "min" | "mins" | "minute" | "minutes" => "min",
        "h" | "hr" | "hrs" | "hour" | "hours" => "h",
        "d" | "day" | "days" => "d",
        "week" | "weeks" | "wk" => "week",
        "month" | "months" => "month",
        "year" | "years" => "year",
        _ => return None,
    };
    Some(unit)
}

/// `v` in canonical `unit` → minutes. Months and years have no fixed length
/// and are refused.
pub(crate) fn to_minutes(v: f64, unit: &str) -> Option<f64> {
    Some(match unit {
        "s" => v / 60.0,
        "min" => v,
        "h" => v * 60.0,
        "d" => v * 1440.0,
        "week" => v * 10080.0,
        _ => return None,
    })
}

/// Build a [`Design`] for `samples` from a parsed SDRF table.
pub fn design_from_sdrf(t: &RawTable, path: &Path, samples: &[String]) -> Result<Design> {
    let lower: Vec<String> = t
        .headers
        .iter()
        .map(|h| h.to_ascii_lowercase().replace(" [", "["))
        .collect();
    let col = |n: &str| lower.iter().position(|h| h == n);
    let err = |m: String| Error::Design(format!("{}: {m}", path.display()));
    let c_src = col("source name").ok_or_else(|| err("no `source name` column".into()))?;
    let c_file = col("comment[data file]");
    let c_time = TIME_COLUMNS
        .iter()
        .find_map(|n| col(n))
        .ok_or_else(|| err(format!("no time column (looked for {TIME_COLUMNS:?})")))?;
    let time_cols: Vec<usize> = TIME_COLUMNS.iter().filter_map(|n| col(n)).collect();
    let c_rep = col("characteristics[biological replicate]");
    let factor_cols: Vec<usize> = lower
        .iter()
        .enumerate()
        .filter(|(i, h)| h.starts_with("factor value[") && !time_cols.contains(i))
        .map(|(i, _)| i)
        .collect();

    struct Row {
        keys: Vec<String>,
        cond: String,
        rep: String,
        time: (f64, &'static str),
    }
    let mut rows = Vec::new();
    for (i, r) in t.rows.iter().enumerate() {
        let time = parse_time_with_unit(&r[c_time]).ok_or_else(|| {
            err(format!(
                "row {}: time {:?} has no recognised unit",
                i + 2,
                r[c_time]
            ))
        })?;
        let mut keys = vec![r[c_src].clone()];
        if let Some(c) = c_file {
            keys.push(r[c].clone());
            keys.push(stem(&r[c]).to_string());
        }
        let cond = if factor_cols.is_empty() {
            "all".to_string()
        } else {
            factor_cols
                .iter()
                .map(|&c| r[c].clone())
                .collect::<Vec<_>>()
                .join("|")
        };
        let rep = c_rep
            .map(|c| r[c].clone())
            .unwrap_or_else(|| r[c_src].clone());
        rows.push(Row {
            keys,
            cond,
            rep,
            time,
        });
    }
    let mut units: Vec<&str> = rows.iter().map(|r| r.time.1).collect();
    units.sort_unstable();
    units.dedup();
    if units.len() > 1 {
        return Err(err(format!(
            "mixed time units {units:?} in one file; use one unit for every sample"
        )));
    }
    let unit = units.first().copied().unwrap_or("min");
    if to_minutes(1.0, unit).is_none() {
        return Err(err(format!(
            "time unit {unit:?} has no fixed length in minutes"
        )));
    }

    let mut out = Vec::new();
    let mut notes = vec![];
    let mut how: BTreeMap<&str, usize> = BTreeMap::new();
    for s in samples {
        let hits: Vec<&Row> = rows
            .iter()
            .filter(|r| r.keys.iter().any(|k| k == s))
            .collect();
        let mut designs: Vec<(String, String, u64)> = hits
            .iter()
            .map(|r| {
                let t = to_minutes(r.time.0, r.time.1).unwrap();
                (r.cond.clone(), r.rep.clone(), t.to_bits())
            })
            .collect();
        designs.sort();
        designs.dedup();
        match designs.len() {
            0 => {
                return Err(err(format!(
                    "sample {s:?} matches no `source name` or `comment[data file]`"
                )));
            }
            1 => {
                *how.entry(if hits[0].keys[0] == *s {
                    "source name"
                } else {
                    "data file"
                })
                .or_default() += 1;
                let (c, r, t) = designs.pop().unwrap();
                out.push(SampleDesign {
                    sample: s.clone(),
                    condition: c,
                    replicate: r,
                    time: f64::from_bits(t),
                    tech_replicate: None,
                    exclude: None,
                });
            }
            _ => {
                return Err(err(format!(
                    "sample {s:?} matches SDRF rows with different designs"
                )));
            }
        }
    }
    notes.push(format!("matched samples by {how:?}"));
    if unit != "min" {
        notes.push(format!("times converted from {unit} to minutes"));
    }
    if c_rep.is_none() {
        notes.push("no `characteristics[biological replicate]`; replicate = source name".into());
    }
    Ok(Design {
        samples: out,
        time_unit: "min".to_string(),
        source: DesignSource::Sdrf {
            path: path.display().to_string(),
        },
        notes,
    })
}
