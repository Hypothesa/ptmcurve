//! Experimental design: condition, replicate and time for every sample.
//!
//! No quantified file contains the design, so it is the one external input.
//! [`resolve`] tries, in order:
//!
//! 1. an explicit design file, if given: an SDRF-Proteomics file (detected
//!    by its `source name` column) or a minimal design table with columns
//!    `sample, condition, replicate, time, time_unit` and optional
//!    `tech_replicate` (a technical unit within a biological replicate, e.g.
//!    an enrichment; see [`crate::gp::ReplicateNoise`]) and `exclude` (a
//!    non-empty reason drops that sample, and the reason is kept in the
//!    provenance);
//! 2. an SDRF file next to the input (`*.sdrf.tsv` in the same directory);
//! 3. the sample names, only when every name matches one unambiguous pattern
//!    (see [`infer_from_names`]);
//! 4. otherwise an error that lists the samples and asks for a design table.
//!
//! Times are always returned in minutes ([`Design::time_unit`] is `"min"`).
//! Every source must give one time unit (`s`, `min`, `h`, `d`, `week` or a
//! spelled-out form) for all its samples; mixed units in one file are an
//! error, and months / years (no fixed length) are refused.
//!
//! Every sample in the data must be covered; nothing is guessed silently, and
//! [`Design::source`] and [`Design::notes`] say how the design was obtained.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use serde::Serialize;

use crate::error::{Error, Result};
use crate::ingest::{FileFormat, read_raw};
use crate::sdrf::{normalise_unit, to_minutes};

/// Design of one sample.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SampleDesign {
    /// Sample name as in the quantified file.
    pub sample: String,
    /// Condition label.
    pub condition: String,
    /// Replicate label.
    pub replicate: String,
    /// Time in [`Design::time_unit`].
    pub time: f64,
    /// Technical replicate within (time, replicate), if the design has one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tech_replicate: Option<String>,
    /// Why this sample is excluded, if it is. Excluded samples are not used.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub exclude: Option<String>,
}

/// How the design was obtained.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum DesignSource {
    /// Minimal design table.
    Table {
        /// Path.
        path: String,
    },
    /// SDRF-Proteomics file.
    Sdrf {
        /// Path.
        path: String,
    },
    /// Parsed from sample names.
    SampleNames {
        /// Pattern description.
        pattern: String,
    },
}

/// The resolved design.
#[derive(Debug, Clone, Serialize)]
pub struct Design {
    /// Per-sample entries, in data sample order.
    pub samples: Vec<SampleDesign>,
    /// Unit of `time`: always `"min"` (inputs are converted).
    pub time_unit: String,
    /// Where it came from.
    pub source: DesignSource,
    /// What was inferred or matched, for the report.
    pub notes: Vec<String>,
}

impl Design {
    /// Look up one sample.
    pub fn get(&self, sample: &str) -> Option<&SampleDesign> {
        self.samples.iter().find(|s| s.sample == sample)
    }
}

/// Resolve the design for `samples` of the data file `data_path`.
pub fn resolve(samples: &[String], data_path: &Path, explicit: Option<&Path>) -> Result<Design> {
    if let Some(p) = explicit {
        return read_design_file(p, samples);
    }
    let dir = data_path.parent().unwrap_or(Path::new("."));
    let sdrfs: Vec<PathBuf> = std::fs::read_dir(if dir.as_os_str().is_empty() {
        Path::new(".")
    } else {
        dir
    })?
    .filter_map(|e| e.ok().map(|e| e.path()))
    .filter(|p| {
        p.file_name()
            .and_then(|n| n.to_str())
            .is_some_and(|n| n.to_ascii_lowercase().ends_with(".sdrf.tsv"))
    })
    .collect();
    match sdrfs.len() {
        1 => return read_design_file(&sdrfs[0], samples),
        0 => {}
        _ => {
            return Err(Error::Design(format!(
                "several SDRF files next to the input ({}); pass one explicitly",
                sdrfs
                    .iter()
                    .map(|p| p.display().to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            )));
        }
    }
    infer_from_names(samples).map_err(|why| {
        Error::Design(format!(
            "no SDRF file found and the sample names do not determine the design ({why}).\n\
             Provide a design table (CSV/TSV) with columns sample, condition, replicate, time, time_unit \
             covering these {} samples: {}",
            samples.len(),
            samples.join(", ")
        ))
    })
}

fn read_design_file(path: &Path, samples: &[String]) -> Result<Design> {
    let t = read_raw(path)?;
    if t.format == FileFormat::MzTab {
        return Err(Error::Design(format!(
            "{} is mzTab, not a design file",
            path.display()
        )));
    }
    let lower: Vec<String> = t.headers.iter().map(|h| h.to_ascii_lowercase()).collect();
    if lower.iter().any(|h| h == "source name") {
        return crate::sdrf::design_from_sdrf(&t, path, samples);
    }
    let col = |n: &str| lower.iter().position(|h| h == n);
    let need = |n: &str| {
        col(n).ok_or_else(|| {
            Error::Design(format!(
                "{}: design table needs a {n:?} column",
                path.display()
            ))
        })
    };
    let (cs, cc, cr, ct) = (
        need("sample")?,
        need("condition")?,
        need("replicate")?,
        need("time")?,
    );
    let cu = need("time_unit")?;
    let (ctr, cx) = (col("tech_replicate"), col("exclude"));
    let opt = |r: &Vec<String>, c: Option<usize>| {
        c.map(|c| r[c].trim().to_string()).filter(|v| !v.is_empty())
    };
    let mut map = BTreeMap::new();
    let mut units = Vec::new();
    for (i, r) in t.rows.iter().enumerate() {
        let exclude = opt(r, cx);
        let time: f64 = match r[ct].trim().parse() {
            Ok(t) => t,
            // An excluded sample need not have a usable time.
            Err(_) if exclude.is_some() => f64::NAN,
            Err(_) => {
                return Err(Error::Design(format!(
                    "{} row {}: time {:?} is not a number",
                    path.display(),
                    i + 2,
                    r[ct]
                )));
            }
        };
        if exclude.is_none() {
            let u = normalise_unit(&r[cu]).ok_or_else(|| {
                Error::Design(format!(
                    "{} row {}: time_unit {:?} is missing or not a known unit",
                    path.display(),
                    i + 2,
                    r[cu]
                ))
            })?;
            units.push(u);
        }
        if map
            .insert(
                r[cs].clone(),
                (r[cc].clone(), r[cr].clone(), time, opt(r, ctr), exclude),
            )
            .is_some()
        {
            return Err(Error::Design(format!(
                "{}: sample {:?} listed twice",
                path.display(),
                r[cs]
            )));
        }
    }
    units.sort_unstable();
    units.dedup();
    if units.len() > 1 {
        return Err(Error::Design(format!(
            "{}: mixed time units {units:?} in one file; use one unit for every sample",
            path.display()
        )));
    }
    let unit = units.first().copied().unwrap_or("min");
    if to_minutes(1.0, unit).is_none() {
        return Err(Error::Design(format!(
            "{}: time unit {unit:?} has no fixed length in minutes",
            path.display()
        )));
    }
    let missing: Vec<&String> = samples.iter().filter(|s| !map.contains_key(*s)).collect();
    if !missing.is_empty() {
        return Err(Error::Design(format!(
            "{}: no entry for samples {missing:?}",
            path.display()
        )));
    }
    let extra = map.len() - samples.len();
    let mut notes = vec![];
    if unit != "min" {
        notes.push(format!("times converted from {unit} to minutes"));
    }
    if extra > 0 {
        notes.push(format!(
            "{extra} design rows have no matching sample in the data"
        ));
    }
    for s in samples {
        if let Some(why) = &map[s].4 {
            notes.push(format!("sample {s:?} excluded: {why}"));
        }
    }
    Ok(Design {
        samples: samples
            .iter()
            .map(|s| {
                let (c, r, t, tr, x) = map[s].clone();
                SampleDesign {
                    sample: s.clone(),
                    condition: c,
                    replicate: r,
                    time: to_minutes(t, unit).unwrap(),
                    tech_replicate: tr,
                    exclude: x,
                }
            })
            .collect(),
        time_unit: "min".into(),
        source: DesignSource::Table {
            path: path.display().to_string(),
        },
        notes,
    })
}

/// Parse a time token with an explicit unit: `15min`, `2h`, `30s`, `0.5hr`, `1d`.
fn time_token(tok: &str) -> Option<(f64, &'static str)> {
    let lower = tok.to_ascii_lowercase();
    let split = lower.find(|c: char| !(c.is_ascii_digit() || c == '.'))?;
    if split == 0 {
        return None;
    }
    let (num, unit) = lower.split_at(split);
    let v: f64 = num.parse().ok()?;
    let unit = match unit {
        "s" | "sec" | "secs" => "s",
        "m" | "min" | "mins" => "min",
        "h" | "hr" | "hrs" | "hour" | "hours" => "h",
        "d" | "day" | "days" => "d",
        _ => return None,
    };
    Some((v, unit))
}

/// Replicate token: `1`, `r1`, `rep1`, `R2`, `br3`.
fn rep_token(tok: &str) -> Option<String> {
    let l = tok.to_ascii_lowercase();
    let digits = ["rep", "br", "r", ""].iter().find_map(|p| {
        l.strip_prefix(p)
            .filter(|d| !d.is_empty() && d.chars().all(|c| c.is_ascii_digit()))
    })?;
    Some(digits.to_string())
}

/// Infer the design from sample names.
///
/// Names are split on `_`, `-`, `.` and spaces. A name is accepted only if
/// exactly one token is a number with an explicit time unit (`s`, `sec`,
/// `m`, `min`, `h`, `hr`, `d`, …) and the **last** token is a replicate
/// (`1`, `r1`, `rep1`, `br1`) distinct from the time token. The condition is
/// the remaining tokens joined with `_` (empty → `"all"`). Every sample must
/// match, all with the same time unit; times are returned in minutes. A bare number is never taken
/// as a time, and a replicate index is never taken as a time.
///
/// ```
/// use phospho_velocity::design::infer_from_names;
/// let s: Vec<String> = ["EGF_0min_1", "EGF_15min_1", "EGF_60min_2"].iter().map(|s| s.to_string()).collect();
/// let d = infer_from_names(&s).unwrap();
/// assert_eq!(d.samples[1].time, 15.0);
/// assert_eq!(d.samples[2].replicate, "2");
/// // replicate-only names are refused
/// let s: Vec<String> = ["ES2_1", "ES2_2", "ES2_3"].iter().map(|s| s.to_string()).collect();
/// assert!(infer_from_names(&s).is_err());
/// ```
pub fn infer_from_names(samples: &[String]) -> std::result::Result<Design, String> {
    if samples.is_empty() {
        return Err("no samples".into());
    }
    let mut parsed = Vec::new();
    for s in samples {
        let toks: Vec<&str> = s
            .split(['_', '-', '.', ' '])
            .filter(|t| !t.is_empty())
            .collect();
        let times: Vec<(usize, (f64, &str))> = toks
            .iter()
            .enumerate()
            .filter_map(|(i, t)| time_token(t).map(|x| (i, x)))
            .collect();
        if times.len() != 1 {
            return Err(format!(
                "sample {s:?} has {} tokens with a time unit, need exactly 1",
                times.len()
            ));
        }
        let (ti, (tv, tu)) = times[0];
        let last = toks.len() - 1;
        if ti == last {
            return Err(format!(
                "sample {s:?} has no replicate token after the time"
            ));
        }
        let rep = rep_token(toks[last])
            .ok_or_else(|| format!("last token of {s:?} is not a replicate index"))?;
        let cond: Vec<&str> = toks
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != ti && *i != last)
            .map(|(_, t)| *t)
            .collect();
        parsed.push((
            s.clone(),
            if cond.is_empty() {
                "all".to_string()
            } else {
                cond.join("_")
            },
            rep,
            tv,
            tu,
        ));
    }
    let mut units: Vec<&str> = parsed.iter().map(|p| p.4).collect();
    units.sort_unstable();
    units.dedup();
    if units.len() > 1 {
        return Err(format!(
            "sample names mix time units {units:?}; use one unit for every sample"
        ));
    }
    let unit = units[0];
    if to_minutes(1.0, unit).is_none() {
        return Err(format!("time unit {unit:?} has no fixed length in minutes"));
    }
    let mut notes = vec![format!(
        "design inferred from {} sample names",
        samples.len()
    )];
    if unit != "min" {
        notes.push(format!("times converted from {unit} to minutes"));
    }
    let entries: Vec<SampleDesign> = parsed
        .into_iter()
        .map(|(s, c, r, v, u)| SampleDesign {
            sample: s,
            condition: c,
            replicate: r,
            time: to_minutes(v, u).unwrap(),
            tech_replicate: None,
            exclude: None,
        })
        .collect();
    let mut seen = std::collections::HashSet::new();
    for e in &entries {
        if !seen.insert((e.condition.clone(), e.replicate.clone(), e.time.to_bits())) {
            return Err(format!(
                "two samples map to the same (condition, replicate, time): {:?}",
                e
            ));
        }
    }
    for e in &entries {
        notes.push(format!(
            "{} → condition {:?}, replicate {:?}, time {} min",
            e.sample, e.condition, e.replicate, e.time
        ));
    }
    Ok(Design {
        samples: entries,
        time_unit: "min".into(),
        source: DesignSource::SampleNames {
            pattern: "<condition tokens>_<number><time unit>_<replicate>".into(),
        },
        notes,
    })
}
