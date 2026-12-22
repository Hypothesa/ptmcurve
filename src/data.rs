//! Input data model: a plain long table plus dataset metadata.
//!
//! One row per observation:
//!
//! | column | type | notes |
//! |---|---|---|
//! | `site_id` | string | opaque identifier |
//! | `condition` | string | cell line, treatment, … |
//! | `replicate` | string | opaque; replicates at the same time are separate observations |
//! | `time` | number | in `time_unit`; required and finite for every row |
//! | `value` | number or empty | empty / `NA` / `NaN` = missing, kept and reported |
//! | `sigma` | number or empty (optional column) | known measurement SD of `value` |
//!
//! Time comes from the table only: there is no built-in mapping from sample
//! names or replicate numbers to time points.

use std::collections::BTreeMap;
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};
use crate::gp::{MeanModel, SeriesData};

/// The quantity in the `value` column.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ValueType {
    /// Absolute log2 intensity (e.g. ~20–30 for MS1 intensities).
    Log2Intensity,
    /// log2 ratio against a reference channel or sample.
    Log2Ratio,
    /// log2 fold change against a baseline time point.
    Log2Fc,
}

impl ValueType {
    /// Default mean model: an unknown constant baseline for absolute
    /// intensities, zero for relative quantities.
    pub fn default_mean_model(self) -> MeanModel {
        match self {
            ValueType::Log2Intensity => MeanModel::Constant,
            ValueType::Log2Ratio | ValueType::Log2Fc => MeanModel::Zero,
        }
    }
}

impl std::str::FromStr for ValueType {
    type Err = Error;
    fn from_str(s: &str) -> Result<Self> {
        match s {
            "log2_intensity" => Ok(Self::Log2Intensity),
            "log2_ratio" => Ok(Self::Log2Ratio),
            "log2_fc" => Ok(Self::Log2Fc),
            _ => Err(Error::InvalidInput(format!(
                "unknown value_type {s:?} (expected log2_intensity, log2_ratio or log2_fc)"
            ))),
        }
    }
}

/// Monotone time warp \\(u = g(t)\\) applied before the GP.
///
/// Phospho time courses are usually front-loaded (e.g. 0, 1, 5, 15, 60 min);
/// a log warp lets one stationary length-scale cover both fast early and slow
/// late dynamics. Velocities are reported in original time units via the chain
/// rule \\(df/dt = g'(t)\, df/du\\).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Warp {
    /// \\(u = t\\).
    Identity,
    /// \\(u = \ln(t + c)\\), \\(c > 0\\); requires \\(t > -c\\).
    Log {
        /// Offset \\(c\\), in time units.
        offset: f64,
    },
}

impl Warp {
    /// \\(g(t)\\).
    pub fn apply(&self, t: f64) -> f64 {
        match *self {
            Warp::Identity => t,
            Warp::Log { offset } => (t + offset).ln(),
        }
    }

    /// \\(g'(t)\\).
    pub fn derivative(&self, t: f64) -> f64 {
        match *self {
            Warp::Identity => 1.0,
            Warp::Log { offset } => 1.0 / (t + offset),
        }
    }

    fn validate(&self, t: f64) -> Result<()> {
        if let Warp::Log { offset } = *self {
            if offset.is_nan() || offset <= 0.0 {
                return Err(Error::InvalidInput("log warp offset must be > 0".into()));
            }
            if (t + offset).is_nan() || t + offset <= 0.0 {
                return Err(Error::InvalidInput(format!(
                    "time {t} is not > -offset ({}) for the log warp",
                    -offset
                )));
            }
        }
        Ok(())
    }
}

/// Dataset-level metadata recorded in the output provenance.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DatasetMeta {
    /// Free-form dataset identifier (e.g. a PRIDE accession).
    pub dataset_id: String,
    /// Unit of the `time` column (e.g. `"min"`).
    pub time_unit: String,
    /// What `value` is.
    pub value_type: ValueType,
    /// Time warp.
    pub warp: Warp,
}

/// One row of the long table.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Observation {
    /// Site identifier.
    pub site_id: String,
    /// Condition.
    pub condition: String,
    /// Replicate label.
    pub replicate: String,
    /// Time in `time_unit`.
    pub time: f64,
    /// Observed value; NaN means missing.
    pub value: f64,
    /// Known measurement SD, if given.
    pub sigma: Option<f64>,
    /// Technical replicate within (time, replicate), e.g. an enrichment, if
    /// the design has one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tech_replicate: Option<String>,
}

/// The time units [`Dataset::into_minutes`] accepts, with their spellings
/// (case-insensitive) and length in minutes.
pub const TIME_UNITS: [(&str, &[&str], f64); 4] = [
    ("s", &["s", "sec", "second", "seconds"], 1.0 / 60.0),
    ("min", &["m", "min", "mins", "minute", "minutes"], 1.0),
    ("h", &["h", "hr", "hrs", "hour", "hours"], 60.0),
    ("d", &["d", "day", "days"], 1440.0),
];

/// (site, condition) identifying one series.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct SeriesKey {
    /// Site identifier.
    pub site_id: String,
    /// Condition.
    pub condition: String,
}

/// One (site, condition) series, ready for the GP.
#[derive(Debug, Clone)]
pub struct Series {
    /// Identifier.
    pub key: SeriesKey,
    /// Indices into [`Dataset::observations`] of all rows of this series,
    /// including missing values.
    pub rows: Vec<usize>,
    /// Finite observations in warped time.
    pub data: SeriesData,
    /// Original times of the finite observations (same order as `data`).
    pub times: Vec<f64>,
    /// Number of rows whose value was missing.
    pub n_missing: usize,
    /// Number of distinct observed times among finite observations.
    pub n_distinct_times: usize,
}

impl Series {
    /// First observed time (original units), if any.
    pub fn t_first(&self) -> Option<f64> {
        self.times.iter().copied().reduce(f64::min)
    }
    /// Last observed time (original units), if any.
    pub fn t_last(&self) -> Option<f64> {
        self.times.iter().copied().reduce(f64::max)
    }
}

/// Every column a long table may have. `site_id`, `condition`, `replicate`,
/// `time` and `value` are required; anything not listed here is an error.
///
/// `value_type` and `time_unit` restate the declared ones and must agree;
/// `imputed` = true requires an empty `value`. `sample`, `q_value` and the
/// identifier columns (see [`crate::identifiers`]) do not change the fit.
pub const LONG_TABLE_COLUMNS: [&str; 20] = [
    "site_id",
    "condition",
    "replicate",
    "time",
    "value",
    "sigma",
    "tech_replicate",
    "value_type",
    "time_unit",
    "imputed",
    "sample",
    "q_value",
    "ptm_id",
    "protein",
    "gene",
    "residue",
    "position",
    "ptm",
    "protein_group",
    "localization_prob",
];

/// A validated long table with its metadata.
#[derive(Debug, Clone)]
pub struct Dataset {
    /// Metadata.
    pub meta: DatasetMeta,
    /// All rows, in input order. Nothing is dropped or imputed.
    pub observations: Vec<Observation>,
}

impl Dataset {
    /// Build and validate a dataset.
    pub fn new(meta: DatasetMeta, observations: Vec<Observation>) -> Result<Self> {
        for (i, o) in observations.iter().enumerate() {
            if !o.time.is_finite() {
                return Err(Error::InvalidInput(format!("row {i}: time must be finite")));
            }
            meta.warp.validate(o.time)?;
            if o.value.is_infinite() {
                return Err(Error::InvalidInput(format!("row {i}: value is infinite")));
            }
            if o.sigma.is_some_and(|s| !s.is_finite() || s < 0.0) {
                return Err(Error::InvalidInput(format!(
                    "row {i}: sigma must be finite and >= 0"
                )));
            }
        }
        Ok(Self { meta, observations })
    }

    /// The same data with times in minutes, the unit of every bundle.
    ///
    /// `meta.time_unit` must be one of [`TIME_UNITS`]; anything else is an
    /// error. A warp's offset is then read in minutes.
    pub fn into_minutes(self) -> Result<Self> {
        let Self {
            mut meta,
            mut observations,
        } = self;
        let unit = meta.time_unit.trim().to_ascii_lowercase();
        let Some((_, _, factor)) = TIME_UNITS
            .iter()
            .find(|(_, spellings, _)| spellings.contains(&unit.as_str()))
        else {
            return Err(Error::InvalidInput(format!(
                "unknown time_unit {:?}; accepted: s, min, h, d",
                meta.time_unit
            )));
        };
        for o in &mut observations {
            o.time *= factor;
        }
        meta.time_unit = "min".into();
        Self::new(meta, observations)
    }

    /// Read a long table (CSV or TSV; delimiter from the extension, `.tsv`/`.txt` = tab).
    pub fn read_table(path: impl AsRef<Path>, meta: DatasetMeta) -> Result<Self> {
        let path = path.as_ref();
        let delim = match path.extension().and_then(|e| e.to_str()) {
            Some("tsv") | Some("txt") | Some("tab") => b'\t',
            _ => b',',
        };
        let mut rdr = csv::ReaderBuilder::new().delimiter(delim).from_path(path)?;
        Self::from_reader(&mut rdr, meta)
    }

    /// Read a long table from any `csv::Reader`.
    pub fn from_reader<R: std::io::Read>(
        rdr: &mut csv::Reader<R>,
        meta: DatasetMeta,
    ) -> Result<Self> {
        let headers = rdr.headers()?.clone();
        for (i, h) in headers.iter().enumerate() {
            let h = h.trim().trim_start_matches('\u{feff}');
            if !LONG_TABLE_COLUMNS.contains(&h) {
                return Err(Error::InvalidInput(format!(
                    "unknown column {h:?} (a long table has: {})",
                    LONG_TABLE_COLUMNS.join(", ")
                )));
            }
            if headers
                .iter()
                .take(i)
                .any(|x| x.trim() == headers[i].trim())
            {
                return Err(Error::InvalidInput(format!("column {h:?} appears twice")));
            }
        }
        let col = |name: &str| {
            headers
                .iter()
                .position(|h| h.trim().trim_start_matches('\u{feff}') == name)
        };
        let need = |name: &str| {
            col(name)
                .ok_or_else(|| Error::InvalidInput(format!("missing required column {name:?}")))
        };
        let (c_site, c_cond, c_rep, c_time, c_val) = (
            need("site_id")?,
            need("condition")?,
            need("replicate")?,
            need("time")?,
            need("value")?,
        );
        let c_sigma = col("sigma");
        let c_tech = col("tech_replicate");
        let c_imputed = col("imputed");
        // columns that restate the declared value type and time unit
        let value_type = serde_json::to_value(meta.value_type)?;
        let declared = [
            ("value_type", value_type.as_str().unwrap_or("").to_string()),
            ("time_unit", meta.time_unit.clone()),
        ]
        .map(|(name, want)| col(name).map(|c| (name, c, want)));
        let mut obs = Vec::new();
        for (i, rec) in rdr.records().enumerate() {
            let rec = rec?;
            let field = |c: usize| rec.get(c).unwrap_or("").trim();
            for (name, c, want) in declared.iter().flatten() {
                if field(*c) != want {
                    return Err(Error::InvalidInput(format!(
                        "row {}: {name} {:?} differs from the declared {want:?}",
                        i + 1,
                        field(*c)
                    )));
                }
            }
            let time = parse_num(field(c_time)).ok_or_else(|| {
                Error::InvalidInput(format!(
                    "row {}: time {:?} is not a number",
                    i + 1,
                    field(c_time)
                ))
            })?;
            let value = parse_num(field(c_val)).unwrap_or(f64::NAN);
            if value.is_nan() && !is_missing(field(c_val)) {
                return Err(Error::InvalidInput(format!(
                    "row {}: value {:?} is neither a number nor a missing marker",
                    i + 1,
                    field(c_val)
                )));
            }
            if let Some(c) = c_imputed {
                let imputed = match field(c).to_ascii_lowercase().as_str() {
                    "" | "false" | "0" => false,
                    "true" | "1" => true,
                    other => {
                        return Err(Error::InvalidInput(format!(
                            "row {}: imputed {other:?} is not true or false",
                            i + 1
                        )));
                    }
                };
                if imputed && !value.is_nan() {
                    return Err(Error::InvalidInput(format!(
                        "row {}: an imputed point must be sent as missing (empty value)",
                        i + 1
                    )));
                }
            }
            let sigma = match c_sigma {
                Some(c) if !is_missing(field(c)) => Some(parse_num(field(c)).ok_or_else(|| {
                    Error::InvalidInput(format!(
                        "row {}: sigma {:?} is not a number",
                        i + 1,
                        field(c)
                    ))
                })?),
                _ => None,
            };
            obs.push(Observation {
                site_id: field(c_site).to_string(),
                condition: field(c_cond).to_string(),
                replicate: field(c_rep).to_string(),
                time,
                value,
                sigma,
                tech_replicate: c_tech
                    .map(|c| field(c).to_string())
                    .filter(|t| !is_missing(t)),
            });
        }
        Self::new(meta, obs)
    }

    /// Group rows into (site, condition) series, sorted by key.
    ///
    /// Observations with the same time and replicate label form one
    /// biological unit, and with the same tech replicate as well one technical
    /// unit ([`SeriesData::bio`], [`SeriesData::tech`]). Labels are left empty
    /// when every unit holds a single observation, which is then the
    /// independent-noise model.
    pub fn series(&self) -> Vec<Series> {
        let mut groups: BTreeMap<SeriesKey, Vec<usize>> = BTreeMap::new();
        for (i, o) in self.observations.iter().enumerate() {
            groups
                .entry(SeriesKey {
                    site_id: o.site_id.clone(),
                    condition: o.condition.clone(),
                })
                .or_default()
                .push(i);
        }
        groups
            .into_iter()
            .map(|(key, rows)| {
                let mut used: Vec<usize> = rows
                    .iter()
                    .copied()
                    .filter(|&i| self.observations[i].value.is_finite())
                    .collect();
                used.sort_by(|&a, &b| {
                    self.observations[a]
                        .time
                        .partial_cmp(&self.observations[b].time)
                        .unwrap()
                });
                let times: Vec<f64> = used.iter().map(|&i| self.observations[i].time).collect();
                let data = SeriesData {
                    u: times.iter().map(|&t| self.meta.warp.apply(t)).collect(),
                    y: used.iter().map(|&i| self.observations[i].value).collect(),
                    obs_var: used
                        .iter()
                        .map(|&i| self.observations[i].sigma.map_or(0.0, |s| s * s))
                        .collect(),
                    bio: unit_labels(used.iter().map(|&i| {
                        let o = &self.observations[i];
                        (o.time.to_bits(), o.replicate.as_str(), None)
                    })),
                    tech: if used
                        .iter()
                        .all(|&i| self.observations[i].tech_replicate.is_some())
                    {
                        unit_labels(used.iter().map(|&i| {
                            let o = &self.observations[i];
                            (
                                o.time.to_bits(),
                                o.replicate.as_str(),
                                o.tech_replicate.as_deref(),
                            )
                        }))
                    } else {
                        Vec::new()
                    },
                };
                let mut distinct = times.clone();
                distinct.dedup();
                Series {
                    n_missing: rows.len() - used.len(),
                    n_distinct_times: distinct.len(),
                    key,
                    rows,
                    data,
                    times,
                }
            })
            .collect()
    }
}

/// Dense labels for unit keys; empty if no unit has two members.
fn unit_labels<'a>(keys: impl Iterator<Item = (u64, &'a str, Option<&'a str>)>) -> Vec<u32> {
    let mut ids: BTreeMap<(u64, &str, Option<&str>), u32> = BTreeMap::new();
    let labels: Vec<u32> = keys
        .map(|k| {
            let n = ids.len() as u32;
            *ids.entry(k).or_insert(n)
        })
        .collect();
    if ids.len() == labels.len() {
        Vec::new()
    } else {
        labels
    }
}

fn is_missing(s: &str) -> bool {
    matches!(s, "" | "NA" | "na" | "NaN" | "nan" | "null" | "NULL")
}

fn parse_num(s: &str) -> Option<f64> {
    if is_missing(s) {
        return None;
    }
    s.parse::<f64>().ok().filter(|v| !v.is_nan())
}
