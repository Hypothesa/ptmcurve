//! Optional adapter: MaxQuant `Phospho (STY)Sites.txt` → long table.
//!
//! The adapter needs a **sample sheet** naming each quantification column and
//! its condition, replicate and time; nothing is inferred from column names.
//!
//! ```text
//! column            condition  replicate  time
//! Intensity ES2_1   ES2        1          0
//! Intensity ES2_2   ES2        1          15
//! ```
//!
//! Rules, all reported in [`AdapterReport`]:
//!
//! * rows with `Potential contaminant == "+"` or `Reverse == "+"` are removed
//!   (decoys and contaminants are not sites);
//! * a quantity of exactly 0 is MaxQuant's "not quantified" and becomes a
//!   missing value (kept, not dropped);
//! * the value is transformed with [`ValueTransform`] (default log2);
//! * no localization-probability filter unless `min_localization_prob` is set.
//!
//! `site_id` is `<first leading protein>_<amino acid><first position>`, as in
//! the Python reference.

use std::collections::HashMap;
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::data::Observation;
use crate::error::{Error, Result};

/// Transformation applied to the selected MaxQuant column.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum ValueTransform {
    /// `log2(x)`; non-positive values become missing.
    #[default]
    Log2,
    /// Use as is.
    Identity,
}

/// One sample-sheet entry.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SampleEntry {
    /// Exact MaxQuant column name.
    pub column: String,
    /// Condition label.
    pub condition: String,
    /// Replicate label.
    pub replicate: String,
    /// Time in the dataset's time unit.
    pub time: f64,
}

/// Adapter options.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdapterOptions {
    /// Transformation of the quantity.
    pub transform: ValueTransform,
    /// Drop sites with `Localization prob` below this value (off by default).
    pub min_localization_prob: Option<f64>,
}

impl Default for AdapterOptions {
    fn default() -> Self {
        Self {
            transform: ValueTransform::Log2,
            min_localization_prob: None,
        }
    }
}

/// Counts of what the adapter did.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct AdapterReport {
    /// Data rows in the input file.
    pub n_input_rows: usize,
    /// Rows removed as contaminants.
    pub n_contaminant: usize,
    /// Rows removed as reverse decoys.
    pub n_reverse: usize,
    /// Rows removed by the localization filter.
    pub n_low_localization: usize,
    /// Sites written.
    pub n_sites: usize,
    /// Observations written.
    pub n_observations: usize,
    /// Of those, missing (empty, 0, or non-positive before log2).
    pub n_missing: usize,
    /// Options used.
    pub options: Option<AdapterOptions>,
    /// Sample sheet used.
    pub samples: Vec<SampleEntry>,
}

/// Read a sample sheet (CSV, or TSV for `.tsv`/`.txt`) with columns
/// `column, condition, replicate, time`.
pub fn read_sample_sheet(path: impl AsRef<Path>) -> Result<Vec<SampleEntry>> {
    let path = path.as_ref();
    let delim = match path.extension().and_then(|e| e.to_str()) {
        Some("tsv") | Some("txt") => b'\t',
        _ => b',',
    };
    let mut rdr = csv::ReaderBuilder::new().delimiter(delim).from_path(path)?;
    let mut out = Vec::new();
    for r in rdr.deserialize() {
        let e: SampleEntry = r?;
        if !e.time.is_finite() {
            return Err(Error::InvalidInput(format!(
                "sample sheet: time for {:?} is not finite",
                e.column
            )));
        }
        out.push(e);
    }
    if out.is_empty() {
        return Err(Error::InvalidInput("sample sheet is empty".into()));
    }
    Ok(out)
}

/// Parse a MaxQuant sites table into long-table observations.
pub fn read_sites(
    path: impl AsRef<Path>,
    samples: &[SampleEntry],
    opts: &AdapterOptions,
) -> Result<(Vec<Observation>, AdapterReport)> {
    let mut rdr = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .quoting(false)
        .flexible(true)
        .from_path(path.as_ref())?;
    let headers = rdr.headers()?.clone();
    let idx: HashMap<&str, usize> = headers.iter().enumerate().map(|(i, h)| (h, i)).collect();
    let need = |n: &str| {
        idx.get(n)
            .copied()
            .ok_or_else(|| Error::InvalidInput(format!("MaxQuant file has no column {n:?}")))
    };
    let c_prot = need("Leading proteins")?;
    let c_aa = need("Amino acid")?;
    let c_pos = need("Positions within proteins")?;
    let c_cont = idx.get("Potential contaminant").copied();
    let c_rev = idx.get("Reverse").copied();
    let c_loc = idx.get("Localization prob").copied();
    if opts.min_localization_prob.is_some() && c_loc.is_none() {
        return Err(Error::InvalidInput(
            "min_localization_prob set but no 'Localization prob' column".into(),
        ));
    }
    let cols: Vec<usize> = samples
        .iter()
        .map(|s| need(&s.column))
        .collect::<Result<_>>()?;

    let mut rep = AdapterReport {
        options: Some(opts.clone()),
        samples: samples.to_vec(),
        ..Default::default()
    };
    let mut obs = Vec::new();
    for rec in rdr.records() {
        let rec = rec?;
        rep.n_input_rows += 1;
        let f = |c: usize| rec.get(c).unwrap_or("").trim();
        if c_cont.is_some_and(|c| f(c) == "+") {
            rep.n_contaminant += 1;
            continue;
        }
        if c_rev.is_some_and(|c| f(c) == "+") {
            rep.n_reverse += 1;
            continue;
        }
        if let (Some(min), Some(c)) = (opts.min_localization_prob, c_loc) {
            let lp: f64 = f(c).parse().unwrap_or(f64::NAN);
            if lp.is_nan() || lp < min {
                rep.n_low_localization += 1;
                continue;
            }
        }
        let protein = f(c_prot).split(';').next().unwrap_or("").trim();
        let pos = f(c_pos).split(';').next().unwrap_or("").trim();
        let site_id = format!("{protein}_{}{pos}", f(c_aa));
        rep.n_sites += 1;
        for (s, &c) in samples.iter().zip(&cols) {
            let raw: f64 = f(c).parse().unwrap_or(f64::NAN);
            let value = match opts.transform {
                _ if raw == 0.0 => f64::NAN,
                ValueTransform::Log2 if raw > 0.0 => raw.log2(),
                ValueTransform::Log2 => f64::NAN,
                ValueTransform::Identity => raw,
            };
            if !value.is_finite() {
                rep.n_missing += 1;
            }
            obs.push(Observation {
                site_id: site_id.clone(),
                condition: s.condition.clone(),
                replicate: s.replicate.clone(),
                time: s.time,
                value: if value.is_finite() { value } else { f64::NAN },
                sigma: None,
            });
        }
    }
    rep.n_observations = obs.len();
    Ok((obs, rep))
}

/// Write observations as a long table (CSV, or TSV for `.tsv`).
pub fn write_long_table(path: impl AsRef<Path>, obs: &[Observation]) -> Result<()> {
    let path = path.as_ref();
    let delim = if path.extension().and_then(|e| e.to_str()) == Some("tsv") {
        b'\t'
    } else {
        b','
    };
    let mut w = csv::WriterBuilder::new().delimiter(delim).from_path(path)?;
    w.write_record([
        "site_id",
        "condition",
        "replicate",
        "time",
        "value",
        "sigma",
    ])?;
    for o in obs {
        let v = if o.value.is_finite() {
            format!("{:?}", o.value)
        } else {
            String::new()
        };
        let s = o.sigma.map(|s| format!("{s:?}")).unwrap_or_default();
        w.write_record([
            o.site_id.as_str(),
            &o.condition,
            &o.replicate,
            &format!("{:?}", o.time),
            &v,
            &s,
        ])?;
    }
    w.flush()?;
    Ok(())
}
