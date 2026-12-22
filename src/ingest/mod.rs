//! Automatic ingestion of quantified proteomics output.
//!
//! [`read`] takes a file from any supported tool, identifies the tool and
//! version from its column signature, and dispatches to that tool's built-in
//! normaliser. The result is one canonical long table ([`CanonicalRow`]),
//! whatever the source. Users never configure column names; adding a tool or
//! version means adding a normaliser and a fixture (see `CONTRIBUTING.md`).
//!
//! Detection never guesses: if no signature matches completely, or more than
//! one tool matches, [`read`] fails and names the closest formats with the
//! columns that did not match.
//!
//! The experimental design (condition, replicate, time per sample) is not in
//! any quantified file; see [`crate::design`].
//!
//! # Supported formats
//!
//! | tool | file | site id | tested on a real file |
//! |---|---|---|---|
//! | MaxQuant | `Phospho (STY)Sites.txt` | protein position | yes (phospho) |
//! | MaxQuant | `evidence.txt` | peptide position | yes (no phospho in it) |
//! | FragPipe | IonQuant `combined_site_<mod>.tsv` (21–24); site table without `Protein ID` (18/19) | protein position | yes (phospho) |
//! | Spectronaut | PTM site report, Normal format | protein position | yes (phospho) |
//! | DIA-NN | `*.phosphosites_90/99.tsv` | protein position | header only |
//! | DIA-NN | main report (`.parquet` 2.x, `.tsv` ≤ 1.9) | peptide position | yes (no phospho in it) |
//! | Proteome Discoverer | PeptideGroups (2.4, 3.1) | protein position | yes (no phospho in it) |
//! | PEAKS | peptide export | peptide position | yes (no phospho in it) |
//! | Skyline | long custom report | peptide position | captions from Skyline source |
//! | mzTab 1.0 | peptide section (OpenMS) | peptide position | yes (phospho) |
//!
//! "Peptide position" means the export carries no protein coordinate for a
//! modification, so `site_id = <protein>|<peptide>|<residue><position in
//! peptide>` and `position` is empty. Each normaliser's module documents its
//! conventions; [`SourceProvenance::versions`] records what each variant was
//! tested on. Formats recognised but refused, with an explanation: Spectronaut
//! Run Pivot, Skyline isotope-label pivot, mzTab from software other than OpenMS.

pub(crate) mod common;
pub mod diann;
pub mod fragpipe;
pub mod maxquant;
pub mod mztab;
pub mod pd;
pub mod peaks;
pub mod skyline;
pub mod spectronaut;
pub mod table;

use std::collections::BTreeMap;
use std::path::Path;

use serde::Serialize;

use crate::data::ValueType;
use crate::error::{Error, Result};
pub use table::{FileFormat, RawTable, read_raw, sha256_file};

/// One quantified value of one site in one sample.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CanonicalRow {
    /// `<protein>_<residue><position>` when residue and position are known,
    /// otherwise the tool's own site key (documented per normaliser).
    pub site_id: String,
    /// Leading protein accession.
    pub protein: String,
    /// Gene name, if the file has one.
    pub gene: Option<String>,
    /// Modified residue (`S`, `T`, `Y`, …).
    pub residue: Option<char>,
    /// 1-based position in `protein`.
    pub position: Option<u32>,
    /// Sample (run / experiment) name exactly as in the file.
    pub sample: String,
    /// Value on the scale of [`Ingested::value_type`]; NaN = missing.
    pub value: f64,
    /// Measurement SD of `value`, if the tool reports one.
    pub sigma: Option<f64>,
    /// Localization probability (0–1), if reported.
    pub localization_prob: Option<f64>,
    /// q-value / FDR, if reported.
    pub q_value: Option<f64>,
    /// The proteins as reported, when the measurement maps to more than one
    /// (`protein` is then the first of them, and no `ptm_id` is assigned).
    pub protein_group: Option<String>,
}

impl CanonicalRow {
    /// Canonical site key.
    pub fn make_site_id(
        protein: &str,
        residue: Option<char>,
        position: Option<u32>,
    ) -> Option<String> {
        Some(format!("{protein}_{}{}", residue?, position?))
    }
}

/// Where the data came from.
#[derive(Debug, Clone, Serialize)]
pub struct SourceProvenance {
    /// Tool name, e.g. `"MaxQuant"`.
    pub tool: &'static str,
    /// File kind within the tool, e.g. `"Phospho (STY)Sites.txt"`.
    pub file_kind: &'static str,
    /// Matched signature variant.
    pub variant: &'static str,
    /// Versions this variant is known to cover, and the evidence for it.
    pub versions: &'static str,
    /// Input path as given.
    pub file: String,
    /// SHA-256 of the input file.
    pub sha256: String,
    /// Physical format.
    pub format: FileFormat,
}

/// Output of one normaliser.
#[derive(Debug, Clone, Default)]
pub struct Normalised {
    /// Canonical rows.
    pub rows: Vec<CanonicalRow>,
    /// Scale of `value`.
    pub value_type: Option<ValueType>,
    /// Input rows dropped, by reason.
    pub dropped: BTreeMap<String, usize>,
    /// Human-readable notes on decisions taken (scale transforms, column choice).
    pub notes: Vec<String>,
    /// Sample names in file order.
    pub samples: Vec<String>,
    /// The modification of the rows, when the file confirms it.
    pub ptm: Option<String>,
}

/// A fully ingested file.
#[derive(Debug, Clone, Serialize)]
pub struct Ingested {
    /// Provenance.
    pub source: SourceProvenance,
    /// Scale of `value` in every row.
    pub value_type: ValueType,
    /// Canonical rows.
    #[serde(skip)]
    pub rows: Vec<CanonicalRow>,
    /// Sample names in file order.
    pub samples: Vec<String>,
    /// Input rows dropped, by reason.
    pub dropped: BTreeMap<String, usize>,
    /// Notes on decisions taken.
    pub notes: Vec<String>,
    /// Number of distinct sites.
    pub n_sites: usize,
    /// See [`Normalised::ptm`].
    pub ptm: Option<String>,
}

/// A column rule in a signature.
#[derive(Debug, Clone, Copy)]
pub enum Col {
    /// Header equal to this.
    Exact(&'static str),
    /// At least one header starting with this prefix.
    Prefix(&'static str),
    /// At least one header ending with this suffix.
    Suffix(&'static str),
}

impl Col {
    fn matches(&self, t: &RawTable) -> bool {
        match *self {
            Col::Exact(s) => t.has(s),
            Col::Prefix(p) => t.headers.iter().any(|h| h.starts_with(p)),
            Col::Suffix(p) => t.headers.iter().any(|h| h.ends_with(p)),
        }
    }
    fn describe(&self) -> String {
        match *self {
            Col::Exact(s) => format!("{s:?}"),
            Col::Prefix(p) => format!("{p:?}*"),
            Col::Suffix(p) => format!("*{p:?}"),
        }
    }
}

/// A column signature identifying one tool/file kind/version variant.
#[derive(Debug, Clone, Copy)]
pub struct Signature {
    /// Variant label.
    pub variant: &'static str,
    /// Versions covered and evidence (docs URL or tested example file).
    pub versions: &'static str,
    /// All must be present.
    pub required: &'static [Col],
    /// None may be present (separates close variants).
    pub forbidden: &'static [Col],
}

/// A built-in normaliser for one tool and file kind.
pub trait Normaliser: Sync {
    /// Tool name.
    fn tool(&self) -> &'static str;
    /// File kind.
    fn file_kind(&self) -> &'static str;
    /// Signatures of the known version variants.
    fn signatures(&self) -> &'static [Signature];
    /// Convert a table matching `sig`.
    fn normalise(&self, t: &RawTable, sig: &Signature) -> Result<Normalised>;
}

/// All built-in normalisers.
pub fn registry() -> Vec<&'static dyn Normaliser> {
    vec![
        &maxquant::Sites,
        &maxquant::Evidence,
        &fragpipe::CombinedSite,
        &spectronaut::PtmSites,
        &diann::SiteMatrix,
        &diann::MainReport,
        &pd::PeptideGroups,
        &peaks::Peptides,
        &skyline::Report,
        &mztab::Peptides,
    ]
}

/// One candidate considered during detection.
#[derive(Debug, Clone, Serialize)]
pub struct Candidate {
    /// Tool.
    pub tool: &'static str,
    /// File kind.
    pub file_kind: &'static str,
    /// Variant.
    pub variant: &'static str,
    /// Required columns present / total.
    pub matched: usize,
    /// Total required columns.
    pub required: usize,
    /// Required columns missing.
    pub missing: Vec<String>,
    /// Forbidden columns present.
    pub forbidden_present: Vec<String>,
}

impl Candidate {
    fn full(&self) -> bool {
        self.missing.is_empty() && self.forbidden_present.is_empty()
    }
}

/// Score every signature against a table, best first.
pub fn candidates(t: &RawTable) -> Vec<(Candidate, &'static dyn Normaliser, Signature)> {
    let mut out = Vec::new();
    for n in registry() {
        for sig in n.signatures() {
            let missing: Vec<String> = sig
                .required
                .iter()
                .filter(|c| !c.matches(t))
                .map(Col::describe)
                .collect();
            let forbidden_present: Vec<String> = sig
                .forbidden
                .iter()
                .filter(|c| c.matches(t))
                .map(Col::describe)
                .collect();
            out.push((
                Candidate {
                    tool: n.tool(),
                    file_kind: n.file_kind(),
                    variant: sig.variant,
                    matched: sig.required.len() - missing.len(),
                    required: sig.required.len(),
                    missing,
                    forbidden_present,
                },
                n,
                *sig,
            ));
        }
    }
    out.sort_by(|a, b| {
        let fa = a.0.matched as f64 / a.0.required as f64 - a.0.forbidden_present.len() as f64;
        let fb = b.0.matched as f64 / b.0.required as f64 - b.0.forbidden_present.len() as f64;
        fb.partial_cmp(&fa).unwrap()
    });
    out
}

/// Identify the tool that produced `t`.
pub fn detect(t: &RawTable) -> Result<(&'static dyn Normaliser, Signature)> {
    let c = candidates(t);
    let full: Vec<_> = c.iter().filter(|x| x.0.full()).collect();
    match full.len() {
        1 => Ok((full[0].1, full[0].2)),
        0 => {
            let near: Vec<String> = c
                .iter()
                .take(3)
                .map(|(x, _, _)| {
                    let mut s = format!(
                        "{} {} [{}]: {}/{} required columns",
                        x.tool, x.file_kind, x.variant, x.matched, x.required
                    );
                    if !x.missing.is_empty() {
                        s += &format!("; missing {}", x.missing.join(", "));
                    }
                    if !x.forbidden_present.is_empty() {
                        s += &format!(
                            "; has columns of another variant: {}",
                            x.forbidden_present.join(", ")
                        );
                    }
                    s
                })
                .collect();
            Err(Error::Detection(format!(
                "no known format matches this file ({} columns, first: {:?}). Closest:\n  - {}",
                t.headers.len(),
                t.headers.iter().take(5).collect::<Vec<_>>(),
                near.join("\n  - ")
            )))
        }
        _ => Err(Error::Detection(format!(
            "file matches more than one known format; refusing to guess: {}",
            full.iter()
                .map(|x| format!("{} {} [{}]", x.0.tool, x.0.file_kind, x.0.variant))
                .collect::<Vec<_>>()
                .join("; ")
        ))),
    }
}

/// Read, detect and normalise any supported file.
pub fn read(path: impl AsRef<Path>) -> Result<Ingested> {
    let path = path.as_ref();
    let t = read_raw(path)?;
    let (n, sig) = detect(&t)?;
    let out = n.normalise(&t, &sig)?;
    let value_type = out.value_type.ok_or_else(|| {
        Error::Detection(format!("{} normaliser did not set a value type", n.tool()))
    })?;
    let mut sites: Vec<&str> = out.rows.iter().map(|r| r.site_id.as_str()).collect();
    sites.sort_unstable();
    sites.dedup();
    Ok(Ingested {
        source: SourceProvenance {
            tool: n.tool(),
            file_kind: n.file_kind(),
            variant: sig.variant,
            versions: sig.versions,
            file: path.display().to_string(),
            sha256: sha256_file(path)?,
            format: t.format,
        },
        value_type,
        n_sites: sites.len(),
        rows: out.rows,
        ptm: out.ptm,
        samples: out.samples,
        dropped: out.dropped,
        notes: out.notes,
    })
}

/// Parse a number; empty, `NA`, `NaN`, `null`, `#N/A` → `None`.
pub(crate) fn num(s: &str) -> Option<f64> {
    let s = s.trim();
    if matches!(
        s,
        "" | "NA" | "na" | "NaN" | "nan" | "null" | "NULL" | "#N/A" | "N/A"
    ) {
        return None;
    }
    s.parse::<f64>().ok().filter(|v| v.is_finite())
}

/// Provenance of an ingested file and its design, for
/// [`crate::bundle::write_bundle_with_input`].
pub fn input_provenance(ing: &Ingested, design: &crate::design::Design) -> serde_json::Value {
    serde_json::json!({
        "source": ing.source,
        "value_type": ing.value_type,
        "n_sites": ing.n_sites,
        "samples": ing.samples,
        "rows_dropped": ing.dropped,
        "notes": ing.notes,
        "design": design,
        "excluded_samples": design
            .samples
            .iter()
            .filter_map(|d| {
                d.exclude
                    .as_ref()
                    .map(|why| serde_json::json!({"sample": d.sample, "reason": why}))
            })
            .collect::<Vec<_>>(),
    })
}

/// Write the canonical table as CSV.
pub fn write_canonical(path: impl AsRef<Path>, ing: &Ingested) -> Result<()> {
    let mut w = csv::Writer::from_path(path)?;
    let vt = serde_json::to_value(ing.value_type)?
        .as_str()
        .unwrap_or("")
        .to_string();
    w.write_record([
        "site_id",
        "protein",
        "gene",
        "residue",
        "position",
        "sample",
        "value",
        "value_type",
        "sigma",
        "localization_prob",
        "q_value",
        "protein_group",
        "ptm",
    ])?;
    let f = |v: Option<f64>| {
        v.filter(|x| x.is_finite())
            .map(|x| format!("{x:?}"))
            .unwrap_or_default()
    };
    for r in &ing.rows {
        w.write_record([
            r.site_id.as_str(),
            &r.protein,
            r.gene.as_deref().unwrap_or(""),
            &r.residue.map(String::from).unwrap_or_default(),
            &r.position.map(|p| p.to_string()).unwrap_or_default(),
            &r.sample,
            &f(Some(r.value)),
            &vt,
            &f(r.sigma),
            &f(r.localization_prob),
            &f(r.q_value),
            r.protein_group.as_deref().unwrap_or(""),
            ing.ptm.as_deref().unwrap_or(""),
        ])?;
    }
    w.flush()?;
    Ok(())
}

/// Join canonical rows with the design into a [`crate::data::Dataset`] for smoothing.
///
/// `sample` becomes `replicate`/`condition`/`time` (and `tech_replicate`) via
/// the design; the site is the series key. Samples the design excludes are
/// left out (their reasons are in [`crate::design::Design::notes`] and in
/// [`input_provenance`]). Fails if any (site, sample) pair occurs twice.
pub fn to_dataset(
    ing: &Ingested,
    design: &crate::design::Design,
    dataset_id: &str,
    warp: crate::data::Warp,
) -> Result<crate::data::Dataset> {
    use crate::data::{Dataset, DatasetMeta, Observation};
    let mut seen = std::collections::HashSet::new();
    let mut obs = Vec::with_capacity(ing.rows.len());
    for r in &ing.rows {
        if !seen.insert((r.site_id.as_str(), r.sample.as_str())) {
            return Err(Error::Detection(format!(
                "{}: site {:?} has two values for sample {:?}",
                ing.source.tool, r.site_id, r.sample
            )));
        }
        let d = design
            .get(&r.sample)
            .ok_or_else(|| Error::Design(format!("no design entry for sample {:?}", r.sample)))?;
        if d.exclude.is_some() {
            continue;
        }
        obs.push(Observation {
            site_id: r.site_id.clone(),
            condition: d.condition.clone(),
            replicate: d.replicate.clone(),
            time: d.time,
            value: r.value,
            sigma: r.sigma,
            tech_replicate: d.tech_replicate.clone(),
        });
    }
    Dataset::new(
        DatasetMeta {
            dataset_id: dataset_id.to_string(),
            time_unit: design.time_unit.clone(),
            value_type: ing.value_type,
            warp,
        },
        obs,
    )
}
