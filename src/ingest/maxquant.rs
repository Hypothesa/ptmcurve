//! MaxQuant normalisers.
//!
//! ## `Phospho (STY)Sites.txt`
//!
//! Wide table, one row per site. Conventions handled here:
//!
//! * samples are the `Intensity <experiment>` columns; the label-specific
//!   `Intensity L/M/H <experiment>` and multiplicity-split `…___1/2/3`
//!   columns are not samples. A file without experiments has only the bare
//!   `Intensity` column, which becomes the single sample `Intensity`.
//!   Experiment names may contain spaces, dots and parentheses: everything
//!   after `Intensity ` is the name;
//! * MaxQuant writes 0 for "not quantified": 0 → missing (kept, not dropped);
//! * values are linear intensities → log2 (`log2_intensity`);
//! * rows flagged `+` in `Reverse` (decoys) or in the contaminant column are
//!   dropped and counted. Older files name that column `Contaminant`, newer
//!   ones `Potential contaminant`; both are handled as separate variants;
//! * localization probability: `Localization prob <experiment>` when present,
//!   else the site-level `Localization prob`. No filter is applied;
//! * the `<modification> Probabilities` column is named after the user's
//!   modification setting (`Phospho (STY)`, `Phospho (ST)`, …), so only its
//!   suffix is matched;
//! * site: first entry of `Leading proteins` and of `Positions within
//!   proteins`, residue from `Amino acid`; gene from `Gene names` if present.
//!   Several leading proteins make a protein group (no `ptm_id`).
//!
//! SILAC ratio columns (`Ratio H/L normalized <experiment>`) are not read; when
//! present, a note says so.

use std::collections::{BTreeMap, HashMap};

use super::common::protein_group;
use super::{CanonicalRow, Col, Normalised, Normaliser, RawTable, Signature, num};
use crate::data::ValueType;
use crate::error::{Error, Result};

/// `Phospho (STY)Sites.txt` normaliser.
pub struct Sites;

const SITES_CORE: [Col; 6] = [
    Col::Exact("Leading proteins"),
    Col::Exact("Positions within proteins"),
    Col::Exact("Amino acid"),
    Col::Exact("Localization prob"),
    Col::Suffix(" Probabilities"),
    Col::Exact("Intensity"),
];

static SITES_SIGS: [Signature; 2] = [
    Signature {
        variant: "contaminant column `Contaminant`",
        versions: "tested on real files: PRIDE PXD000293 (MaxQuant 1.3.0.5) and PXD000901 (version not recorded) Phospho (STY)Sites.txt",
        required: &[
            SITES_CORE[0],
            SITES_CORE[1],
            SITES_CORE[2],
            SITES_CORE[3],
            SITES_CORE[4],
            SITES_CORE[5],
            Col::Exact("Reverse"),
            Col::Exact("Contaminant"),
        ],
        forbidden: &[Col::Exact("Potential contaminant")],
    },
    Signature {
        variant: "contaminant column `Potential contaminant`",
        versions: "tested on a real file: lmsac/DeepFLR demo_data/Phospho_STY_Sites.txt (BSD-3-Clause; MaxQuant version not recorded). The same column is used by real evidence.txt files of MaxQuant 1.5.2.8 and 2.0.3.0",
        required: &[
            SITES_CORE[0],
            SITES_CORE[1],
            SITES_CORE[2],
            SITES_CORE[3],
            SITES_CORE[4],
            SITES_CORE[5],
            Col::Exact("Reverse"),
            Col::Exact("Potential contaminant"),
        ],
        forbidden: &[Col::Exact("Contaminant")],
    },
];

fn sample_name(h: &str) -> Option<&str> {
    let rest = h.strip_prefix("Intensity ")?;
    if rest.contains("___")
        || ["L ", "M ", "H "].iter().any(|p| rest.starts_with(p))
        || matches!(rest, "L" | "M" | "H")
    {
        return None;
    }
    Some(rest)
}

impl Normaliser for Sites {
    fn tool(&self) -> &'static str {
        "MaxQuant"
    }
    fn file_kind(&self) -> &'static str {
        "Phospho (STY)Sites.txt"
    }
    fn signatures(&self) -> &'static [Signature] {
        &SITES_SIGS
    }

    fn normalise(&self, t: &RawTable, sig: &Signature) -> Result<Normalised> {
        let c = |n: &str| {
            t.col(n)
                .ok_or_else(|| Error::Detection(format!("MaxQuant sites: missing {n:?}")))
        };
        let (c_prot, c_pos, c_aa, c_loc, c_rev) = (
            c("Leading proteins")?,
            c("Positions within proteins")?,
            c("Amino acid")?,
            c("Localization prob")?,
            c("Reverse")?,
        );
        let c_cont = if sig.variant.contains("Potential") {
            c("Potential contaminant")?
        } else {
            c("Contaminant")?
        };
        let c_gene = t.col("Gene names");
        let mut samples: Vec<(usize, String, Option<usize>)> = t
            .headers
            .iter()
            .enumerate()
            .filter_map(|(i, h)| sample_name(h).map(|s| (i, s.to_string())))
            .map(|(i, s)| {
                let loc = t.col(&format!("Localization prob {s}"));
                (i, s, loc)
            })
            .collect();
        if samples.is_empty() {
            // no experiments defined: the bare `Intensity` column is the only sample
            samples.push((c("Intensity")?, "Intensity".to_string(), None));
        }
        let phospho = t
            .headers
            .iter()
            .any(|h| h.starts_with("Phospho") && h.ends_with(" Probabilities"));
        let mut out = Normalised {
            value_type: Some(ValueType::Log2Intensity),
            samples: samples.iter().map(|s| s.1.clone()).collect(),
            ptm: phospho.then(|| "phospho".to_string()),
            ..Default::default()
        };
        if !phospho {
            out.notes.push(
                "no `Phospho … Probabilities` column: the modification could not be confirmed"
                    .into(),
            );
        }
        out.notes
            .push("MaxQuant 0 intensities read as missing; values log2-transformed".into());
        if t.headers
            .iter()
            .any(|h| h.starts_with("Ratio H/L normalized "))
        {
            out.notes.push("SILAC ratio columns present but not used; label-free `Intensity <experiment>` (sum over labels) is used".into());
        }
        let mut seen: HashMap<String, usize> = HashMap::new();
        let mut dup = 0usize;
        let mut dropped: BTreeMap<String, usize> = BTreeMap::new();
        for row in &t.rows {
            if row[c_rev] == "+" {
                *dropped.entry("decoy (Reverse = +)".into()).or_default() += 1;
                continue;
            }
            if row[c_cont] == "+" {
                *dropped.entry("contaminant".into()).or_default() += 1;
                continue;
            }
            let protein = row[c_prot]
                .split(';')
                .next()
                .unwrap_or("")
                .trim()
                .to_string();
            let position: Option<u32> = row[c_pos]
                .split(';')
                .next()
                .and_then(|p| p.trim().parse().ok());
            let residue = row[c_aa].trim().chars().next();
            if protein.is_empty() || position.is_none() || residue.is_none() {
                *dropped
                    .entry("no protein/position/residue".into())
                    .or_default() += 1;
                continue;
            }
            let mut site_id = CanonicalRow::make_site_id(&protein, residue, position).unwrap();
            let k = seen.entry(site_id.clone()).or_default();
            *k += 1;
            if *k > 1 {
                dup += 1;
                site_id = format!("{site_id}#{k}");
            }
            let gene = c_gene
                .map(|g| row[g].split(';').next().unwrap_or("").trim().to_string())
                .filter(|g| !g.is_empty());
            let loc_site = num(&row[c_loc]);
            let group = protein_group(&row[c_prot]);
            for (ci, s, cl) in &samples {
                let raw = num(&row[*ci]);
                let value = match raw {
                    Some(v) if v > 0.0 => v.log2(),
                    _ => f64::NAN,
                };
                out.rows.push(CanonicalRow {
                    site_id: site_id.clone(),
                    protein: protein.clone(),
                    gene: gene.clone(),
                    residue,
                    position,
                    sample: s.clone(),
                    value,
                    sigma: None,
                    localization_prob: cl.and_then(|c| num(&row[c])).or(loc_site),
                    q_value: None,
                    protein_group: group.clone(),
                });
            }
        }
        if dup > 0 {
            out.notes.push(format!(
                "{dup} rows share protein+position with an earlier row; suffixed #2, #3, … (kept separate, not merged)"
            ));
        }
        out.dropped = dropped;
        Ok(out)
    }
}

/// `evidence.txt` normaliser (one row per feature/PSM).
///
/// * The phospho modification is the `<mod> Probabilities` column whose
///   modification name starts with `Phospho` (e.g. `Phospho (STY)`,
///   `Phospho (ST)`); a file without one is refused.
/// * Probability strings such as `AAS(0.963)RRQS(0.037)K` are parsed; the
///   `k` highest-probability residues are taken as the sites, where `k` is
///   the count in the `<mod>` column.
/// * evidence.txt has no protein positions, so the site key is
///   `<leading razor protein>|<sequence>|<residue><position in peptide>` and
///   `position` is left empty (a documented exception to the canonical id).
/// * Sample: `Experiment` if the column exists and is filled, else `Raw file`.
/// * Several evidence rows for one site and sample (charge states, PSMs) are
///   summed, as MaxQuant does for its site tables; the localization
///   probability is the maximum over them. 0 / empty intensity → missing.
/// * Decoys (`Reverse = +`) and contaminants (`Potential contaminant = +`) are dropped.
pub struct Evidence;

const EV_COMMON: [Col; 7] = [
    Col::Exact("Sequence"),
    Col::Exact("Modified sequence"),
    Col::Exact("Raw file"),
    Col::Exact("Charge"),
    Col::Exact("Intensity"),
    Col::Exact("Reverse"),
    Col::Exact("Potential contaminant"),
];

static EV_SIGS: [Signature; 2] = [
    Signature {
        variant: "lowercase headers (`Leading razor protein`)",
        versions: "tested on a real file: galaxyproteomics/tools-galaxyp maxquant test-data evidence.txt, MaxQuant 2.0.3.0 (MIT); same headers reported for 2.5.1 (ProteoBench)",
        required: &[
            EV_COMMON[0],
            EV_COMMON[1],
            EV_COMMON[2],
            EV_COMMON[3],
            EV_COMMON[4],
            EV_COMMON[5],
            EV_COMMON[6],
            Col::Exact("Leading razor protein"),
            Col::Suffix(" Probabilities"),
        ],
        forbidden: &[
            Col::Exact("Positions within proteins"),
            Col::Exact("Leading Razor Protein"),
        ],
    },
    Signature {
        variant: "capitalised headers (`Leading Razor Protein`)",
        versions: "MaxQuant 1.5.2.8 header spelling (pmultiqc example, MIT); no fixture vendored yet",
        required: &[
            EV_COMMON[0],
            EV_COMMON[1],
            EV_COMMON[2],
            EV_COMMON[3],
            EV_COMMON[4],
            EV_COMMON[5],
            EV_COMMON[6],
            Col::Exact("Leading Razor Protein"),
            Col::Suffix(" Probabilities"),
        ],
        forbidden: &[
            Col::Exact("Positions within proteins"),
            Col::Exact("Leading razor protein"),
        ],
    },
];

/// Parse `AAS(0.963)RRQS(0.037)K` → plain sequence positions (1-based) with probabilities.
fn parse_probabilities(s: &str) -> Vec<(usize, char, f64)> {
    let mut out = Vec::new();
    let mut pos = 0usize;
    let mut last = ' ';
    let mut chars = s.chars().peekable();
    while let Some(c) = chars.next() {
        if c == '(' {
            let num: String = chars.by_ref().take_while(|&d| d != ')').collect();
            if let Ok(p) = num.parse::<f64>() {
                out.push((pos, last, p));
            }
        } else if c.is_ascii_alphabetic() {
            pos += 1;
            last = c;
        }
    }
    out
}

impl Normaliser for Evidence {
    fn tool(&self) -> &'static str {
        "MaxQuant"
    }
    fn file_kind(&self) -> &'static str {
        "evidence.txt"
    }
    fn signatures(&self) -> &'static [Signature] {
        &EV_SIGS
    }

    fn normalise(&self, t: &RawTable, sig: &Signature) -> Result<Normalised> {
        let c = |n: &str| {
            t.col(n)
                .ok_or_else(|| Error::Detection(format!("MaxQuant evidence: missing {n:?}")))
        };
        let razor = if sig.variant.starts_with("lowercase") {
            "Leading razor protein"
        } else {
            "Leading Razor Protein"
        };
        let (c_seq, c_raw, c_int, c_rev, c_con, c_prot) = (
            c("Sequence")?,
            c("Raw file")?,
            c("Intensity")?,
            c("Reverse")?,
            c("Potential contaminant")?,
            c(razor)?,
        );
        let c_exp = t.col("Experiment");
        let c_gene = t.col("Gene names").or_else(|| t.col("Gene Names"));
        let mods: Vec<&str> = t
            .headers
            .iter()
            .filter_map(|h| h.strip_suffix(" Probabilities"))
            .collect();
        let mod_name = mods
            .iter()
            .find(|m| m.starts_with("Phospho"))
            .ok_or_else(|| {
                Error::Detection(format!(
                    "MaxQuant evidence.txt has no phospho modification (modifications: {mods:?})"
                ))
            })?;
        let c_lead = t
            .col("Leading proteins")
            .or_else(|| t.col("Leading Proteins"));
        let mut groups: BTreeMap<String, String> = BTreeMap::new();
        let c_prob = c(&format!("{mod_name} Probabilities"))?;
        let c_count = c(mod_name)?;

        let mut out = Normalised {
            value_type: Some(ValueType::Log2Intensity),
            ptm: Some("phospho".into()),
            ..Default::default()
        };
        out.notes.push(format!("phospho modification: {mod_name}; sites from probability strings; intensities summed per site and sample, then log2"));
        out.notes.push("evidence.txt has no protein positions: site_id = <razor protein>|<sequence>|<residue><position in peptide>".into());
        // (site key, sample) → (protein, gene, residue, sum, max loc)
        type Acc = (String, Option<String>, char, f64, f64);
        let mut acc: BTreeMap<(String, String), Acc> = BTreeMap::new();
        let mut samples: Vec<String> = Vec::new();
        for row in &t.rows {
            if row[c_rev] == "+" {
                *out.dropped.entry("decoy (Reverse = +)".into()).or_default() += 1;
                continue;
            }
            if row[c_con] == "+" {
                *out.dropped.entry("contaminant".into()).or_default() += 1;
                continue;
            }
            let k: usize = row[c_count].trim().parse().unwrap_or(0);
            if k == 0 {
                *out.dropped.entry(format!("no {mod_name}")).or_default() += 1;
                continue;
            }
            let sample = c_exp
                .map(|e| row[e].clone())
                .filter(|e| !e.is_empty())
                .unwrap_or_else(|| row[c_raw].clone());
            if !samples.contains(&sample) {
                samples.push(sample.clone());
            }
            let mut probs = parse_probabilities(&row[c_prob]);
            probs.sort_by(|a, b| b.2.partial_cmp(&a.2).unwrap());
            if probs.len() < k {
                *out.dropped
                    .entry("probability string has fewer sites than the count".into())
                    .or_default() += 1;
                continue;
            }
            let protein = row[c_prot].split(';').next().unwrap_or("").to_string();
            let gene = c_gene
                .map(|g| row[g].split(';').next().unwrap_or("").to_string())
                .filter(|g| !g.is_empty());
            let intensity = num(&row[c_int]).filter(|v| *v > 0.0);
            for (pos, res, p) in probs.into_iter().take(k) {
                let key = format!("{protein}|{}|{res}{pos}", row[c_seq]);
                if let Some(g) = c_lead.and_then(|i| protein_group(&row[i])) {
                    groups.entry(key.clone()).or_insert(g);
                }
                let e = acc.entry((key, sample.clone())).or_insert((
                    protein.clone(),
                    gene.clone(),
                    res,
                    f64::NAN,
                    0.0,
                ));
                if let Some(v) = intensity {
                    e.3 = if e.3.is_nan() { v } else { e.3 + v };
                }
                e.4 = e.4.max(p);
            }
        }
        // complete the site × sample grid so missing values are explicit
        let sites: Vec<String> = {
            let mut s: Vec<String> = acc.keys().map(|k| k.0.clone()).collect();
            s.dedup();
            s
        };
        for site in &sites {
            let proto = acc
                .iter()
                .find(|(k, _)| &k.0 == site)
                .map(|(_, v)| v.clone())
                .unwrap();
            for s in &samples {
                let v = acc.get(&(site.clone(), s.clone()));
                out.rows.push(CanonicalRow {
                    site_id: site.clone(),
                    protein: proto.0.clone(),
                    gene: proto.1.clone(),
                    residue: Some(proto.2),
                    position: None,
                    sample: s.clone(),
                    value: v.map_or(f64::NAN, |v| v.3.log2()),
                    sigma: None,
                    localization_prob: v.map(|v| v.4),
                    q_value: None,
                    protein_group: groups.get(site).cloned(),
                });
            }
        }
        out.samples = samples;
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::parse_probabilities;

    #[test]
    fn parses_maxquant_probability_strings() {
        assert_eq!(
            parse_probabilities("AAS(0.963)RRQS(0.037)K"),
            vec![(3, 'S', 0.963), (7, 'S', 0.037)]
        );
        assert_eq!(parse_probabilities("PEPTIDE"), vec![]);
    }
}
