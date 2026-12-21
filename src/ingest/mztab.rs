//! mzTab 1.0 normaliser (HUPO-PSI mzTab 1.0.0, 2014).
//!
//! The peptide section (`PEH`/`PEP`) is read; quantities are
//! `peptide_abundance_study_variable[n]` (`null` = missing).
//!
//! * Modifications: `{pos}{[cvParam]}-{UNIMOD:21}`, several joined by `,`;
//!   ambiguous positions (`3|5-UNIMOD:21`) are counted and dropped; position
//!   0 / length+1 are termini and never phospho sites. A CV parameter
//!   `MS:1001876` (modification probability) gives `localization_prob`;
//!   other scores (e.g. `MS:1002380` false localisation rate) are not
//!   probabilities and are ignored, with a note;
//! * mzTab has no protein positions in the peptide section, so
//!   `site_id = <accession>|<sequence>|<residue><position in peptide>`;
//!   several peptide rows (charge states) for one site are summed;
//! * the abundance scale is not defined by mzTab. It is read as linear only
//!   when the producing software is OpenMS (TOPP), whose consensus abundances
//!   are linear intensities; files from other software are refused;
//! * decoys: `opt_global_cv_MS:1002217_decoy_peptide = 1` rows are dropped;
//!   `q_value` from `opt_global_q-value` if present;
//! * sample names: the file stem of the single `ms_run` behind a study
//!   variable, else the study variable's description, else
//!   `study_variable[n]`. mzTab has no time field.
//!
//! mzTab-M 2.0 (metabolomics; `mzTab-version 2.0.0-M`) has no peptide section
//! and is not matched.

use std::collections::HashMap;

use super::common::{Combine, LongGrid, SiteMeta, linear, opt_num, peptide_site_id, protein_group};
use super::{Col, Normalised, Normaliser, RawTable, Signature};
use crate::data::ValueType;
use crate::error::{Error, Result};

/// mzTab 1.0 peptide-section normaliser.
pub struct Peptides;

static SIGS: [Signature; 1] = [Signature {
    variant: "1.0 peptide section (PEH/PEP)",
    versions: "tested on a real file: galaxyproteomics/tools-galaxyp tools/pmultiqc/test-data/quantms/out.mzTab (MIT; OpenMS/TOPP 2.8.0-pre, mzTab 1.0.0 Summary/Quantification, phospho)",
    required: &[
        Col::Exact("sequence"),
        Col::Exact("accession"),
        Col::Exact("modifications"),
        Col::Prefix("peptide_abundance_study_variable["),
    ],
    forbidden: &[],
}];

/// `MTD` key → value.
fn metadata(lines: &[String]) -> HashMap<String, String> {
    lines
        .iter()
        .filter_map(|l| l.strip_prefix("MTD\t"))
        .filter_map(|l| l.split_once('\t'))
        .map(|(k, v)| (k.trim().to_string(), v.trim().to_string()))
        .collect()
}

/// One parsed phospho modification.
#[derive(Debug, PartialEq)]
pub(crate) enum MzSite {
    /// 1-based position in the peptide, optional probability.
    Placed(usize, Option<f64>),
    /// Several candidate positions.
    Ambiguous,
}

/// Split at `,` outside brackets.
fn split_mods(s: &str) -> Vec<&str> {
    let (mut out, mut depth, mut start) = (Vec::new(), 0i32, 0usize);
    for (i, c) in s.char_indices() {
        match c {
            '[' => depth += 1,
            ']' => depth -= 1,
            ',' if depth == 0 => {
                out.push(&s[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    out.push(&s[start..]);
    out.into_iter()
        .map(str::trim)
        .filter(|p| !p.is_empty())
        .collect()
}

/// Parse the `modifications` cell; returns phospho sites and whether a
/// non-probability localisation score was seen.
pub(crate) fn parse_mods(s: &str) -> std::result::Result<(Vec<MzSite>, bool), String> {
    if s == "null" || s == "0" || s.is_empty() {
        return Ok((vec![], false));
    }
    let mut out = Vec::new();
    let mut other_score = false;
    for m in split_mods(s) {
        // the accession follows the last `-` outside brackets
        let mut depth = 0i32;
        let mut cut = None;
        for (i, c) in m.char_indices() {
            match c {
                '[' => depth += 1,
                ']' => depth -= 1,
                '-' if depth == 0 => cut = Some(i),
                _ => {}
            }
        }
        let Some(cut) = cut else {
            return Err(format!("modification {m:?} has no `-<accession>`"));
        };
        let (pos_part, acc) = (&m[..cut], &m[cut + 1..]);
        if acc != "UNIMOD:21" {
            continue;
        }
        let mut positions = Vec::new();
        let mut prob = None;
        for p in pos_part.split('|') {
            let (num, cv) = match p.split_once('[') {
                Some((n, cv)) => (n, Some(cv.trim_end_matches(']'))),
                None => (p, None),
            };
            if let Some(cv) = cv {
                let f: Vec<&str> = cv.split(',').map(str::trim).collect();
                if f.get(1) == Some(&"MS:1001876") {
                    prob = f.get(3).and_then(|v| v.parse::<f64>().ok());
                } else {
                    other_score = true;
                }
            }
            positions.push(
                num.trim()
                    .parse::<usize>()
                    .map_err(|_| format!("bad position in {m:?}"))?,
            );
        }
        out.push(match positions.as_slice() {
            [p] => MzSite::Placed(*p, prob),
            _ => MzSite::Ambiguous,
        });
    }
    Ok((out, other_score))
}

impl Normaliser for Peptides {
    fn tool(&self) -> &'static str {
        "mzTab"
    }
    fn file_kind(&self) -> &'static str {
        "mzTab 1.0 peptide section"
    }
    fn signatures(&self) -> &'static [Signature] {
        &SIGS
    }

    fn normalise(&self, t: &RawTable, _sig: &Signature) -> Result<Normalised> {
        let md = metadata(&t.lines);
        let version = md.get("mzTab-version").map(String::as_str).unwrap_or("");
        if !version.starts_with("1.") {
            return Err(Error::Detection(format!(
                "mzTab version {version:?}: only mzTab 1.x peptide sections are read"
            )));
        }
        let software: Vec<&String> = md
            .iter()
            .filter(|(k, _)| k.starts_with("software["))
            .map(|(_, v)| v)
            .collect();
        if !software
            .iter()
            .any(|s| s.contains("TOPP") || s.contains("OpenMS"))
        {
            return Err(Error::Detection(format!(
                "mzTab abundances have no defined scale; they are read only for files written by OpenMS (TOPP). Software in this file: {software:?}"
            )));
        }
        let (c_seq, c_acc, c_mods) = (
            t.col("sequence").unwrap(),
            t.col("accession").unwrap(),
            t.col("modifications").unwrap(),
        );
        let c_decoy = t
            .col("opt_global_cv_MS:1002217_decoy_peptide")
            .or_else(|| t.col("opt_cv_MS:1002217_decoy_peptide"));
        let c_q = t.col("opt_global_q-value");
        // study variables, in column order
        let mut svs: Vec<(usize, String)> = Vec::new();
        for (i, h) in t.headers.iter().enumerate() {
            let Some(n) = h
                .strip_prefix("peptide_abundance_study_variable[")
                .and_then(|r| r.strip_suffix(']'))
            else {
                continue;
            };
            let sv = format!("study_variable[{n}]");
            let run_stem = md
                .get(&format!("{sv}-assay_refs"))
                .filter(|a| !a.contains(','))
                .and_then(|a| md.get(&format!("{}-ms_run_ref", a.trim())))
                .and_then(|r| md.get(&format!("{}-location", r.trim())))
                .and_then(|loc| loc.rsplit(['/', '\\']).next())
                .map(|f| f.rsplit_once('.').map_or(f, |(s, _)| s).to_string());
            let desc = md
                .get(&format!("{sv}-description"))
                .filter(|d| d.as_str() != "no description given")
                .cloned();
            svs.push((i, run_stem.or(desc).unwrap_or(sv)));
        }
        let mut names: Vec<&String> = svs.iter().map(|s| &s.1).collect();
        names.sort();
        names.dedup();
        if names.len() != svs.len() {
            svs.iter_mut()
                .for_each(|(i, s)| *s = format!("{s} [{}]", t.headers[*i]));
        }
        let mut out = Normalised {
            value_type: Some(ValueType::Log2Intensity),
            ptm: Some("phospho".into()),
            ..Default::default()
        };
        let mut grid = LongGrid::new(Combine::Sum);
        for (_, s) in &svs {
            grid.sample(s);
        }
        let mut other_score = false;
        let c_unique = t.col("unique");
        for (r, row) in t.rows.iter().enumerate() {
            let ctx = format!("mzTab PEP row {}", r + 1);
            if c_decoy.is_some_and(|i| row[i].trim() == "1") {
                *out.dropped
                    .entry("decoy (MS:1002217 decoy peptide = 1)".into())
                    .or_default() += 1;
                continue;
            }
            let (mods, other) =
                parse_mods(&row[c_mods]).map_err(|e| Error::InvalidInput(format!("{ctx}: {e}")))?;
            other_score |= other;
            let seq = &row[c_seq];
            let mut placed = Vec::new();
            for m in mods {
                match m {
                    MzSite::Ambiguous => {
                        *out.dropped
                            .entry("phospho with ambiguous position".into())
                            .or_default() += 1
                    }
                    MzSite::Placed(p, prob) => {
                        let res = seq.chars().nth(p.wrapping_sub(1)).filter(|_| p >= 1);
                        match res {
                            Some(res) => placed.push((p, res, prob)),
                            None => {
                                return Err(Error::InvalidInput(format!(
                                    "{ctx}: phospho position {p} outside {seq:?}"
                                )));
                            }
                        }
                    }
                }
            }
            if placed.is_empty() {
                *out.dropped
                    .entry("peptide without placed phospho (UNIMOD:21)".into())
                    .or_default() += 1;
                continue;
            }
            let protein = row[c_acc]
                .split([',', ';'])
                .next()
                .unwrap_or("")
                .to_string();
            let q = match c_q {
                Some(i) => opt_num(&row[i], &ctx)?,
                None => None,
            };
            for (p, res, prob) in placed {
                let meta = SiteMeta {
                    protein: protein.clone(),
                    gene: None,
                    residue: Some(res),
                    position: None,
                    group: c_unique
                        .filter(|&i| row[i].trim() == "0")
                        .map(|_| format!("{} (unique = 0)", row[c_acc]))
                        .or_else(|| protein_group(&row[c_acc])),
                };
                let id = peptide_site_id(&protein, seq, (p, res));
                for (ci, s) in &svs {
                    grid.add(&id, &meta, s, linear(&row[*ci], &["INF"], &ctx)?, prob, q)?;
                }
            }
        }
        if grid.is_empty() {
            return Err(Error::Detection(format!(
                "mzTab peptide section has no placed phospho (UNIMOD:21); rows dropped: {:?}",
                out.dropped
            )));
        }
        out.notes.push(format!(
            "peptide abundances (linear, OpenMS) summed per site and study variable ({} combined), then log2; null read as missing",
            grid.n_combined
        ));
        out.notes
            .push("site_id = <accession>|<sequence>|<residue><position in peptide>".into());
        if other_score {
            out.notes.push("localisation scores other than MS:1001876 probabilities (e.g. false localisation rate) were present and not used".into());
        }
        let (rows, samples) = grid.finish();
        out.rows = rows;
        out.samples = samples;
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn modification_strings() {
        assert_eq!(
            parse_mods("9-UNIMOD:21").unwrap().0,
            vec![MzSite::Placed(9, None)]
        );
        assert_eq!(
            parse_mods("0-UNIMOD:1,3-UNIMOD:21,7-UNIMOD:35").unwrap().0,
            vec![MzSite::Placed(3, None)]
        );
        assert_eq!(
            parse_mods("3[MS, MS:1001876, modification probability, 0.8]-UNIMOD:21").unwrap(),
            (vec![MzSite::Placed(3, Some(0.8))], false)
        );
        assert_eq!(
            parse_mods("9[MS, MS:1002380, false localization rate, 0.105]-UNIMOD:21").unwrap(),
            (vec![MzSite::Placed(9, None)], true)
        );
        assert_eq!(
            parse_mods("3|5-UNIMOD:21").unwrap().0,
            vec![MzSite::Ambiguous]
        );
        assert_eq!(parse_mods("null").unwrap().0, vec![]);
        assert!(parse_mods("UNIMOD21").is_err());
    }
}
