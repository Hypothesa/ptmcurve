//! PEAKS normalisers.
//!
//! ## Peptide export (`peptide.csv` / `*.peptides.csv`)
//!
//! One row per peptide; `Area <sample>` columns are linear (0 / empty =
//! missing). Phosphorylation is written in `Peptide` as a mass tag after the
//! residue, e.g. `S(+79.97)`. PEAKS peptide exports have no protein position,
//! so `site_id = <first Accession>|<plain peptide>|<residue><position in peptide>`
//! and `position` is empty. Several rows for one site are summed per sample.
//! Single-residue flanks (`K.PEPTIDE.R`), if present, are removed first.
//!
//! * `AScore` is a localisation *score*, not a probability, so
//!   `localization_prob` is left empty;
//! * `Decoy = True` rows (PEAKS Online) are dropped and counted. No
//!   contaminant flag was seen in any export;
//! * the PEAKS version is never written into data exports.

use super::common::{
    Combine, LongGrid, SiteMeta, linear, peptide_site_id, protein_group, tagged_sites,
};
use super::{Col, Normalised, Normaliser, RawTable, Signature};
use crate::data::ValueType;
use crate::error::{Error, Result};

/// PEAKS peptide export normaliser.
pub struct Peptides;

static SIGS: [Signature; 2] = [
    Signature {
        variant: "`-10LgP` (PEAKS Online / Studio 12+)",
        versions: "tested on a real file: Champion-Lab/PrIntMap-R @4e91acf example_data/PEAKS.db.peptides.H4.OptimizationHXMS.csv (MIT; PEAKS Online, no phospho in it)",
        required: &[
            Col::Exact("Peptide"),
            Col::Exact("-10LgP"),
            Col::Exact("Accession"),
            Col::Exact("PTM"),
            Col::Prefix("Area "),
        ],
        forbidden: &[Col::Exact("-10lgP")],
    },
    Signature {
        variant: "`-10lgP` (PEAKS Studio X / X Pro)",
        versions: "header seen in real PEAKS Studio X Pro exports whose licence does not allow vendoring; no fixture",
        required: &[
            Col::Exact("Peptide"),
            Col::Exact("-10lgP"),
            Col::Exact("Accession"),
            Col::Exact("PTM"),
            Col::Prefix("Area "),
        ],
        forbidden: &[Col::Exact("-10LgP")],
    },
];

/// Remove single-residue flanks (`K.PEPTIDE.R`); a `.` never occurs inside a sequence.
fn strip_flanks(p: &str) -> &str {
    let b = p.as_bytes();
    let mut s = p;
    if b.len() > 2 && b[1] == b'.' {
        s = &s[2..];
    }
    let n = s.len();
    if n > 2 && s.as_bytes()[n - 2] == b'.' {
        s = &s[..n - 2];
    }
    s
}

/// PEAKS mass tag for phosphorylation (+79.97 Da, written with 2 decimals).
fn is_phospho_tag(tag: &str) -> bool {
    tag.strip_prefix('+')
        .and_then(|m| m.parse::<f64>().ok())
        .is_some_and(|m| (m - 79.966).abs() < 0.01)
}

impl Normaliser for Peptides {
    fn tool(&self) -> &'static str {
        "PEAKS"
    }
    fn file_kind(&self) -> &'static str {
        "peptide export"
    }
    fn signatures(&self) -> &'static [Signature] {
        &SIGS
    }

    fn normalise(&self, t: &RawTable, _sig: &Signature) -> Result<Normalised> {
        let (c_pep, c_acc) = (t.col("Peptide").unwrap(), t.col("Accession").unwrap());
        let c_decoy = t.col("Decoy");
        let samples: Vec<(usize, String)> = t
            .headers
            .iter()
            .enumerate()
            .filter_map(|(i, h)| h.strip_prefix("Area ").map(|s| (i, s.to_string())))
            .collect();
        let mut out = Normalised {
            value_type: Some(ValueType::Log2Intensity),
            ptm: Some("phospho".into()),
            ..Default::default()
        };
        let mut grid = LongGrid::new(Combine::Sum);
        for (_, s) in &samples {
            grid.sample(s);
        }
        for (r, row) in t.rows.iter().enumerate() {
            let ctx = format!("PEAKS row {}", r + 1);
            if c_decoy.is_some_and(|i| row[i].eq_ignore_ascii_case("true")) {
                *out.dropped
                    .entry("decoy (Decoy = True)".into())
                    .or_default() += 1;
                continue;
            }
            let (plain, sites) = tagged_sites(strip_flanks(&row[c_pep]), is_phospho_tag);
            if sites.is_empty() {
                *out.dropped
                    .entry("peptide without phospho (+79.97)".into())
                    .or_default() += 1;
                continue;
            }
            let protein = row[c_acc]
                .split([':', ';'])
                .next()
                .unwrap_or("")
                .to_string();
            for s in sites {
                let meta = SiteMeta {
                    protein: protein.clone(),
                    gene: None,
                    residue: Some(s.1),
                    position: None,
                    group: protein_group(&row[c_acc]),
                };
                let id = peptide_site_id(&protein, &plain, s);
                for (ci, sample) in &samples {
                    grid.add(
                        &id,
                        &meta,
                        sample,
                        linear(&row[*ci], &[], &ctx)?,
                        None,
                        None,
                    )?;
                }
            }
        }
        if grid.is_empty() {
            return Err(Error::Detection(format!(
                "PEAKS peptide export has no phosphorylated peptide (`(+79.97)` in Peptide); rows dropped: {:?}",
                out.dropped
            )));
        }
        out.notes.push("Area summed over peptides per site, then log2; 0 / empty read as missing; AScore is not a probability and is not used".into());
        out.notes.push("site_id = <protein>|<peptide>|<residue><position in peptide>: PEAKS peptide exports have no protein position".into());
        let (rows, samples) = grid.finish();
        out.rows = rows;
        out.samples = samples;
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn phospho_tags() {
        assert!(super::is_phospho_tag("+79.97"));
        assert!(!super::is_phospho_tag("+15.99"));
        assert!(!super::is_phospho_tag("sub M"));
        assert_eq!(super::strip_flanks("K.AAS(+79.97)K.R"), "AAS(+79.97)K");
        assert_eq!(super::strip_flanks("-.AASK.-"), "AASK");
        assert_eq!(super::strip_flanks("AKRKTVTA"), "AKRKTVTA");
    }
}
