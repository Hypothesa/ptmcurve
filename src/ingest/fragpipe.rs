//! FragPipe (IonQuant) normalisers.
//!
//! ## `combined_site_<residues>_<mass>.tsv` (FragPipe 21–24)
//!
//! Wide table, one row per site:
//! `Index, Gene, Protein, Protein ID, Peptide, Best Localization Probability`,
//! then per experiment `<exp> Localization Probability`, `<exp> Intensity`,
//! `<exp> MaxLFQ Intensity`.
//!
//! * `Index` is `<accession>_<residue><position>` (e.g. `A0A2R8Y4L2_S142`)
//!   and becomes the canonical `site_id`;
//! * samples are the `<exp> Intensity` columns (not `MaxLFQ Intensity`); 0 =
//!   missing; values are linear → log2. When `MaxLFQ Intensity` columns are
//!   present a note says they were not used;
//! * the modification is recorded only in the file name (`…_STY_79.9663.tsv`):
//!   a file name naming another mass is refused; a renamed file is accepted
//!   with a note that the modification could not be confirmed;
//! * decoy (`rev_`) and contaminant (`contam_`) protein prefixes are dropped
//!   and counted. The file has no q-value column.
//!
//! ## Site table without `Protein ID` (FragPipe 18/19)
//!
//! The same layout without the `Protein ID` column, and `Protein` holding a
//! bare accession. Tested on PRIDE PXD054441 `STY_79.9663.tsv` (Maher et al.
//! 2024, FragPipe 18/19.1 per the paper; the file records no version). Its
//! file name has no `combined_site_` prefix; `<residues>_<mass>.tsv` is
//! checked for the phospho mass in the same way.
//!
//! FragPipe 25 replaced these files with one `combined_site.tsv` carrying a
//! `Modification` column; no real example of it has been tested, so it is
//! not matched here (the `Modification` column is a forbidden column).

use super::common::{log2_linear, opt_num};
use super::{CanonicalRow, Col, Normalised, Normaliser, RawTable, Signature};
use crate::data::ValueType;
use crate::error::{Error, Result};

/// IonQuant `combined_site_*.tsv` normaliser.
pub struct CombinedSite;

static SIGS: [Signature; 2] = [
    Signature {
        variant: "per-modification combined_site_<mod>.tsv",
        versions: "tested on a real file: prolfqua/prolfquappPTMreaders inst/extdata/FP_combined_STY/combined_site_STY_79.9663.tsv @5e866ce (MIT; FragPipe 21–24 layout, version not recorded in the file)",
        required: &[
            Col::Exact("Index"),
            Col::Exact("Gene"),
            Col::Exact("Protein"),
            Col::Exact("Protein ID"),
            Col::Exact("Peptide"),
            Col::Exact("Best Localization Probability"),
            Col::Suffix(" Localization Probability"),
            Col::Suffix(" Intensity"),
        ],
        forbidden: &[Col::Exact("Modification"), Col::Exact("ProteinID")],
    },
    Signature {
        variant: "site table without `Protein ID` (FragPipe 18/19)",
        versions: "tested on a real file: PRIDE PXD054441 STY_79.9663.tsv (CC0; FragPipe 18/19.1 per Maher et al. 2024, version not recorded in the file)",
        required: &[
            Col::Exact("Index"),
            Col::Exact("Gene"),
            Col::Exact("Protein"),
            Col::Exact("Peptide"),
            Col::Exact("Best Localization Probability"),
            Col::Suffix(" Localization Probability"),
            Col::Suffix(" Intensity"),
        ],
        forbidden: &[
            Col::Exact("Modification"),
            Col::Exact("ProteinID"),
            Col::Exact("Protein ID"),
        ],
    },
];

/// The modification part of a site-report file name:
/// `combined_site_STY_79.9663.tsv` or `STY_79.9663.tsv` → `STY_79.9663`.
fn mod_token(fname: &str) -> Option<&str> {
    let stem = fname.strip_suffix(".tsv")?;
    let stem = stem.strip_prefix("combined_site_").unwrap_or(stem);
    let (res, mass) = stem.split_once('_')?;
    (!res.is_empty() && res.chars().all(|c| c.is_ascii_uppercase()) && mass.parse::<f64>().is_ok())
        .then_some(stem)
}

/// `A0A2R8Y4L2_S142` → (`A0A2R8Y4L2`, 'S', 142).
fn parse_index(idx: &str) -> Option<(&str, char, u32)> {
    let (acc, site) = idx.rsplit_once('_')?;
    let mut ch = site.chars();
    let res = ch.next().filter(|c| c.is_ascii_uppercase())?;
    let pos = ch.as_str().parse().ok()?;
    Some((acc, res, pos))
}

impl Normaliser for CombinedSite {
    fn tool(&self) -> &'static str {
        "FragPipe"
    }
    fn file_kind(&self) -> &'static str {
        "combined_site_<mod>.tsv (IonQuant)"
    }
    fn signatures(&self) -> &'static [Signature] {
        &SIGS
    }

    fn normalise(&self, t: &RawTable, _sig: &Signature) -> Result<Normalised> {
        let mut out = Normalised {
            value_type: Some(ValueType::Log2Intensity),
            ..Default::default()
        };
        let fname = t.path.file_name().and_then(|f| f.to_str()).unwrap_or("");
        if let Some(m) = mod_token(fname) {
            out.ptm = Some("phospho".into()); // any other mass is refused below
            if !m.contains("79.96") {
                return Err(Error::Detection(format!(
                    "FragPipe site report {fname:?} is not a phosphorylation report (expected a 79.96 Da modification in the file name)"
                )));
            }
        } else {
            out.notes.push(format!(
                "file name {fname:?} does not follow [combined_site_]<residues>_<mass>.tsv; that the modification is phospho could not be confirmed"
            ));
        }
        let c = |n: &str| {
            t.col(n)
                .ok_or_else(|| Error::Detection(format!("FragPipe site report: missing {n:?}")))
        };
        let (c_idx, c_gene, c_prot) = (c("Index")?, c("Gene")?, c("Protein")?);
        let c_pid = t.col("Protein ID");
        let samples: Vec<(usize, String, Option<usize>)> = t
            .headers
            .iter()
            .enumerate()
            .filter(|(_, h)| !h.ends_with(" MaxLFQ Intensity"))
            .filter_map(|(i, h)| h.strip_suffix(" Intensity").map(|s| (i, s.to_string())))
            .map(|(i, s)| {
                (
                    i,
                    s.clone(),
                    t.col(&format!("{s} Localization Probability")),
                )
            })
            .collect();
        if t.headers.iter().any(|h| h.ends_with(" MaxLFQ Intensity")) {
            out.notes.push(
                "`<exp> MaxLFQ Intensity` columns present but not used; `<exp> Intensity` is used"
                    .into(),
            );
        }
        out.notes
            .push("FragPipe 0 intensities read as missing; values log2-transformed".into());
        for (r, row) in t.rows.iter().enumerate() {
            let prot = &row[c_prot];
            let pid = c_pid.map_or("", |c| row[c].as_str());
            if prot.starts_with("rev_") || pid.starts_with("rev_") {
                *out.dropped.entry("decoy (rev_ prefix)".into()).or_default() += 1;
                continue;
            }
            if prot.starts_with("contam_") || pid.starts_with("contam_") {
                *out.dropped
                    .entry("contaminant (contam_ prefix)".into())
                    .or_default() += 1;
                continue;
            }
            let (acc, res, pos) = parse_index(&row[c_idx]).ok_or_else(|| {
                Error::InvalidInput(format!(
                    "FragPipe site report row {}: cannot parse Index {:?}",
                    r + 1,
                    row[c_idx]
                ))
            })?;
            let gene = Some(row[c_gene].clone()).filter(|g| !g.is_empty());
            for (ci, s, cl) in &samples {
                let ctx = format!("FragPipe row {} column {s:?}", r + 1);
                out.rows.push(CanonicalRow {
                    site_id: row[c_idx].clone(),
                    protein: acc.to_string(),
                    gene: gene.clone(),
                    residue: Some(res),
                    position: Some(pos),
                    sample: s.clone(),
                    value: log2_linear(&row[*ci], &[], &ctx)?.unwrap_or(f64::NAN),
                    sigma: None,
                    localization_prob: match cl {
                        Some(cl) => opt_num(&row[*cl], &ctx)?,
                        None => None,
                    },
                    q_value: None,
                    protein_group: None,
                });
            }
        }
        out.samples = samples.into_iter().map(|s| s.1).collect();
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn index_parsing() {
        assert_eq!(
            super::parse_index("A0A2R8Y4L2_S142"),
            Some(("A0A2R8Y4L2", 'S', 142))
        );
        assert_eq!(super::parse_index("sp_X_Y_T5"), Some(("sp_X_Y", 'T', 5)));
        assert_eq!(super::parse_index("nounderscore"), None);
    }

    #[test]
    fn modification_token() {
        assert_eq!(
            super::mod_token("combined_site_STY_79.9663.tsv"),
            Some("STY_79.9663")
        );
        assert_eq!(super::mod_token("STY_79.9663.tsv"), Some("STY_79.9663"));
        assert_eq!(super::mod_token("K_114.0429.tsv"), Some("K_114.0429"));
        assert_eq!(super::mod_token("sites.tsv"), None);
    }
}
