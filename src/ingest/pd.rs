//! Proteome Discoverer normalisers.
//!
//! ## PeptideGroups export (`*_PeptideGroups.txt`)
//!
//! Tab-separated, every field quoted. One row per peptide group;
//! `Abundance: <file>: <sample>` columns are linear (0 / empty / a single
//! space = missing). `Abundances (Scaled|Normalized|Grouped)` and
//! `Abundances Count` columns are not read.
//!
//! * Phospho sites come from `Modifications in Master Proteins`, e.g.
//!   `E9Q0S6 1xPhospho [S1468(100)]`: accession, residue, protein position
//!   and the ptmRS site probability (percent → [0, 1]). Unplaced sites
//!   (`[S]`, `[S/T]`) are counted and dropped. Several peptide groups for one
//!   site (missed cleavages, other modifications) are summed per sample;
//! * `Contaminant = True` rows are dropped and counted (PD 3.x; the column is
//!   absent in older exports);
//! * `q_value` from `q-Value` (PD 3.x) or `Qvality q-value` (PD 2.4).
//!
//! The site grammar above is from a real phospho PeptideGroups export whose
//! licence does not allow vendoring; the separator between several proteins
//! and modifications (`; `) is from non-phospho real files. A string that does
//! not follow it is an error, not a guess.

use super::common::{Combine, LongGrid, SiteMeta, linear, opt_num, protein_group};
use super::{Col, Normalised, Normaliser, RawTable, Signature};
use crate::data::ValueType;
use crate::error::{Error, Result};

/// PeptideGroups normaliser.
pub struct PeptideGroups;

static SIGS: [Signature; 1] = [Signature {
    variant: "PeptideGroups",
    versions: "tested on real files: MassDynamics/pd-to-md-format-converter @1ffe436 tests/data PXD051554 (PD 2.4) and PXD059385 (PD 3.1.0.638) PeptideGroups minis (PRIDE CC0; repo Apache-2.0); neither contains phospho",
    required: &[
        Col::Exact("Annotated Sequence"),
        Col::Exact("Master Protein Accessions"),
        Col::Exact("Positions in Master Proteins"),
        Col::Exact("Modifications"),
        Col::Exact("Modifications in Master Proteins"),
        Col::Prefix("Abundance: "),
    ],
    forbidden: &[Col::Exact("Spectrum File")],
}];

/// One placed phospho site from `Modifications in Master Proteins`.
#[derive(Debug, PartialEq)]
pub(crate) struct PdSite {
    pub protein: String,
    pub residue: char,
    pub position: u32,
    pub prob: Option<f64>,
}

/// Split at `; ` outside brackets.
fn split_top(s: &str) -> Vec<&str> {
    let (mut out, mut depth, mut start) = (Vec::new(), 0i32, 0usize);
    for (i, c) in s.char_indices() {
        match c {
            '[' => depth += 1,
            ']' => depth -= 1,
            ';' if depth == 0 => {
                out.push(s[start..i].trim());
                start = i + 1;
            }
            _ => {}
        }
    }
    out.push(s[start..].trim());
    out.into_iter().filter(|p| !p.is_empty()).collect()
}

/// Parse `Modifications in Master Proteins`. Returns placed phospho sites and
/// the number of unplaced ones. A malformed phospho entry is an error.
pub(crate) fn parse_master_mods(s: &str) -> std::result::Result<(Vec<PdSite>, usize), String> {
    let mut sites = Vec::new();
    let mut unplaced = 0;
    let mut protein: Option<String> = None;
    for piece in split_top(s) {
        // optional leading accession, then `<n>x<Mod> [<sites>]`
        let (head, rest) = match piece.split_once(' ') {
            Some((a, r))
                if !a.contains('x')
                    || !a
                        .split('x')
                        .next()
                        .unwrap()
                        .chars()
                        .all(|c| c.is_ascii_digit()) =>
            {
                (Some(a), r.trim())
            }
            _ => (None, piece),
        };
        if let Some(a) = head {
            protein = Some(a.to_string());
        }
        let Some((count_mod, list)) = rest.split_once(" [") else {
            return Err(format!("cannot read modification entry {piece:?}"));
        };
        let Some((_, name)) = count_mod.split_once('x') else {
            return Err(format!("cannot read modification entry {piece:?}"));
        };
        if name != "Phospho" {
            continue;
        }
        let Some(protein) = protein.clone() else {
            return Err(format!(
                "phospho entry without a protein accession: {piece:?}"
            ));
        };
        let list = list
            .strip_suffix(']')
            .ok_or_else(|| format!("unterminated site list in {piece:?}"))?;
        for site in list.split(';').map(str::trim) {
            let (core, prob) = match site.split_once('(') {
                Some((c, p)) => {
                    let p = p
                        .strip_suffix(')')
                        .ok_or_else(|| format!("bad probability in {site:?}"))?;
                    (
                        c,
                        Some(
                            p.parse::<f64>()
                                .map_err(|_| format!("bad probability in {site:?}"))?
                                / 100.0,
                        ),
                    )
                }
                None => (site, None),
            };
            let mut ch = core.chars();
            let res = ch.next().filter(|c| c.is_ascii_uppercase());
            let pos = ch.as_str().parse::<u32>().ok();
            match (res, pos) {
                (Some(residue), Some(position)) => sites.push(PdSite {
                    protein: protein.clone(),
                    residue,
                    position,
                    prob,
                }),
                (Some(_), None) => unplaced += 1, // `S` or `S/T`: position not determined
                _ => return Err(format!("cannot read phospho site {site:?}")),
            }
        }
    }
    Ok((sites, unplaced))
}

impl Normaliser for PeptideGroups {
    fn tool(&self) -> &'static str {
        "Proteome Discoverer"
    }
    fn file_kind(&self) -> &'static str {
        "PeptideGroups.txt"
    }
    fn signatures(&self) -> &'static [Signature] {
        &SIGS
    }

    fn normalise(&self, t: &RawTable, _sig: &Signature) -> Result<Normalised> {
        let c_mods = t.col("Modifications in Master Proteins").unwrap();
        let c_cont = t.col("Contaminant");
        let c_master = t.col("Master Protein Accessions");
        let c_q = t.col("q-Value").or_else(|| t.col("Qvality q-value"));
        let samples: Vec<(usize, String)> = t
            .headers
            .iter()
            .enumerate()
            .filter_map(|(i, h)| h.strip_prefix("Abundance: ").map(|s| (i, s.to_string())))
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
            let ctx = format!("Proteome Discoverer row {}", r + 1);
            if c_cont.is_some_and(|i| row[i].eq_ignore_ascii_case("true")) {
                *out.dropped
                    .entry("contaminant (Contaminant = True)".into())
                    .or_default() += 1;
                continue;
            }
            let (sites, unplaced) = parse_master_mods(&row[c_mods])
                .map_err(|e| Error::InvalidInput(format!("{ctx}: {e}")))?;
            if unplaced > 0 {
                *out.dropped
                    .entry("phospho site without a determined position".into())
                    .or_default() += unplaced;
            }
            if sites.is_empty() {
                *out.dropped
                    .entry("peptide group without a placed phospho site".into())
                    .or_default() += 1;
                continue;
            }
            let q = match c_q {
                Some(i) => opt_num(&row[i], &ctx)?,
                None => None,
            };
            for site in &sites {
                let id = format!("{}_{}{}", site.protein, site.residue, site.position);
                let meta = SiteMeta {
                    protein: site.protein.clone(),
                    gene: None,
                    residue: Some(site.residue),
                    position: Some(site.position),
                    group: c_master.and_then(|i| protein_group(&row[i])),
                };
                for (ci, s) in &samples {
                    grid.add(&id, &meta, s, linear(&row[*ci], &[], &ctx)?, site.prob, q)?;
                }
            }
        }
        if grid.is_empty() {
            return Err(Error::Detection(format!(
                "Proteome Discoverer PeptideGroups export has no placed phospho site (`xPhospho [..]` in Modifications in Master Proteins); rows dropped: {:?}",
                out.dropped
            )));
        }
        out.notes.push(format!(
            "abundances summed over peptide groups per site ({} combined), then log2; empty / 0 read as missing",
            grid.n_combined
        ));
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
    fn master_protein_mods() {
        let (s, u) = parse_master_mods("E9Q0S6 1xPhospho [S1468(100)]").unwrap();
        assert_eq!(
            s,
            vec![PdSite {
                protein: "E9Q0S6".into(),
                residue: 'S',
                position: 1468,
                prob: Some(1.0)
            }]
        );
        assert_eq!(u, 0);
        let (s, u) =
            parse_master_mods("P1 1xOxidation [M10]; 2xPhospho [S12(99.5); T15(0.5)]").unwrap();
        assert_eq!(s.len(), 2);
        assert_eq!(
            (s[1].residue, s[1].position, s[1].prob),
            ('T', 15, Some(0.005))
        );
        assert_eq!(u, 0);
        assert_eq!(
            parse_master_mods("P1 1xPhospho [S/T]").unwrap(),
            (vec![], 1)
        );
        assert_eq!(
            parse_master_mods("PSA7_YEAST 1xAcetyl [N-Term]").unwrap(),
            (vec![], 0)
        );
        assert_eq!(parse_master_mods("").unwrap(), (vec![], 0));
        assert!(parse_master_mods("P1 1xPhospho [S12(abc)]").is_err());
    }
}
