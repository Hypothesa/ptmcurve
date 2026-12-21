//! DIA-NN normalisers.
//!
//! DIA-NN never writes its version into a report; the variants below are
//! told apart by their column sets.
//!
//! ## `*.phosphosites_90.tsv` / `*.phosphosites_99.tsv` (DIA-NN ≥ 1.9)
//!
//! Wide site matrix: `Protein, Protein.Names, Gene.Names, Residue, Site,
//! Sequence`, then one column per run (header = raw-file path). `Site` is the
//! protein position; 0 = missing; values linear → log2. The 0.9 / 0.99
//! localisation threshold is in the file name only and is reported in a note;
//! the matrix has no per-value localisation probability.
//!
//! ## Main report (`report.parquet` 1.9+/2.x, `report.tsv` ≤ 1.9)
//!
//! Long, one row per precursor × run (× `Channel`). Phosphorylation is
//! `(UniMod:21)` in `Modified.Sequence`. The report carries no protein
//! position that is verified per modification, so
//! `site_id = <first protein of Protein.Group>|<stripped peptide>|<residue><position in peptide>`
//! and `position` is empty. `Precursor.Normalised` (0 = missing) is summed
//! over the precursors (charge states) of a site in a run, then log2;
//! `localization_prob` is the maximum `PTM.Site.Confidence`, `q_value` the
//! minimum `Q.Value`. Rows with `Decoy = 1` are dropped. DIA-NN has no
//! contaminant flag. Sample = `Run` (plus `|<Channel>` for multiplexed runs).

use super::common::{
    Combine, LongGrid, SiteMeta, linear, log2_linear, opt_num, peptide_site_id, protein_group,
    tagged_sites,
};
use super::{CanonicalRow, Col, Normalised, Normaliser, RawTable, Signature};
use crate::data::ValueType;
use crate::error::{Error, Result};

/// `*.phosphosites_90/99.tsv` normaliser.
pub struct SiteMatrix;

const MATRIX_META: [&str; 6] = [
    "Protein",
    "Protein.Names",
    "Gene.Names",
    "Residue",
    "Site",
    "Sequence",
];

static MATRIX_SIGS: [Signature; 1] = [Signature {
    variant: "site matrix",
    versions: "header verified on a real DIA-NN 2.x report.phosphosites_90.tsv (DE-LIMP v1.0 release asset; PolyForm-Noncommercial, not vendored) and in the DIA-NN 1.9.2/2.0 README; test fixture is synthetic with that header",
    required: &[
        Col::Exact("Protein"),
        Col::Exact("Protein.Names"),
        Col::Exact("Gene.Names"),
        Col::Exact("Residue"),
        Col::Exact("Site"),
        Col::Exact("Sequence"),
    ],
    forbidden: &[Col::Exact("Run"), Col::Exact("Precursor.Id")],
}];

impl Normaliser for SiteMatrix {
    fn tool(&self) -> &'static str {
        "DIA-NN"
    }
    fn file_kind(&self) -> &'static str {
        "phosphosites_90/99.tsv"
    }
    fn signatures(&self) -> &'static [Signature] {
        &MATRIX_SIGS
    }

    fn normalise(&self, t: &RawTable, _sig: &Signature) -> Result<Normalised> {
        let mut out = Normalised {
            value_type: Some(ValueType::Log2Intensity),
            ..Default::default()
        };
        let fname = t.path.file_name().and_then(|f| f.to_str()).unwrap_or("");
        if !fname.contains("phosphosites_") {
            out.notes.push(format!(
                "file name {fname:?} does not contain `phosphosites_`; that this is a phospho site matrix could not be confirmed"
            ));
        }
        for thr in ["90", "99"] {
            if fname.contains(&format!("phosphosites_{thr}")) {
                out.notes.push(format!(
                    "DIA-NN site localisation threshold 0.{thr} (from the file name)"
                ));
            }
        }
        if fname.contains("phosphosites_") {
            out.ptm = Some("phospho".into());
        }
        let c = |n: &str| t.col(n).unwrap();
        let (c_prot, c_gene, c_res, c_site) =
            (c("Protein"), c("Gene.Names"), c("Residue"), c("Site"));
        let samples: Vec<(usize, String)> = t
            .headers
            .iter()
            .enumerate()
            .filter(|(_, h)| !MATRIX_META.contains(&h.as_str()))
            .map(|(i, h)| (i, h.clone()))
            .collect();
        if samples.is_empty() {
            return Err(Error::Detection(
                "DIA-NN site matrix has no run columns".into(),
            ));
        }
        out.notes.push("run columns are raw-file paths as written by DIA-NN; 0 read as missing; values log2-transformed".into());
        for (r, row) in t.rows.iter().enumerate() {
            let res = row[c_res]
                .chars()
                .next()
                .filter(|c| c.is_ascii_alphabetic());
            let pos: Option<u32> = row[c_site].trim().parse().ok();
            let (Some(res), Some(pos)) = (res, pos) else {
                return Err(Error::InvalidInput(format!(
                    "DIA-NN site matrix row {}: cannot read Residue {:?} / Site {:?}",
                    r + 1,
                    row[c_res],
                    row[c_site]
                )));
            };
            let protein = row[c_prot].clone();
            let gene = Some(row[c_gene].clone()).filter(|g| !g.is_empty());
            for (ci, s) in &samples {
                out.rows.push(CanonicalRow {
                    site_id: format!("{protein}_{res}{pos}"),
                    protein: protein.clone(),
                    gene: gene.clone(),
                    residue: Some(res),
                    position: Some(pos),
                    sample: s.clone(),
                    value: log2_linear(
                        &row[*ci],
                        &[],
                        &format!("DIA-NN row {} column {s:?}", r + 1),
                    )?
                    .unwrap_or(f64::NAN),
                    sigma: None,
                    localization_prob: None,
                    q_value: None,
                    protein_group: protein_group(&row[c_prot]),
                });
            }
        }
        out.samples = samples.into_iter().map(|s| s.1).collect();
        Ok(out)
    }
}

/// DIA-NN main report normaliser.
pub struct MainReport;

static MAIN_SIGS: [Signature; 2] = [
    Signature {
        variant: "parquet / 2.x columns (Protein.Sites, no File.Name)",
        versions: "tested on a real file: ProteoWizard pwiz BiblioSpec tests/inputs/diann2-parquet/rep.parquet (Apache-2.0, DIA-NN 2.0); no phospho rows in it",
        required: &[
            Col::Exact("Run"),
            Col::Exact("Protein.Group"),
            Col::Exact("Modified.Sequence"),
            Col::Exact("Precursor.Id"),
            Col::Exact("Precursor.Normalised"),
            Col::Exact("Q.Value"),
            Col::Exact("Protein.Sites"),
        ],
        forbidden: &[Col::Exact("File.Name")],
    },
    Signature {
        variant: "tsv / ≤1.9 columns (File.Name)",
        versions: "tested on a real file: MannLabs/alphabase tests/integration/input_data/diann_1.8.1_report_head.tsv (Apache-2.0, DIA-NN 1.8.1, re-saved by pandas); no phospho rows in it",
        required: &[
            Col::Exact("File.Name"),
            Col::Exact("Run"),
            Col::Exact("Protein.Group"),
            Col::Exact("Modified.Sequence"),
            Col::Exact("Precursor.Id"),
            Col::Exact("Precursor.Normalised"),
            Col::Exact("Q.Value"),
        ],
        forbidden: &[Col::Exact("Protein.Sites")],
    },
];

impl Normaliser for MainReport {
    fn tool(&self) -> &'static str {
        "DIA-NN"
    }
    fn file_kind(&self) -> &'static str {
        "main report"
    }
    fn signatures(&self) -> &'static [Signature] {
        &MAIN_SIGS
    }

    fn normalise(&self, t: &RawTable, _sig: &Signature) -> Result<Normalised> {
        let c = |n: &str| t.col(n).unwrap();
        let (c_run, c_pg, c_mod, c_q, c_quant) = (
            c("Run"),
            c("Protein.Group"),
            c("Modified.Sequence"),
            c("Q.Value"),
            c("Precursor.Normalised"),
        );
        let (c_gene, c_conf, c_decoy, c_chan) = (
            t.col("Genes"),
            t.col("PTM.Site.Confidence"),
            t.col("Decoy"),
            t.col("Channel"),
        );
        let mut out = Normalised {
            value_type: Some(ValueType::Log2Intensity),
            ptm: Some("phospho".into()),
            ..Default::default()
        };
        let mut grid = LongGrid::new(Combine::Sum);
        for (r, row) in t.rows.iter().enumerate() {
            let ctx = format!("DIA-NN row {}", r + 1);
            let mut sample = row[c_run].clone();
            if let Some(ch) = c_chan.map(|i| &row[i]).filter(|ch| !ch.is_empty()) {
                sample = format!("{sample}|{ch}");
            }
            grid.sample(&sample);
            if c_decoy.is_some_and(|i| row[i].trim() == "1") {
                *out.dropped.entry("decoy (Decoy = 1)".into()).or_default() += 1;
                continue;
            }
            let (plain, sites) = tagged_sites(&row[c_mod], |tag| tag == "UniMod:21");
            if sites.is_empty() {
                *out.dropped
                    .entry("precursor without phospho (UniMod:21)".into())
                    .or_default() += 1;
                continue;
            }
            let protein = row[c_pg].split(';').next().unwrap_or("").to_string();
            let meta = SiteMeta {
                protein: protein.clone(),
                gene: c_gene
                    .map(|g| row[g].split(';').next().unwrap_or("").to_string())
                    .filter(|g| !g.is_empty()),
                residue: None,
                position: None,
                group: protein_group(&row[c_pg]),
            };
            let v = linear(&row[c_quant], &[], &ctx)?;
            let loc = match c_conf {
                Some(i) => opt_num(&row[i], &ctx)?,
                None => None,
            };
            let q = opt_num(&row[c_q], &ctx)?;
            for s in sites {
                let meta = SiteMeta {
                    residue: Some(s.1),
                    ..meta.clone()
                };
                grid.add(
                    &peptide_site_id(&protein, &plain, s),
                    &meta,
                    &sample,
                    v,
                    loc,
                    q,
                )?;
            }
        }
        if grid.is_empty() {
            return Err(Error::Detection(format!(
                "DIA-NN main report has no phosphorylated precursors (no `(UniMod:21)` in Modified.Sequence); rows: {:?}",
                out.dropped
            )));
        }
        out.notes.push(format!(
            "Precursor.Normalised summed over precursors per site and run ({} rows combined), then log2; 0 read as missing",
            grid.n_combined
        ));
        out.notes.push("site_id = <protein>|<peptide>|<residue><position in peptide>: the main report has no verified per-modification protein position".into());
        out.notes
            .push("DIA-NN reports no contaminant flag; contaminants are not removed".into());
        let (rows, samples) = grid.finish();
        out.rows = rows;
        out.samples = samples;
        Ok(out)
    }
}
