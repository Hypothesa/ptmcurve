//! Spectronaut normalisers.
//!
//! ## PTM site report, Normal (long) format
//!
//! One row per site × run. Columns used: `R.FileName` (sample),
//! `PTM.ProteinId`, `PTM.SiteAA`, `PTM.SiteLocation`, `PTM.Multiplicity`,
//! `PTM.ModificationTitle`, `PTM.Quantity` (linear), `PTM.SiteProbability`.
//!
//! * Fixed modifications are reported as site rows too (e.g.
//!   `Carbamidomethyl (C)`): only titles starting with `Phospho` are kept;
//!   the rest are dropped and counted;
//! * the quantity is per site *and multiplicity* (how many phospho groups the
//!   peptides carried). Multiplicity 1 gives `site_id = <protein>_<aa><pos>`;
//!   other multiplicities get a `_M<n>` suffix, so they stay separate series;
//! * `site_id` is built from the columns, not parsed from `PTM.CollapseKey`,
//!   whose layout changed between versions (`ACC_S86_M3` vs `ACC_S595_M1_3`);
//! * missing values are `Filtered` (q-value filter) or `NaN`; both → missing.
//!   Sites absent from a run are written as explicit missing values;
//! * the report has no precursor q-value, no decoy and no contaminant column.
//!   `R.Condition` / `R.Replicate` are reported in a note but the run time is
//!   never in the file, so the design still comes from SDRF, sample names or a
//!   design table.
//!
//! The Run Pivot (wide) site report (`[N] <file>.PTM.Quantity` columns) is
//! recognised but refused: no real example of it has been tested.

use std::collections::BTreeSet;

use super::common::{Combine, LongGrid, SiteMeta, linear, opt_num, protein_group};
use super::{Col, Normalised, Normaliser, RawTable, Signature};
use crate::data::ValueType;
use crate::error::{Error, Result};

/// Spectronaut PTM site report normaliser.
pub struct PtmSites;

static SIGS: [Signature; 2] = [
    Signature {
        variant: "Normal (long) format",
        versions: "tested on a real file: prolfqua/prolfquappPTMreaders inst/extdata/BGS_site/Report_test.tsv @5e866ce (MIT; Spectronaut version not recorded, has SN 20 columns PTM.Stoichiometry / PTM.QuantityPerProtein)",
        required: &[
            Col::Exact("R.FileName"),
            Col::Exact("PTM.ProteinId"),
            Col::Exact("PTM.SiteAA"),
            Col::Exact("PTM.SiteLocation"),
            Col::Exact("PTM.SiteProbability"),
            Col::Exact("PTM.Quantity"),
            Col::Exact("PTM.Multiplicity"),
            Col::Exact("PTM.ModificationTitle"),
        ],
        forbidden: &[],
    },
    Signature {
        variant: "Run Pivot (wide) format",
        versions: "headers documented in the Spectronaut 17/20 manuals; no real example tested, so reading is refused",
        required: &[Col::Suffix(".PTM.Quantity"), Col::Exact("PTM.SiteAA")],
        forbidden: &[Col::Exact("PTM.Quantity")],
    },
];

impl Normaliser for PtmSites {
    fn tool(&self) -> &'static str {
        "Spectronaut"
    }
    fn file_kind(&self) -> &'static str {
        "PTM site report"
    }
    fn signatures(&self) -> &'static [Signature] {
        &SIGS
    }

    fn normalise(&self, t: &RawTable, sig: &Signature) -> Result<Normalised> {
        if sig.variant.starts_with("Run Pivot") {
            return Err(Error::Detection(
                "Spectronaut Run Pivot PTM site report recognised, but this layout has not been verified on a real file; export the PTM site report in Normal (long) format".into(),
            ));
        }
        let c = |n: &str| {
            t.col(n)
                .ok_or_else(|| Error::Detection(format!("Spectronaut site report: missing {n:?}")))
        };
        let (c_run, c_prot, c_aa, c_loc, c_prob, c_q, c_mult, c_title) = (
            c("R.FileName")?,
            c("PTM.ProteinId")?,
            c("PTM.SiteAA")?,
            c("PTM.SiteLocation")?,
            c("PTM.SiteProbability")?,
            c("PTM.Quantity")?,
            c("PTM.Multiplicity")?,
            c("PTM.ModificationTitle")?,
        );
        let c_gene = t.col("PG.Genes");
        let mut out = Normalised {
            value_type: Some(ValueType::Log2Intensity),
            ptm: Some("phospho".into()),
            ..Default::default()
        };
        let mut grid = LongGrid::new(Combine::Unique);
        let mut n_filtered = 0usize;
        let mut multi_protein = 0usize;
        let mut annotations: BTreeSet<String> = BTreeSet::new();
        for (r, row) in t.rows.iter().enumerate() {
            let ctx = format!("Spectronaut row {}", r + 1);
            let run = &row[c_run];
            grid.sample(run);
            if !row[c_title].starts_with("Phospho") {
                *out.dropped
                    .entry(format!("non-phospho site rows ({})", row[c_title]))
                    .or_default() += 1;
                continue;
            }
            let prot_all = &row[c_prot];
            if prot_all.contains(';') {
                multi_protein += 1;
            }
            let protein = prot_all.split(';').next().unwrap_or("").to_string();
            let res = row[c_aa].chars().next().filter(|c| c.is_ascii_alphabetic());
            let pos: Option<u32> = row[c_loc]
                .split(';')
                .next()
                .and_then(|p| p.trim().parse().ok());
            let (Some(res), Some(pos)) = (res, pos) else {
                return Err(Error::InvalidInput(format!(
                    "{ctx}: cannot read site from PTM.SiteAA {:?} / PTM.SiteLocation {:?}",
                    row[c_aa], row[c_loc]
                )));
            };
            let mult = row[c_mult].trim();
            let mut site_id = format!("{protein}_{res}{pos}");
            if mult != "1" {
                site_id.push_str(&format!("_M{mult}"));
            }
            if row[c_q] == "Filtered" {
                n_filtered += 1;
            }
            let v = linear(&row[c_q], &["Filtered"], &ctx)?;
            let meta = SiteMeta {
                protein,
                gene: c_gene
                    .map(|g| row[g].split(';').next().unwrap_or("").to_string())
                    .filter(|g| !g.is_empty()),
                residue: Some(res),
                position: Some(pos),
                group: protein_group(prot_all),
            };
            grid.add(&site_id, &meta, run, v, opt_num(&row[c_prob], &ctx)?, None)?;
            for (name, col) in [
                ("R.Condition", t.col("R.Condition")),
                ("R.Replicate", t.col("R.Replicate")),
            ] {
                if let Some(ci) = col {
                    annotations.insert(format!("{run}: {name}={}", row[ci]));
                }
            }
        }
        let (rows, samples) = grid.finish();
        out.rows = rows;
        out.samples = samples;
        out.notes.push("PTM.Quantity log2-transformed; `Filtered` / `NaN` read as missing; sites absent from a run written as missing".into());
        out.notes
            .push("sites with PTM.Multiplicity ≠ 1 carry a `_M<n>` suffix".into());
        if n_filtered > 0 {
            out.notes.push(format!(
                "{n_filtered} quantities were `Filtered` by Spectronaut"
            ));
        }
        if multi_protein > 0 {
            out.notes.push(format!(
                "{multi_protein} rows map to several proteins; the first PTM.ProteinId is used"
            ));
        }
        if !annotations.is_empty() {
            out.notes.push(format!(
                "run annotations in the file (no time information): {}",
                annotations.into_iter().collect::<Vec<_>>().join("; ")
            ));
        }
        Ok(out)
    }
}
