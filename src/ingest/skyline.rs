//! Skyline normalisers.
//!
//! ## Custom report, long (one row per precursor × replicate)
//!
//! Column captions are Skyline resource strings (`ColumnCaptions.resx` in
//! ProteoWizard): localized captions (`Protein Name`, `Peptide Modified
//! Sequence`, `Replicate Name`, `Total Area`) are the CSV/TSV default and
//! invariant captions (`ProteinName`, …) the parquet default.
//!
//! * Sample = `Replicate Name`; quantity = `Total Area` (linear; `#N/A` =
//!   missing; 0 is a measured value in Skyline but is read as missing, like
//!   every other tool here, and counted in a note);
//! * phosphorylation is a mass tag in the modified sequence (`S[+80]`,
//!   `S[+79.966331]`): any tag within 0.05 Da of +79.966 counts;
//! * Skyline reports no localisation probability; `site_id` is peptide-level
//!   (`<protein>|<plain peptide>|<residue><position in peptide>`) because the
//!   protein offset column has not been verified on a real export;
//! * decoys sit under the protein `Decoys` and are dropped; Skyline has no
//!   contaminant flag.
//!
//! A report pivoted by isotope label (`light Total Area`, `heavy Total Area`)
//! is recognised but refused: which label is the sample and which the
//! standard is a study decision, not something the file says.

use super::common::{
    Combine, LongGrid, SiteMeta, linear, peptide_site_id, protein_group, tagged_sites,
};
use super::{Col, Normalised, Normaliser, RawTable, Signature};
use crate::data::ValueType;
use crate::error::{Error, Result};

/// Skyline report normaliser.
pub struct Report;

static SIGS: [Signature; 3] = [
    Signature {
        variant: "long, localized captions",
        versions: "captions from ProteoWizard Skyline ColumnCaptions.resx @ff05119e (vendor source); no openly licensed real phospho export tested",
        required: &[
            Col::Exact("Protein Name"),
            Col::Exact("Peptide Modified Sequence"),
            Col::Exact("Replicate Name"),
            Col::Exact("Total Area"),
        ],
        forbidden: &[],
    },
    Signature {
        variant: "long, invariant captions",
        versions: "captions from ProteoWizard Skyline ColumnCaptions.resx / DsvWriterTest @ff05119e (vendor source); no real export tested",
        required: &[
            Col::Exact("ProteinName"),
            Col::Exact("PeptideModifiedSequence"),
            Col::Exact("ReplicateName"),
            Col::Exact("TotalArea"),
        ],
        forbidden: &[],
    },
    Signature {
        variant: "pivoted by isotope label (`<label> Total Area`)",
        versions: "tested on a real file: ericminikel/prp_mrm @b61d883 data/skyline/Experiment14_20180725.csv (CC-BY-4.0; Skyline ~4.x, 2018); reading is refused",
        required: &[
            Col::Exact("Protein Name"),
            Col::Exact("Peptide Modified Sequence"),
            Col::Exact("Replicate Name"),
            Col::Suffix(" Total Area"),
        ],
        forbidden: &[Col::Exact("Total Area")],
    },
];

fn is_phospho_tag(tag: &str) -> bool {
    tag.strip_prefix('+')
        .and_then(|m| m.parse::<f64>().ok())
        .is_some_and(|m| (m - 79.966).abs() < 0.05)
}

impl Normaliser for Report {
    fn tool(&self) -> &'static str {
        "Skyline"
    }
    fn file_kind(&self) -> &'static str {
        "custom report"
    }
    fn signatures(&self) -> &'static [Signature] {
        &SIGS
    }

    fn normalise(&self, t: &RawTable, sig: &Signature) -> Result<Normalised> {
        if sig.variant.starts_with("pivoted") {
            let labels: Vec<&str> = t
                .headers
                .iter()
                .filter_map(|h| h.strip_suffix(" Total Area"))
                .collect();
            return Err(Error::Detection(format!(
                "Skyline report pivoted by isotope label {labels:?}: which label is the sample is not stated in the file; export a long report with a `Total Area` column per precursor, filtered to the label to analyse"
            )));
        }
        let inv = sig.variant.contains("invariant");
        let name = |loc: &'static str, invariant: &'static str| if inv { invariant } else { loc };
        let c = |n: &str| t.col(n).unwrap();
        let (c_prot, c_mod, c_rep, c_area) = (
            c(name("Protein Name", "ProteinName")),
            c(name("Peptide Modified Sequence", "PeptideModifiedSequence")),
            c(name("Replicate Name", "ReplicateName")),
            c(name("Total Area", "TotalArea")),
        );
        let c_gene = t.col(name("Protein Gene", "ProteinGene"));
        let mut out = Normalised {
            value_type: Some(ValueType::Log2Intensity),
            ptm: Some("phospho".into()),
            ..Default::default()
        };
        let mut grid = LongGrid::new(Combine::Sum);
        let mut zeros = 0usize;
        for (r, row) in t.rows.iter().enumerate() {
            let ctx = format!("Skyline row {}", r + 1);
            grid.sample(&row[c_rep]);
            if row[c_prot] == "Decoys" {
                *out.dropped
                    .entry("decoy (protein `Decoys`)".into())
                    .or_default() += 1;
                continue;
            }
            let (plain, sites) = tagged_sites(&row[c_mod], is_phospho_tag);
            if sites.is_empty() {
                *out.dropped
                    .entry("precursor without phospho (+80)".into())
                    .or_default() += 1;
                continue;
            }
            if row[c_area].trim() == "0" {
                zeros += 1;
            }
            let v = linear(&row[c_area], &[], &ctx)?;
            let protein = row[c_prot].clone();
            for s in sites {
                let meta = SiteMeta {
                    protein: protein.clone(),
                    gene: c_gene
                        .map(|g| row[g].clone())
                        .filter(|g| !g.is_empty() && g != "#N/A"),
                    residue: Some(s.1),
                    position: None,
                    group: protein_group(&row[c_prot]),
                };
                grid.add(
                    &peptide_site_id(&protein, &plain, s),
                    &meta,
                    &row[c_rep],
                    v,
                    None,
                    None,
                )?;
            }
        }
        if grid.is_empty() {
            return Err(Error::Detection(format!(
                "Skyline report has no phosphorylated precursor (`[+80]` in the modified sequence); rows dropped: {:?}",
                out.dropped
            )));
        }
        out.notes.push(format!("Total Area summed over precursors per site and replicate, then log2; #N/A and 0 read as missing ({zeros} zeros)"));
        out.notes
            .push("Skyline reports no localisation probability; site_id is peptide-level".into());
        let (rows, samples) = grid.finish();
        out.rows = rows;
        out.samples = samples;
        Ok(out)
    }
}
