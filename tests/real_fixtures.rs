//! Detection and normalisation on real exports (see tests/fixtures/real/README.md).

use ptmcurve::ingest::{self, read};

fn fx(p: &str) -> String {
    format!("{}/tests/fixtures/real/{p}", env!("CARGO_MANIFEST_DIR"))
}

#[test]
fn maxquant_sites_deepflr_label_free_without_experiments() {
    let ing = read(fx("maxquant/deepflr_Phospho_STY_Sites.txt")).unwrap();
    assert_eq!(
        (ing.source.tool, ing.source.file_kind),
        ("MaxQuant", "Phospho (STY)Sites.txt")
    );
    assert!(ing.source.variant.contains("Potential contaminant"));
    assert_eq!(ing.samples, vec!["Intensity"]);
    assert_eq!(ing.n_sites, 2); // two synthetic-protein sites (S5, S9); last line has no newline
    assert_eq!(ing.rows[1].site_id, "sp|SYN06|SYN06_S9");
    assert!((ing.rows[1].value - 29695000000f64.log2()).abs() < 1e-12);
    let r = &ing.rows[0];
    assert!(r.site_id.contains('_') && r.residue.is_some() && r.position.is_some());
    assert!(
        r.localization_prob
            .is_some_and(|p| (0.0..=1.0).contains(&p))
    );
}

#[test]
fn maxquant_evidence_2_0_3_0_is_detected_and_refused_without_phospho() {
    let t = ingest::read_raw(std::path::Path::new(&fx(
        "maxquant/galaxy_2.0.3.0_evidence.txt",
    )))
    .unwrap();
    let (n, sig) = ingest::detect(&t).unwrap();
    assert_eq!((n.tool(), n.file_kind()), ("MaxQuant", "evidence.txt"));
    assert!(sig.variant.starts_with("lowercase"));
    // BSA test data: only Oxidation (M) — no phospho sites to read
    let e = read(fx("maxquant/galaxy_2.0.3.0_evidence.txt"))
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("no phospho modification") && e.contains("Oxidation (M)"),
        "{e}"
    );
}

fn detected(p: &str) -> (&'static str, &'static str, &'static str) {
    let t = ingest::read_raw(std::path::Path::new(&fx(p))).unwrap();
    let (n, sig) = ingest::detect(&t).unwrap();
    (n.tool(), n.file_kind(), sig.variant)
}

fn err(p: &str) -> String {
    read(fx(p)).unwrap_err().to_string()
}

#[test]
fn fragpipe_combined_site() {
    let ing = read(fx("fragpipe/combined_site_STY_79.9663.tsv")).unwrap();
    assert_eq!(ing.source.tool, "FragPipe");
    assert_eq!((ing.n_sites, ing.samples.len()), (200, 10));
    assert_eq!(ing.samples[0], "20250815_002_S988905_37C_1_enriched");
    let r = &ing.rows[0];
    assert_eq!(
        (r.site_id.as_str(), r.residue, r.position),
        ("A0A2R8Y4L2_S142", Some('S'), Some(142))
    );
    assert!((r.value - 32990.836f64.log2()).abs() < 1e-12);
    assert_eq!(r.localization_prob, Some(0.9575));
    assert_eq!(r.gene.as_deref(), Some("HNRNPA1L3"));
    // 924 of 2000 intensities are 0 in this file → missing, not dropped
    assert_eq!(ing.rows.iter().filter(|r| r.value.is_nan()).count(), 924);
}

#[test]
fn fragpipe_18_19_site_table_without_protein_id() {
    // First 3 data rows of PRIDE PXD054441 STY_79.9663.tsv (CC0), unchanged.
    let ing = read(fx("fragpipe/pxd054441/STY_79.9663.tsv")).unwrap();
    assert_eq!(ing.source.tool, "FragPipe");
    assert_eq!(
        ing.source.variant,
        "site table without `Protein ID` (FragPipe 18/19)"
    );
    assert_eq!((ing.n_sites, ing.samples.len()), (3, 220));
    let s = "220724kw_SMaherNBLsTRK_Phos29_S1-A9_1_10689";
    let r = ing
        .rows
        .iter()
        .find(|r| r.site_id == "A0A2Z4LIS9_S15" && r.sample == s)
        .unwrap();
    assert_eq!((r.residue, r.position), (Some('S'), Some(15)));
    assert_eq!(r.protein, "A0A2Z4LIS9");
    assert!((r.value - 13200.83f64.log2()).abs() < 1e-12);
    assert_eq!(r.localization_prob, Some(0.331));
    // 654 of 660 intensities are 0 → missing, not dropped
    assert_eq!(ing.rows.len(), 660);
    assert_eq!(ing.rows.iter().filter(|r| r.value.is_nan()).count(), 654);
}

#[test]
fn spectronaut_long_site_report() {
    let ing = read(fx("spectronaut/Report_test.tsv")).unwrap();
    assert_eq!(ing.source.tool, "Spectronaut");
    assert_eq!(ing.samples, vec!["001_SA001PO_PO4_B25"]);
    // 150 rows: 140 phospho, 6 Carbamidomethyl, 4 Oxidation
    assert_eq!(ing.dropped.values().sum::<usize>(), 10);
    assert_eq!(ing.n_sites, 140);
    let r = ing
        .rows
        .iter()
        .find(|r| r.site_id == "A0A338P6K9_S595")
        .unwrap();
    assert!((r.value - 27645.619140625f64.log2()).abs() < 1e-12);
    assert!((r.localization_prob.unwrap() - 0.9354286789894104).abs() < 1e-15);
    assert_eq!(
        ing.rows
            .iter()
            .filter(|r| r.site_id.ends_with("_M2"))
            .count(),
        22
    );
}

#[test]
fn mztab_openms_phospho_peptides() {
    let ing = read(fx("mztab/quantms_out.mzTab")).unwrap();
    assert_eq!(ing.source.tool, "mzTab");
    assert_eq!(
        ing.samples,
        vec![
            "SF_200217_pPeptideLibrary_pool1_HCDOT_rep1",
            "SF_200217_pPeptideLibrary_pool1_HCDOT_rep2"
        ]
    );
    assert_eq!(
        ing.dropped
            .get("peptide without placed phospho (UNIMOD:21)"),
        Some(&50)
    );
    // SDGGVKPQSNNK 9-UNIMOD:21, abundances 1.856474e06 / 1.94956475e06 (one PEP row)
    let r: Vec<_> = ing
        .rows
        .iter()
        .filter(|r| r.site_id == "IPI00216378_2|SDGGVKPQSNNK|S9")
        .collect();
    assert_eq!(r.len(), 2);
    assert!((r[0].value - 1.856474e6f64.log2()).abs() < 1e-12);
    assert!((r[1].value - 1.94956475e6f64.log2()).abs() < 1e-12);
}

#[test]
fn non_phospho_real_files_are_detected_then_refused() {
    let cases = [
        (
            "diann/alphabase_diann_1.8.1_report_head.tsv",
            "DIA-NN",
            "tsv / ≤1.9",
            "UniMod:21",
        ),
        (
            "diann/pwiz_diann2.0_rep.parquet",
            "DIA-NN",
            "parquet / 2.x",
            "UniMod:21",
        ),
        (
            "pd/PXD051554_mini_PeptideGroups_pd2.4.txt",
            "Proteome Discoverer",
            "PeptideGroups",
            "Phospho",
        ),
        (
            "pd/PXD059385_mini_PeptideGroups_pd3.1.txt",
            "Proteome Discoverer",
            "PeptideGroups",
            "Contaminant = True",
        ),
        (
            "peaks/PrIntMap_PEAKS.db.peptides.H4.OptimizationHXMS.csv",
            "PEAKS",
            "`-10LgP`",
            "+79.97",
        ),
        (
            "skyline/prp_mrm_Experiment14_20180725.csv",
            "Skyline",
            "pivoted",
            "light",
        ),
    ];
    for (p, tool, variant, msg) in cases {
        // Reading a parquet file needs the `parquet` feature.
        if cfg!(not(feature = "parquet")) && p.ends_with(".parquet") {
            continue;
        }
        let (t, _, v) = detected(p);
        assert_eq!(t, tool, "{p}");
        assert!(v.starts_with(variant), "{p}: {v}");
        let e = err(p);
        assert!(e.contains(msg), "{p}: {e}");
    }
}
