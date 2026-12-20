//! Detection and normalisation on real exports (see tests/fixtures/real/README.md).

use phospho_velocity::ingest::{self, read};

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
