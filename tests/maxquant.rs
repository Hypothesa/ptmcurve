//! MaxQuant adapter on the small dummy file from the Python test suite.

use phospho_velocity::maxquant::{AdapterOptions, SampleEntry, read_sites};

fn sheet() -> Vec<SampleEntry> {
    // Times here are arbitrary test values: the adapter never infers them.
    [
        ("ES2_1", "ES2", 0.0),
        ("ES2_2", "ES2", 15.0),
        ("ES2_3", "ES2", 60.0),
    ]
    .iter()
    .map(|(c, cond, t)| SampleEntry {
        column: format!("Intensity {c}"),
        condition: cond.to_string(),
        replicate: "1".into(),
        time: *t,
    })
    .collect()
}

const PATH: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/data/Phospho_STY_Sites_dummy.txt"
);

#[test]
fn adapter_filters_decoys_keeps_missing_and_logs() {
    let (obs, rep) = read_sites(PATH, &sheet(), &AdapterOptions::default()).unwrap();
    assert_eq!(rep.n_input_rows, 7);
    assert_eq!(rep.n_sites + rep.n_contaminant + rep.n_reverse, 7);
    assert_eq!(obs.len(), rep.n_sites * 3);
    assert_eq!(
        rep.n_missing,
        obs.iter().filter(|o| o.value.is_nan()).count()
    );
    assert!(
        obs.iter()
            .all(|o| o.value.is_nan() || (o.value > 0.0 && o.value < 64.0))
    );
    assert!(obs.iter().all(|o| o.site_id.contains('_')));
}

#[test]
fn adapter_rejects_unknown_column() {
    let mut s = sheet();
    s[0].column = "Intensity NOPE_1".into();
    assert!(read_sites(PATH, &s, &AdapterOptions::default()).is_err());
}
