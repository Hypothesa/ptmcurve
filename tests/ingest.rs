//! Detection, normalisation and design-resolution tests.

use std::io::Write;
use std::path::PathBuf;

use phospho_velocity::design;
use phospho_velocity::ingest::{self, read};
use proptest::prelude::*;

fn tmp(name: &str, content: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "pv-ingest-{}-{}",
        std::process::id(),
        name.replace('.', "_")
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join(name);
    std::fs::File::create(&p)
        .unwrap()
        .write_all(content.as_bytes())
        .unwrap();
    p
}

/// (protein, position, residue, Reverse, contaminant, two intensities)
type MqRow<'a> = (&'a str, &'a str, &'a str, &'a str, &'a str, [f64; 2]);

/// Header layout copied from the real PXD000901 Phospho (STY)Sites.txt
/// (subset of columns, same names); values are synthetic.
fn mq_sites(contaminant_col: &str, rows: &[MqRow<'_>]) -> String {
    let mut s = format!(
        "Proteins\tPositions within proteins\tLeading proteins\tLocalization prob\tAmino acid\tPhospho (STY) Probabilities\t\
         Intensity\tIntensity L\tIntensity H\tIntensity A_15min_1\tIntensity L A_15min_1\tIntensity A_15min_1___1\tIntensity A_60min_1\t\
         Reverse\t{contaminant_col}\n"
    );
    for (prot, pos, aa, rev, con, v) in rows {
        s += &format!(
            "{prot}\t{pos}\t{prot}\t0.9\t{aa}\tAAS(0.9)K\t1\t1\t1\t{}\t9\t9\t{}\t{rev}\t{con}\n",
            v[0], v[1]
        );
    }
    s
}

#[test]
fn detects_maxquant_sites_old_variant_and_normalises() {
    let p = tmp(
        "Phospho (STY)Sites.txt",
        &mq_sites(
            "Contaminant",
            &[
                ("P1;P2", "10;12", "S", "", "", [1024.0, 0.0]),
                ("REV__X", "5", "T", "+", "", [1.0, 1.0]),
                ("CON__Y", "7", "Y", "", "+", [1.0, 1.0]),
            ],
        ),
    );
    let ing = read(&p).unwrap();
    assert_eq!(ing.source.tool, "MaxQuant");
    assert!(ing.source.variant.contains("`Contaminant`"));
    assert_eq!(ing.samples, vec!["A_15min_1", "A_60min_1"]);
    assert_eq!(ing.rows.len(), 2);
    assert_eq!(ing.rows[0].site_id, "P1_S10");
    assert_eq!(ing.rows[0].value, 10.0); // log2(1024)
    assert!(ing.rows[1].value.is_nan()); // MaxQuant 0 → missing
    assert_eq!(ing.dropped.get("decoy (Reverse = +)"), Some(&1));
    assert_eq!(ing.dropped.get("contaminant"), Some(&1));
    assert_eq!(ing.source.sha256.len(), 64);
}

#[test]
fn detects_maxquant_sites_new_variant() {
    let p = tmp(
        "sites_new.txt",
        &mq_sites(
            "Potential contaminant",
            &[("P1", "3", "S", "", "", [2.0, 4.0])],
        ),
    );
    let ing = read(&p).unwrap();
    assert!(ing.source.variant.contains("Potential contaminant"));
}

#[test]
fn near_miss_names_the_closest_format_and_missing_columns() {
    // MaxQuant sites table without the probability column
    let text = mq_sites("Contaminant", &[("P1", "3", "S", "", "", [2.0, 4.0])])
        .replace("Phospho (STY) Probabilities", "Something else");
    let p = tmp("near.txt", &text);
    let e = read(&p).unwrap_err().to_string();
    assert!(e.contains("MaxQuant"), "{e}");
    assert!(e.contains("\" Probabilities\""), "{e}");
}

#[test]
fn unknown_format_is_an_error_not_a_guess() {
    let p = tmp("unknown.csv", "a,b,c\n1,2,3\n");
    let e = read(&p).unwrap_err().to_string();
    assert!(e.starts_with("format detection: no known format"), "{e}");
}

#[test]
fn both_contaminant_columns_is_refused() {
    let text = mq_sites("Contaminant", &[("P1", "3", "S", "", "", [2.0, 4.0])])
        .replacen(
            "\tContaminant\n",
            "\tContaminant\tPotential contaminant\n",
            1,
        )
        .replace("\t\t\n", "\t\t\t\n");
    let p = tmp("both.txt", &text);
    assert!(read(&p).is_err());
}

#[test]
fn design_from_names_table_and_errors() {
    let p = tmp(
        "sites_for_design.txt",
        &mq_sites("Contaminant", &[("P1", "3", "S", "", "", [2.0, 4.0])]),
    );
    let ing = read(&p).unwrap();
    let d = design::resolve(&ing.samples, &p, None).unwrap();
    assert_eq!(d.time_unit, "min");
    assert_eq!(d.get("A_60min_1").unwrap().time, 60.0);
    let ds = ingest::to_dataset(&ing, &d, "t", phospho_velocity::data::Warp::Identity).unwrap();
    assert_eq!(ds.observations.len(), 2);

    // replicate-only names → explicit request for a design table
    let names: Vec<String> = ["ES2_1", "ES2_2"].iter().map(|s| s.to_string()).collect();
    let e = design::resolve(&names, &tmp("x.txt", "a\tb\n"), None)
        .unwrap_err()
        .to_string();
    assert!(e.contains("design table") && e.contains("ES2_1"), "{e}");

    let table = tmp(
        "design.csv",
        "sample,condition,replicate,time,time_unit\nES2_1,ES2,1,0,min\nES2_2,ES2,1,15,min\n",
    );
    let d = design::resolve(&names, &table, Some(&table)).unwrap();
    assert_eq!(d.get("ES2_2").unwrap().time, 15.0);
}

#[test]
fn sdrf_design_matches_data_file_stems() {
    let sdrf = tmp(
        "x.sdrf.tsv",
        "source name\tcharacteristics[biological replicate]\tassay name\tcomment[data file]\tfactor value[time]\tfactor value[treatment]\n\
         s1\t1\trun 1\tA_15min_1.raw\t15 minute\tEGF\n\
         s2\t1\trun 2\tA_60min_1.raw\t1 hour\tEGF\n",
    );
    let names: Vec<String> = ["A_15min_1", "A_60min_1"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    let d = design::resolve(&names, &sdrf, Some(&sdrf)).unwrap();
    assert_eq!(d.time_unit, "min");
    assert_eq!(d.get("A_60min_1").unwrap().time, 60.0);
    assert_eq!(d.get("A_15min_1").unwrap().condition, "EGF");
}

proptest! {
    #[test]
    fn canonical_rows_are_sites_times_samples_and_log2(vals in prop::collection::vec((0u32..4, 0.0f64..1e9, 0.0f64..1e9), 1..30)) {
        let rows: Vec<(String, String, [f64; 2], bool)> = vals.iter().enumerate()
            .map(|(i, (kind, a, b))| (format!("P{i}"), (i + 1).to_string(), [a.floor(), b.floor()], *kind == 0)).collect();
        let r: Vec<MqRow<'_>> = rows.iter()
            .map(|(p, pos, v, rev)| (p.as_str(), pos.as_str(), "S", if *rev { "+" } else { "" }, "", *v)).collect();
        let p = tmp("prop.txt", &mq_sites("Contaminant", &r));
        let ing = read(&p).unwrap();
        let kept: Vec<_> = rows.iter().filter(|r| !r.3).collect();
        prop_assert_eq!(ing.rows.len(), kept.len() * 2);
        for (row, src) in ing.rows.chunks(2).zip(kept) {
            for (j, cr) in row.iter().enumerate() {
                if src.2[j] > 0.0 {
                    prop_assert!((cr.value - src.2[j].log2()).abs() < 1e-12);
                } else {
                    prop_assert!(cr.value.is_nan());
                }
                prop_assert_eq!(&cr.site_id, &format!("{}_S{}", src.0, src.1));
            }
        }
    }
}
