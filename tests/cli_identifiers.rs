//! Bundle format 3 through the command line: identifiers, entity kinds, the
//! id map, strict long tables. All data here is invented.

#![cfg(feature = "cli")]

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::{Value, json};

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("ptmcurve-ids-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Run `smooth`; `Err` holds stderr.
fn smooth(input: &Path, out: &Path, extra: &[&str]) -> Result<(), String> {
    let o = Command::new(env!("CARGO_BIN_EXE_ptmcurve"))
        .args(["smooth", "-q", "--no-plot", "--input"])
        .arg(input)
        .arg("--out")
        .arg(out)
        .args(extra)
        .output()
        .unwrap();
    match o.status.success() {
        true => Ok(()),
        false => Err(String::from_utf8_lossy(&o.stderr).into_owned()),
    }
}

/// Rows of a bundle table as column → field.
fn table(dir: &Path, name: &str) -> Vec<std::collections::HashMap<String, String>> {
    let mut r = csv::Reader::from_path(dir.join(name)).unwrap();
    let h: Vec<String> = r.headers().unwrap().iter().map(str::to_string).collect();
    r.records()
        .map(|rec| {
            h.iter()
                .cloned()
                .zip(rec.unwrap().iter().map(str::to_string))
                .collect()
        })
        .collect()
}

fn metadata(dir: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(dir.join("metadata.json")).unwrap()).unwrap()
}

fn chronosptm() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/chronosptm_long.csv")
}

#[test]
fn a_chronosptm_shaped_table_needs_no_flags() {
    let d = tmp("chronos");
    // value type and time unit come from the columns
    smooth(
        &chronosptm(),
        &d,
        &["--extrapolate", "--grid", "0,60,240,480"],
    )
    .unwrap();
    let m = metadata(&d);
    assert_eq!(m["entity_kind"], "ptm_site");
    // the table is in hours; a bundle is in minutes
    assert_eq!(m["dataset"]["time_unit"], "min");
    assert_eq!(m["input"]["source"]["time_unit"], "h");
    assert_eq!(m["dataset"]["value_type"], "log2_fc");
    assert_eq!(m["ref_time"], Value::Null);
    assert_eq!(m["identifiers"]["n_with_ptm_id"], 1);
    assert_eq!(
        m["identifiers"]["unresolved"],
        json!({ "protein_group": 1 })
    );

    let obs = table(&d, "observations.csv");
    assert_eq!(obs.len(), 12, "no row is dropped");
    let imputed: Vec<_> = obs.iter().filter(|r| r["used"] == "false").collect();
    assert_eq!(imputed.len(), 2);
    assert!(
        imputed
            .iter()
            .all(|r| r["value"].is_empty() && r["noise_sd"].is_empty())
    );
    for r in &obs {
        match r["site_id"].as_str() {
            "siteB" => assert_eq!((r["ptm_id"].as_str(), r["protein"].as_str()), ("", "")),
            id => assert_eq!(
                (r["ptm_id"].as_str(), r["protein"].as_str()),
                (id, "P04637")
            ),
        }
    }
    // noise_sd is the fitted noise plus the replicate components; no sigma here
    let sd: f64 = obs[0]["noise_sd"].parse().unwrap();
    let fitted = m["hyper"]["noise_var"].as_f64().unwrap();
    assert!(sd * sd >= fitted * (1.0 - 1e-12), "{sd} vs {fitted}");

    for r in table(&d, "curves.csv") {
        assert_eq!(r["extrapolated"] == "true", r["time"] == "480.0", "{r:?}");
    }
}

#[test]
fn noise_sd_adds_a_given_sigma_to_the_fitted_noise() {
    let d = tmp("sigma");
    let input = d.join("in.csv");
    let mut t = String::from("site_id,condition,replicate,time,value,sigma\n");
    for (i, v) in [0.0, 0.7, 1.1, 0.6].iter().enumerate() {
        t += &format!("a,c,r1,{i},{v},0.3\n");
    }
    std::fs::write(&input, t).unwrap();
    let out = d.join("b");
    let flags = [
        "--value-type",
        "log2-fc",
        "--time-unit",
        "h",
        "--ref-time",
        "0",
    ];
    smooth(&input, &out, &flags).unwrap();
    let m = metadata(&out);
    assert_eq!(m["ref_time"], 0.0);
    let fitted = m["hyper"]["noise_var"].as_f64().unwrap();
    for r in table(&out, "observations.csv") {
        let sd: f64 = r["noise_sd"].parse().unwrap();
        assert!((sd - (fitted + 0.09).sqrt()).abs() < 1e-12, "{sd}");
    }
}

#[test]
fn protein_and_transcript_runs_have_no_ptm_id() {
    let d = tmp("entity");
    let input = d.join("in.csv");
    let mut t = String::from("site_id,condition,replicate,time,value\n");
    for id in ["P04637-2", "ENSG0001"] {
        for (i, v) in [0.0, 0.5, 0.9].iter().enumerate() {
            t += &format!("{id},c,r1,{i},{v}\n");
        }
    }
    std::fs::write(&input, t).unwrap();
    let base = ["--value-type", "log2-fc", "--time-unit", "h"];
    for (kind, n_unresolved) in [("protein", 1), ("transcript", 0)] {
        let out = d.join(kind);
        smooth(
            &input,
            &out,
            &[&base[..], &["--entity-kind", kind]].concat(),
        )
        .unwrap();
        let m = metadata(&out);
        assert_eq!(m["entity_kind"], kind);
        assert_eq!(m["identifiers"]["n_with_ptm_id"], 0);
        let u = m["identifiers"]["unresolved"].as_object().unwrap();
        assert_eq!(
            u.values().filter_map(Value::as_u64).sum::<u64>(),
            n_unresolved
        );
        for r in table(&out, "series.csv") {
            assert!(r["ptm_id"].is_empty());
            let want = match (kind, r["site_id"].as_str()) {
                ("protein", "P04637-2") => "P04637", // an isoform is its protein
                _ => "",
            };
            assert_eq!(r["protein"], want);
        }
    }
}

#[test]
fn an_id_map_resolves_and_is_strict() {
    let d = tmp("idmap");
    let input = d.join("in.csv");
    let mut t = String::from("site_id,condition,replicate,time,value\n");
    for id in ["one", "two", "three"] {
        for (i, v) in [0.0, 0.5, 0.9].iter().enumerate() {
            t += &format!("{id},c,r1,{i},{v}\n");
        }
    }
    std::fs::write(&input, t).unwrap();
    let map = d.join("map.tsv");
    std::fs::write(
        &map,
        "site_id\tptm_id\tgene\treason\none\tP04637-S-15-phospho\tGENEA\t\ntwo\t\t\tambiguous\n",
    )
    .unwrap();
    let flags = ["--value-type", "log2-fc", "--time-unit", "h", "--id-map"];
    let run = |map: &Path, out: &str| {
        smooth(
            &input,
            &d.join(out),
            &[&flags[..], &[map.to_str().unwrap()]].concat(),
        )
    };
    run(&map, "b").unwrap();
    let m = metadata(&d.join("b"));
    assert_eq!(m["identifiers"]["n_with_ptm_id"], 1);
    assert_eq!(
        m["identifiers"]["unresolved"],
        json!({ "id_map": 1, "no_information": 1 })
    );
    assert_eq!(m["identifiers"]["id_map"]["file"], "map.tsv");
    let one = table(&d.join("b"), "series.csv")
        .into_iter()
        .find(|r| r["site_id"] == "one")
        .unwrap();
    assert_eq!(
        (one["protein"].as_str(), one["position"].as_str()),
        ("P04637", "15")
    );

    for (bad, why) in [
        ("site_id\tptm_id\tscore\none\t\t1\n", "unknown column"),
        ("site_id\tptm_id\nfour\t\n", "not in the data"),
        (
            "site_id\tptm_id\none\tTP53-S-15-phospho\n",
            "not a canonical ptm_id",
        ),
        (
            "site_id\tptm_id\tposition\none\tP04637-S-15-phospho\t16\n",
            "disagree",
        ),
    ] {
        std::fs::write(&map, bad).unwrap();
        let e = run(&map, "bad").unwrap_err();
        assert!(e.contains(why), "{why}: {e}");
    }
}

#[test]
fn a_long_table_is_strict() {
    let d = tmp("strict");
    let input = d.join("in.csv");
    let head = "site_id,condition,replicate,time,value";
    let flags = ["--value-type", "log2-fc", "--time-unit", "h"];
    for (table, why) in [
        (format!("{head},x1\na,c,r,0,1,2\n"), "unknown column"),
        (
            format!("{head},imputed\na,c,r,0,1,true\n"),
            "sent as missing",
        ),
        (
            format!("{head},time_unit\na,c,r,0,1,min\n"),
            "differs from the declared",
        ),
        (
            format!("{head},value_type\na,c,r,0,1,linear_fc\n"),
            "differs from the declared",
        ),
    ] {
        std::fs::write(&input, table).unwrap();
        let e = smooth(&input, &d.join("b"), &flags).unwrap_err();
        assert!(e.contains(why), "{why}: {e}");
    }
    // an undeclared or unknown value type is refused
    std::fs::write(&input, format!("{head}\na,c,r,0,1\n")).unwrap();
    assert!(smooth(&input, &d.join("b"), &["--time-unit", "h"]).is_err());
    std::fs::write(&input, format!("{head},value_type\na,c,r,0,1,linear_fc\n")).unwrap();
    let e = smooth(&input, &d.join("b"), &["--time-unit", "h"]).unwrap_err();
    assert!(e.contains("unknown value_type"), "{e}");
}

#[test]
fn a_protein_group_from_a_reader_gets_no_ptm_id() {
    use ptmcurve::identifiers::{EntityKind, Identifiers, Unresolved};
    use ptmcurve::ingest;

    // a real Spectronaut report, with one protein rewritten to a group
    let real = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/real/spectronaut/Report_test.tsv");
    let text = std::fs::read_to_string(&real).unwrap();
    let col = text
        .lines()
        .next()
        .unwrap()
        .split('\t')
        .position(|h| h == "PTM.ProteinId")
        .unwrap();
    let target = text.lines().nth(1).unwrap().split('\t').nth(col).unwrap();
    let edited: String = text
        .lines()
        .map(|l| {
            let mut c: Vec<String> = l.split('\t').map(str::to_string).collect();
            if c[col] == target {
                c[col] = format!("{target};P04637");
            }
            c.join("\t") + "\n"
        })
        .collect();
    let d = tmp("group");
    let path = d.join("Report_test.tsv");
    std::fs::write(&path, edited).unwrap();

    let ids = |p: &Path| {
        let ing = ingest::read(p).unwrap();
        let ids = Identifiers::from_ingested(&ing, EntityKind::PtmSite, 0.75).unwrap();
        (ing, ids)
    };
    let (before, _) = ids(&real);
    let (after, grouped) = ids(&path);
    let names = |i: &ingest::Ingested| {
        i.rows
            .iter()
            .map(|r| r.site_id.clone())
            .collect::<std::collections::BTreeSet<_>>()
    };
    assert_eq!(names(&before), names(&after), "site_id is unchanged");
    let mut n = 0;
    for r in after.rows.iter().filter(|r| r.protein == target) {
        let id = grouped.identity(&r.site_id);
        assert_eq!(id.unresolved, Some(Unresolved::ProteinGroup));
        assert_eq!((id.ptm_id, id.protein, id.gene), (None, None, None));
        n += 1;
    }
    assert!(n > 0);
}

/// `ptmweave/in.csv` is invented; `idmap.csv` is what ptmweave 0.2.1 wrote for
/// `entities.csv` with `ptmweave map --key site_id --mapping map.tsv --offline`.
#[test]
fn ptmweave_map_output_is_an_id_map() {
    let f = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ptmweave");
    let d = tmp("ptmweave");
    let o = Command::new(env!("CARGO_BIN_EXE_ptmcurve"))
        .args(["entities", "-q", "--input"])
        .arg(f.join("in.csv"))
        .arg("--out")
        .arg(d.join("entities.csv"))
        .status()
        .unwrap();
    assert!(o.success());
    assert_eq!(
        std::fs::read_to_string(d.join("entities.csv")).unwrap(),
        std::fs::read_to_string(f.join("entities.csv")).unwrap()
    );

    let flags = ["--value-type", "log2-fc", "--time-unit", "h", "--id-map"];
    let run = |map: &Path| {
        let extra = [&flags[..], &[map.to_str().unwrap()]].concat();
        smooth(&f.join("in.csv"), &d.join("b"), &extra)
    };
    run(&f.join("idmap.csv")).unwrap();
    let ids: std::collections::BTreeMap<String, String> = table(&d.join("b"), "series.csv")
        .into_iter()
        .map(|r| (r["site_id"].clone(), r["ptm_id"].clone()))
        .collect();
    let resolved: Vec<(&str, &str)> = ids
        .iter()
        .filter(|(_, id)| !id.is_empty())
        .map(|(s, id)| (s.as_str(), id.as_str()))
        .collect();
    assert_eq!(
        resolved,
        [
            ("entry", "P04637-S-20-phospho"),
            ("gene", "Q99999-T-3-phospho"),
            ("ok", "P04637-S-15-phospho"),
            ("sp", "P04637-S-46-phospho"),
        ]
    );
    let m = metadata(&d.join("b"));
    // ptmweave gave `lowloc` an id and knows nothing of the group: both stay out
    assert_eq!(
        m["identifiers"]["unresolved"],
        json!({
            "protein_group": 1, "isoform": 1, "ambiguous_localisation": 1,
            "no_information": 1, "ambiguous_gene": 1, "residue_mismatch": 1
        })
    );
    assert_eq!(m["identifiers"]["n_resolved_without_localization_prob"], 4);

    // rows are joined on site_id, so their order does not matter
    let text = std::fs::read_to_string(f.join("idmap.csv")).unwrap();
    let (head, rows) = text.split_once('\n').unwrap();
    let rows: Vec<&str> = rows.lines().collect();
    let table_of = |rows: &[&str]| format!("{head}\n{}\n", rows.join("\n"));
    let map = d.join("other.csv");
    let reversed: Vec<&str> = rows.iter().rev().copied().collect();
    std::fs::write(&map, table_of(&reversed)).unwrap();
    run(&map).unwrap();
    let again = metadata(&d.join("b"));
    assert_eq!(
        again["identifiers"]["unresolved"],
        m["identifiers"]["unresolved"]
    );

    // a table made for other data is refused
    for (bad, why) in [
        (text.replace("P53_HUMAN S20", "P53_HUMAN S21"), "expected"),
        (table_of(&rows[1..]), "sites are missing"),
        (
            table_of(&[rows.as_slice(), &rows[..1]].concat()),
            "appears twice",
        ),
        (text.replacen("\nentry,", "\nother,", 1), "not in the data"),
        // without `--key`, the table has no site_id column
        (
            text.lines()
                .map(|l| format!("{}\n", l.split_once(',').unwrap().1))
                .collect(),
            "--key site_id",
        ),
    ] {
        std::fs::write(&map, bad).unwrap();
        let e = run(&map).unwrap_err();
        assert!(e.contains(why), "{why}: {e}");
    }
}
