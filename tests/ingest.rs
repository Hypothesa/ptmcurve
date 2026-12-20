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
fn design_table_tech_replicate_and_exclusions() {
    let p = tmp(
        "sites_for_exclude.txt",
        &mq_sites("Contaminant", &[("P1", "3", "S", "", "", [2.0, 4.0])]),
    );
    let ing = read(&p).unwrap();
    let table = tmp(
        "design_exclude.csv",
        "sample,condition,replicate,tech_replicate,time,time_unit,exclude\n\
         A_15min_1,A,1,e1,15,min,\n\
         A_60min_1,A,1,e2,,,re-run superseded (Table S2)\n",
    );
    let d = design::resolve(&ing.samples, &p, Some(&table)).unwrap();
    assert_eq!(
        d.get("A_15min_1").unwrap().tech_replicate.as_deref(),
        Some("e1")
    );
    assert!(
        d.notes
            .iter()
            .any(|n| n.contains("A_60min_1") && n.contains("superseded"))
    );
    let ds = ingest::to_dataset(&ing, &d, "t", phospho_velocity::data::Warp::Identity).unwrap();
    assert_eq!(ds.observations.len(), 1);
    assert_eq!(ds.observations[0].tech_replicate.as_deref(), Some("e1"));
    let prov = ingest::input_provenance(&ing, &d);
    assert_eq!(prov["excluded_samples"][0]["sample"], "A_60min_1");
    assert_eq!(
        prov["excluded_samples"][0]["reason"],
        "re-run superseded (Table S2)"
    );
}

#[test]
fn sdrf_design_matches_data_file_stems() {
    let sdrf = tmp(
        "x.sdrf.tsv",
        "source name\tcharacteristics[biological replicate]\tassay name\tcomment[data file]\tfactor value[time]\tfactor value[treatment]\n\
         s1\t1\trun 1\tA_15min_1.raw\t0.25 hour\tEGF\n\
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

#[test]
fn time_units_are_required_single_and_converted_to_minutes() {
    let p = tmp(
        "sites_for_units.txt",
        &mq_sites("Contaminant", &[("P1", "3", "S", "", "", [2.0, 4.0])]),
    );
    let ing = read(&p).unwrap();
    let names = &ing.samples;
    let (a, b) = (&names[0], &names[1]);
    let table = |name: &str, body: &str| tmp(name, body);
    // Hours are converted.
    let t = table(
        "units_h.csv",
        &format!("sample,condition,replicate,time,time_unit\n{a},A,1,0.5,h\n{b},A,1,24,hours\n"),
    );
    let d = design::resolve(names, &p, Some(&t)).unwrap();
    assert_eq!(d.time_unit, "min");
    assert_eq!(d.get(a).unwrap().time, 30.0);
    assert_eq!(d.get(b).unwrap().time, 1440.0);
    assert!(d.notes.iter().any(|n| n.contains("from h to minutes")));
    // Mixed units in one file are an error, not a silent conversion.
    let t = table(
        "units_mixed.csv",
        &format!("sample,condition,replicate,time,time_unit\n{a},A,1,45,min\n{b},A,1,24,h\n"),
    );
    let e = design::resolve(names, &p, Some(&t))
        .unwrap_err()
        .to_string();
    assert!(e.contains("mixed time units"), "{e}");
    // The unit column is required, and a blank or unknown unit is an error.
    let t = table(
        "units_none.csv",
        &format!("sample,condition,replicate,time\n{a},A,1,0\n{b},A,1,10\n"),
    );
    let e = design::resolve(names, &p, Some(&t))
        .unwrap_err()
        .to_string();
    assert!(e.contains("time_unit"), "{e}");
    let t = table(
        "units_blank.csv",
        &format!("sample,condition,replicate,time,time_unit\n{a},A,1,0,min\n{b},A,1,10,\n"),
    );
    let e = design::resolve(names, &p, Some(&t))
        .unwrap_err()
        .to_string();
    assert!(e.contains("time_unit"), "{e}");
    // Months have no fixed length.
    let t = table(
        "units_month.csv",
        &format!("sample,condition,replicate,time,time_unit\n{a},A,1,0,month\n{b},A,1,1,month\n"),
    );
    assert!(design::resolve(names, &p, Some(&t)).is_err());
}

#[test]
fn sdrf_mixed_time_units_are_an_error() {
    let sdrf = tmp(
        "mixed.sdrf.tsv",
        "source name\tcharacteristics[biological replicate]\tassay name\tcomment[data file]\tfactor value[time]\tfactor value[treatment]\n\
         s1\t1\trun 1\tA_15min_1.raw\t15 minute\tEGF\n\
         s2\t1\trun 2\tA_60min_1.raw\t1 hour\tEGF\n",
    );
    let names: Vec<String> = ["A_15min_1", "A_60min_1"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    let e = design::resolve(&names, &sdrf, Some(&sdrf))
        .unwrap_err()
        .to_string();
    assert!(e.contains("mixed time units"), "{e}");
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

// ---- synthetic phospho inputs with real-format headers ----------------------
// Real openly licensed fixtures for these tools contain no phospho; these
// files keep the verified column names and use made-up values.

#[test]
fn diann_site_matrix_synthetic() {
    let p = tmp(
        "report.phosphosites_90.tsv",
        "Protein\tProtein.Names\tGene.Names\tResidue\tSite\tSequence\t/data/run_0min_1.d\t/data/run_30min_1.d\n\
         P12345\tX_HUMAN\tGENEX\tS\t30\tYRPPPLDSIRLPRYV\t0\t34690.2\n",
    );
    let ing = read(&p).unwrap();
    assert_eq!(
        (ing.source.tool, ing.source.file_kind),
        ("DIA-NN", "phosphosites_90/99.tsv")
    );
    assert_eq!(ing.rows[0].site_id, "P12345_S30");
    assert!(ing.rows[0].value.is_nan());
    assert!((ing.rows[1].value - 34690.2f64.log2()).abs() < 1e-12);
    assert!(ing.notes.iter().any(|n| n.contains("0.90")));
}

#[test]
fn diann_main_report_synthetic_sums_precursors() {
    let p = tmp(
        "report.tsv",
        "File.Name\tRun\tProtein.Group\tGenes\tModified.Sequence\tPrecursor.Id\tPrecursor.Normalised\tQ.Value\tPTM.Site.Confidence\n\
         /d/a.raw\ta\tP1;P2\tG1\tAAS(UniMod:21)K\tAAS(UniMod:21)K2\t100\t0.001\t0.9\n\
         /d/a.raw\ta\tP1;P2\tG1\tAAS(UniMod:21)K\tAAS(UniMod:21)K3\t50\t0.002\t0.95\n\
         /d/b.raw\tb\tP1;P2\tG1\tAASK\tAASK2\t10\t0.001\t0\n",
    );
    let ing = read(&p).unwrap();
    assert_eq!(ing.samples, vec!["a", "b"]);
    let a = &ing.rows[0];
    assert_eq!(a.site_id, "P1|AASK|S3");
    assert!((a.value - 150f64.log2()).abs() < 1e-12);
    assert_eq!((a.localization_prob, a.q_value), (Some(0.95), Some(0.001)));
    assert!(ing.rows[1].value.is_nan()); // b: site not seen → explicit missing
    assert_eq!(
        ing.dropped.get("precursor without phospho (UniMod:21)"),
        Some(&1)
    );
}

#[test]
fn pd_peptide_groups_synthetic() {
    let p = tmp(
        "x_PeptideGroups.txt",
        "\"Annotated Sequence\"\t\"Modifications\"\t\"Contaminant\"\t\"Master Protein Accessions\"\t\"Positions in Master Proteins\"\t\"Modifications in Master Proteins\"\t\"q-Value\"\t\"Abundance: F1: Sample\"\t\"Abundance: F2: Sample\"\n\
         \"[K].AAsK.[R]\"\t\"1xPhospho [S3(98.5)]\"\t\"False\"\t\"E9Q0S6\"\t\"E9Q0S6 [1466-1469]\"\t\"E9Q0S6 1xPhospho [S1468(98.5)]\"\t\"0.001\"\t\"1000\"\t\" \"\n\
         \"[K].PEPTIDE.[R]\"\t\"\"\t\"False\"\t\"E9Q0S6\"\t\"E9Q0S6 [10-16]\"\t\"\"\t\"0.001\"\t\"5\"\t\"6\"\n",
    );
    let ing = read(&p).unwrap();
    assert_eq!(ing.source.tool, "Proteome Discoverer");
    assert_eq!(ing.samples, vec!["F1: Sample", "F2: Sample"]);
    assert_eq!(ing.rows[0].site_id, "E9Q0S6_S1468");
    assert_eq!(ing.rows[0].localization_prob, Some(0.985));
    assert!((ing.rows[0].value - 1000f64.log2()).abs() < 1e-12);
    assert!(ing.rows[1].value.is_nan()); // " " = missing
}

#[test]
fn peaks_and_skyline_synthetic() {
    let p = tmp(
        "peptides.csv",
        "Peptide,-10LgP,Accession,PTM,AScore,Area A_0min_1,Area A_10min_1,Decoy\n\
         K.AAS(+79.97)K.R,50,P1:GENE,Phosphorylation (STY),S3:Phosphorylation (STY):1000.00,100,0,False\n\
         K.AAS(+79.97)K.R,50,P1:GENE,Phosphorylation (STY),,1,1,True\n",
    );
    let ing = read(&p).unwrap();
    assert_eq!(ing.source.tool, "PEAKS");
    assert_eq!(ing.rows[0].site_id, "P1|AASK|S3");
    assert_eq!(ing.rows[0].localization_prob, None);
    assert!(ing.rows[1].value.is_nan());
    assert_eq!(ing.dropped.get("decoy (Decoy = True)"), Some(&1));

    let p = tmp(
        "sky.csv",
        "Protein Name,Protein Gene,Peptide Modified Sequence,Replicate Name,Total Area\n\
         sp|P1|X,G,AAS[+80]K,R0,100\nsp|P1|X,G,AAS[+80]K,R1,#N/A\nDecoys,,AAS[+80]K,R0,5\n",
    );
    let ing = read(&p).unwrap();
    assert_eq!((ing.source.tool, ing.samples.len()), ("Skyline", 2));
    assert_eq!(ing.rows[0].site_id, "sp|P1|X|AASK|S3");
    assert!(ing.rows[1].value.is_nan());
    assert_eq!(ing.dropped.get("decoy (protein `Decoys`)"), Some(&1));
}

#[test]
fn maxquant_evidence_synthetic_phospho() {
    let p = tmp(
        "evidence.txt",
        "Sequence\tModified sequence\tPhospho (STY) Probabilities\tPhospho (STY)\tProteins\tLeading razor protein\tRaw file\tExperiment\tCharge\tIntensity\tReverse\tPotential contaminant\n\
         AASK\t_AAS(Phospho (STY))K_\tAAS(0.98)K\t1\tP1\tP1\ta\tA_0min_1\t2\t100\t\t\n\
         AASK\t_AAS(Phospho (STY))K_\tAAS(0.9)K\t1\tP1\tP1\ta\tA_0min_1\t3\t28\t\t\n\
         AASK\t_AASK_\t\t0\tP1\tP1\tb\tA_5min_1\t2\t7\t\t\n",
    );
    let ing = read(&p).unwrap();
    assert_eq!(ing.source.file_kind, "evidence.txt");
    assert_eq!(ing.rows[0].site_id, "P1|AASK|S3");
    assert!((ing.rows[0].value - 128f64.log2()).abs() < 1e-12);
    assert_eq!(ing.rows[0].localization_prob, Some(0.98));
}

#[test]
fn r_mangled_headers_are_a_near_miss_not_a_match() {
    // MSstatsConvert-style rewritten MaxQuant evidence header
    let p = tmp(
        "mq_ev.csv",
        "Sequence,Modified.sequence,Raw.file,Charge,Intensity,Reverse,Potential.contaminant,Leading.razor.protein\nA,_A_,r,2,1,,,P\n",
    );
    let e = read(&p).unwrap_err().to_string();
    assert!(
        e.contains("MaxQuant") && e.contains("Modified sequence"),
        "{e}"
    );
}

#[test]
fn unparseable_quantity_is_an_error() {
    let p = tmp(
        "report.phosphosites_99.tsv",
        "Protein\tProtein.Names\tGene.Names\tResidue\tSite\tSequence\trun1\nP1\tX\tG\tS\t3\tAAA\tabc\n",
    );
    let e = read(&p).unwrap_err().to_string();
    assert!(e.contains("\"abc\""), "{e}");
}
