//! Convert author-processed tables that are not exports of a supported tool
//! into the ptmcurve long table (`site_id, condition, replicate,
//! time, value`). Nothing is filtered, imputed or rescaled beyond what is
//! stated per subcommand; every input row is written.

use std::collections::BTreeMap;
use std::path::PathBuf;

use calamine::{Data, Reader, Xlsx, open_workbook};
use clap::{Parser, Subcommand};

#[derive(Parser)]
struct Args {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// PXD043370 `uphos_CML_TKIs_collapsed.csv` (Oliinyk et al. 2024): wide
    /// matrix of log2 Spectronaut quantities, 96 run columns, then
    /// `UPD_seq, PTM_localization, Protein_group, Gene_group,
    /// PTM_Collapse_key`. Values are already log2 and are copied unchanged;
    /// empty cells are missing. `site_id` = `PTM_Collapse_key`.
    Uphos {
        matrix: PathBuf,
        /// Design table (sample, condition, replicate, time).
        design: PathBuf,
        out: PathBuf,
    },
    /// Turewicz et al. 2025 Source Data sheet of pooled fold changes
    /// (`UniProt ID, Modifications, Modifications in protein, FC_<t>…,
    /// p-value_<t>…`). FC values are linear ratios against t0 and are written
    /// as log2; t0 is added with value 0 (by construction). `site_id` =
    /// `<row>|<UniProt ID>|<Modifications in protein or Modifications>`.
    Turewicz {
        xlsx: PathBuf,
        sheet: String,
        condition: String,
        out: PathBuf,
        /// Write fold changes of exactly 100 or 0.01 (the ratio cap in the
        /// deposited sheet) as missing, and count them.
        #[arg(long)]
        mask_cap: bool,
    },
    /// PXD054441 protein-normalised phospho (benchmark-only): log2 site
    /// intensity − log2 protein MaxLFQ intensity of the same sample, matched
    /// on (condition = cell line + ligand, time, biological replicate,
    /// technical replicate) through the two design tables. Sites whose
    /// protein maps to no group or to several groups are dropped and counted;
    /// a missing protein value makes that value missing. `sigma` is the SD of
    /// the protein log2 value, from the protein's technical-replicate pairs
    /// (pooled over all proteins when it has fewer than 3 pairs).
    Protnorm {
        sites: PathBuf,
        site_design: PathBuf,
        proteome: PathBuf,
        proteome_design: PathBuf,
        out: PathBuf,
        /// JSON log of the matching.
        #[arg(long)]
        log: PathBuf,
        /// Also write the uncorrected log2 site values for exactly the same
        /// sites, samples and missing values (a matched comparison).
        #[arg(long)]
        uncorrected_out: Option<PathBuf>,
    },
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    match Args::parse().cmd {
        Cmd::Uphos {
            matrix,
            design,
            out,
        } => uphos(&matrix, &design, &out),
        Cmd::Turewicz {
            xlsx,
            sheet,
            condition,
            out,
            mask_cap,
        } => turewicz(&xlsx, &sheet, &condition, &out, mask_cap),
        Cmd::Protnorm {
            sites,
            site_design,
            proteome,
            proteome_design,
            out,
            log,
            uncorrected_out,
        } => protnorm(
            &sites,
            &site_design,
            &proteome,
            &proteome_design,
            &out,
            &log,
            uncorrected_out.as_ref(),
        ),
    }
}

fn uphos(
    matrix: &PathBuf,
    design: &PathBuf,
    out: &PathBuf,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut d = csv::Reader::from_path(design)?;
    let hd = d.headers()?.clone();
    let ix = |n: &str| {
        hd.iter()
            .position(|h| h == n)
            .ok_or(format!("design: no {n}"))
    };
    let (cs, cc, cr, ct) = (
        ix("sample")?,
        ix("condition")?,
        ix("replicate")?,
        ix("time")?,
    );
    let mut des: BTreeMap<String, (String, String, String)> = BTreeMap::new();
    for r in d.records() {
        let r = r?;
        des.insert(r[cs].into(), (r[cc].into(), r[cr].into(), r[ct].into()));
    }
    let mut m = csv::Reader::from_path(matrix)?;
    let h = m.headers()?.clone();
    let key = h
        .iter()
        .position(|c| c == "PTM_Collapse_key")
        .ok_or("no PTM_Collapse_key column")?;
    let samples: Vec<(usize, &(String, String, String))> = h
        .iter()
        .enumerate()
        .filter(|(_, c)| {
            !matches!(
                *c,
                "UPD_seq"
                    | "PTM_localization"
                    | "Protein_group"
                    | "Gene_group"
                    | "PTM_Collapse_key"
            )
        })
        .map(|(i, c)| {
            des.get(c)
                .map(|v| (i, v))
                .ok_or(format!("sample {c:?} not in design"))
        })
        .collect::<Result<_, _>>()?;
    let mut w = csv::Writer::from_path(out)?;
    w.write_record(["site_id", "condition", "replicate", "time", "value"])?;
    let (mut n_rows, mut n_missing) = (0usize, 0usize);
    for r in m.records() {
        let r = r?;
        n_rows += 1;
        for (i, (c, rep, t)) in &samples {
            let v = r[*i].trim();
            if v.is_empty() {
                n_missing += 1;
            } else {
                v.parse::<f64>()
                    .map_err(|_| format!("row {n_rows}: value {v:?}"))?;
            }
            w.write_record([&r[key], c, rep, t, if v.is_empty() { "NA" } else { v }])?;
        }
    }
    w.flush()?;
    eprintln!(
        "{n_rows} sites × {} samples, {n_missing} missing",
        samples.len()
    );
    Ok(())
}

fn turewicz(
    xlsx: &PathBuf,
    sheet: &str,
    condition: &str,
    out: &PathBuf,
    mask_cap: bool,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut wb: Xlsx<_> = open_workbook(xlsx)?;
    let range = wb.worksheet_range(sheet)?;
    let mut rows = range.rows();
    let head: Vec<String> = rows
        .next()
        .ok_or("empty sheet")?
        .iter()
        .map(|c| c.to_string())
        .collect();
    let col = |n: &str| {
        head.iter()
            .position(|h| h == n)
            .ok_or(format!("no {n:?} column"))
    };
    let (cu, cm, cmp) = (
        col("UniProt ID")?,
        col("Modifications")?,
        col("Modifications in protein")?,
    );
    let fc: Vec<(usize, String)> = head
        .iter()
        .enumerate()
        .filter_map(|(i, h)| h.strip_prefix("FC_").map(|t| (i, t.to_string())))
        .collect();
    for (_, t) in &fc {
        t.parse::<f64>()
            .map_err(|_| format!("FC column time {t:?}"))?;
    }
    let mut w = csv::Writer::from_path(out)?;
    w.write_record(["site_id", "condition", "replicate", "time", "value"])?;
    let (mut n, mut missing, mut capped) = (0usize, 0usize, 0usize);
    for (k, r) in rows.enumerate() {
        let text = |c: usize| r[c].to_string();
        let modp = text(cmp);
        let site = format!(
            "{}|{}|{}",
            k + 2,
            text(cu),
            if modp.is_empty() || modp == "NA" {
                text(cm)
            } else {
                modp
            }
        );
        n += 1;
        w.write_record([site.as_str(), condition, "pooled", "0", "0"])?;
        for (i, t) in &fc {
            let v = match &r[*i] {
                Data::Float(x) => Some(*x),
                Data::Int(x) => Some(*x as f64),
                Data::String(s) if s == "NA" || s.is_empty() => None,
                Data::Empty => None,
                other => return Err(format!("row {}: FC cell {other:?}", k + 2).into()),
            };
            let val = match v {
                Some(x) if mask_cap && (x == 100.0 || x == 0.01) => {
                    capped += 1;
                    "NA".into()
                }
                Some(x) if x > 0.0 => x.log2().to_string(),
                Some(_) => {
                    return Err(format!("row {}: non-positive fold change", k + 2).into());
                }
                None => {
                    missing += 1;
                    "NA".into()
                }
            };
            w.write_record([site.as_str(), condition, "pooled", t, &val])?;
        }
    }
    w.flush()?;
    eprintln!(
        "{n} rows × {} FC columns, {missing} missing, {capped} capped values written as missing; t0 = 0 added",
        fc.len()
    );
    Ok(())
}

/// (condition, time, replicate, tech_replicate) of one sample.
type SampleKey = (String, String, String, String);

/// [`SampleKey`] per sample; excluded samples are left out.
fn design_keys(path: &PathBuf) -> Result<BTreeMap<String, SampleKey>, Box<dyn std::error::Error>> {
    let mut d = csv::Reader::from_path(path)?;
    let h = d.headers()?.clone();
    let ix = |n: &str| {
        h.iter()
            .position(|c| c == n)
            .ok_or(format!("{}: no {n}", path.display()))
    };
    let (cs, cc, cr, ctr, ct, cu, cx) = (
        ix("sample")?,
        ix("condition")?,
        ix("replicate")?,
        ix("tech_replicate")?,
        ix("time")?,
        ix("time_unit")?,
        ix("exclude")?,
    );
    let mut out = BTreeMap::new();
    for r in d.records() {
        let r = r?;
        if !r[cx].is_empty() {
            continue;
        }
        if &r[cu] != "min" {
            return Err(format!("{}: expected time_unit min", path.display()).into());
        }
        out.insert(
            r[cs].to_string(),
            (
                r[cc].to_string(),
                r[ct].to_string(),
                r[cr].to_string(),
                r[ctr].to_string(),
            ),
        );
    }
    Ok(out)
}

fn protnorm(
    sites: &PathBuf,
    site_design: &PathBuf,
    proteome: &PathBuf,
    proteome_design: &PathBuf,
    out: &PathBuf,
    log: &PathBuf,
    uncorrected_out: Option<&PathBuf>,
) -> Result<(), Box<dyn std::error::Error>> {
    let ing = ptmcurve::ingest::read(sites)?;
    let sd = design_keys(site_design)?;
    let pd = design_keys(proteome_design)?;
    // sample key → proteome sample
    let by_key: BTreeMap<_, _> = pd.iter().map(|(s, k)| (k.clone(), s.clone())).collect();
    let site_to_prot: BTreeMap<&String, Option<&String>> =
        sd.iter().map(|(s, k)| (s, by_key.get(k))).collect();
    let n_site_samples_unmatched = site_to_prot.values().filter(|v| v.is_none()).count();

    // Proteome: accession → group rows; group row → sample → log2 MaxLFQ.
    let mut r = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(proteome)?;
    let h = r.headers()?.clone();
    let ix = |n: &str| {
        h.iter()
            .position(|c| c == n)
            .ok_or(format!("proteome: no {n:?}"))
    };
    let (cpid, cind) = (ix("Protein ID")?, ix("Indistinguishable Proteins")?);
    let lfq: BTreeMap<String, usize> = pd
        .keys()
        .map(|s| Ok((s.clone(), ix(&format!("{s} MaxLFQ Intensity"))?)))
        .collect::<Result<_, String>>()?;
    let mut acc_groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    let mut groups: Vec<BTreeMap<String, f64>> = Vec::new();
    for rec in r.records() {
        let rec = rec?;
        let g = groups.len();
        let mut accs = vec![rec[cpid].to_string()];
        for p in rec[cind].split([',', ';']) {
            let p = p.trim();
            if p.is_empty() {
                continue;
            }
            // `sp|P12345|NAME` or a bare accession
            accs.push(p.split('|').nth(1).unwrap_or(p).to_string());
        }
        accs.sort();
        accs.dedup();
        for a in accs {
            acc_groups.entry(a).or_default().push(g);
        }
        let mut vals = BTreeMap::new();
        for (s, &c) in &lfq {
            let v: f64 = rec[c]
                .trim()
                .parse()
                .map_err(|_| format!("proteome value {:?}", &rec[c]))?;
            if v > 0.0 {
                vals.insert(s.clone(), v.log2());
            }
        }
        groups.push(vals);
    }
    // Protein log2 SD from technical-replicate pairs.
    let mut pair: BTreeMap<(String, String, String), Vec<&String>> = BTreeMap::new();
    for (s, (c, t, b, _)) in &pd {
        pair.entry((c.clone(), t.clone(), b.clone()))
            .or_default()
            .push(s);
    }
    let mut pooled = (0.0, 0usize);
    let per_group: Vec<(f64, usize)> = groups
        .iter()
        .map(|vals| {
            let (mut ss, mut n) = (0.0, 0usize);
            for ps in pair.values().filter(|p| p.len() == 2) {
                if let (Some(a), Some(b)) = (vals.get(ps[0]), vals.get(ps[1])) {
                    ss += (a - b).powi(2) / 2.0;
                    n += 1;
                }
            }
            pooled.0 += ss;
            pooled.1 += n;
            (ss, n)
        })
        .collect();
    let pooled_var = pooled.0 / pooled.1 as f64;
    let n_groups_pooled_sd = per_group.iter().filter(|g| g.1 < 3).count();
    let group_sd: Vec<f64> = per_group
        .iter()
        .map(|&(ss, n)| {
            if n >= 3 {
                (ss / n as f64).sqrt()
            } else {
                pooled_var.sqrt()
            }
        })
        .collect();

    let mut w = csv::Writer::from_path(out)?;
    w.write_record([
        "site_id",
        "condition",
        "replicate",
        "tech_replicate",
        "time",
        "value",
        "sigma",
    ])?;
    let mut wu = match uncorrected_out {
        Some(p) => {
            let mut w = csv::Writer::from_path(p)?;
            w.write_record([
                "site_id",
                "condition",
                "replicate",
                "tech_replicate",
                "time",
                "value",
            ])?;
            Some(w)
        }
        None => None,
    };
    let mut drop: BTreeMap<&str, std::collections::BTreeSet<&str>> = BTreeMap::new();
    let (mut n_values, mut n_missing_site, mut n_missing_protein) = (0usize, 0usize, 0usize);
    let mut kept = std::collections::BTreeSet::new();
    for row in &ing.rows {
        let Some((c, t, b, tr)) = sd.get(&row.sample) else {
            continue; // excluded sample
        };
        let g = match acc_groups.get(&row.protein).map(Vec::as_slice) {
            None | Some([]) => {
                drop.entry("protein not in the proteome table")
                    .or_default()
                    .insert(&row.site_id);
                continue;
            }
            Some([g]) => *g,
            Some(_) => {
                drop.entry("protein in several protein groups (ambiguous)")
                    .or_default()
                    .insert(&row.site_id);
                continue;
            }
        };
        kept.insert(&row.site_id);
        let prot = site_to_prot[&row.sample].and_then(|ps| groups[g].get(ps));
        let uncorrected = match (row.value.is_finite(), prot) {
            (true, Some(_)) => row.value.to_string(),
            _ => "NA".to_string(),
        };
        if let Some(wu) = wu.as_mut() {
            wu.write_record([row.site_id.as_str(), c, b, tr, t, &uncorrected])?;
        }
        let (val, sig) = match (row.value.is_finite(), prot) {
            (false, _) => {
                n_missing_site += 1;
                ("NA".to_string(), String::new())
            }
            (true, None) => {
                n_missing_protein += 1;
                ("NA".to_string(), String::new())
            }
            (true, Some(p)) => ((row.value - p).to_string(), group_sd[g].to_string()),
        };
        n_values += 1;
        w.write_record([row.site_id.as_str(), c, b, tr, t, &val, &sig])?;
    }
    w.flush()?;
    if let Some(mut wu) = wu {
        wu.flush()?;
    }
    let report = serde_json::json!({
        "sites_in": ing.n_sites,
        "sites_kept": kept.len(),
        "sites_dropped": drop.iter().map(|(k, v)| (k.to_string(), v.len())).collect::<BTreeMap<_, _>>(),
        "values_written": n_values,
        "values_missing_site": n_missing_site,
        "values_missing_protein": n_missing_protein,
        "site_samples_without_proteome_partner": n_site_samples_unmatched,
        "protein_groups": groups.len(),
        "protein_groups_with_pooled_sd": n_groups_pooled_sd,
        "pooled_protein_sd": pooled_var.sqrt(),
        "tech_pairs_used": pooled.1,
    });
    eprintln!("{}", serde_json::to_string_pretty(&report)?);
    std::fs::write(log, serde_json::to_string_pretty(&report)?)?;
    Ok(())
}
