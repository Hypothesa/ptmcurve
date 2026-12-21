//! Helpers shared by the normalisers: strict cell parsing, long → site × sample
//! grids, and phospho-site extraction from modified peptide strings.

use std::collections::{BTreeMap, HashMap};

use super::CanonicalRow;
use crate::error::{Error, Result};

/// Parse a linear quantity and return its log2.
///
/// * empty and the usual missing tokens (`NA`, `NaN`, `null`, `#N/A`, …) and
///   `extra_missing` (tool-specific, e.g. Spectronaut `Filtered`) → `None`;
/// * `0` → `None` (all supported tools write 0 for "not quantified");
/// * anything else that is not a finite non-negative number is an **error**:
///   a cell is never dropped silently.
pub(crate) fn log2_linear(cell: &str, extra_missing: &[&str], ctx: &str) -> Result<Option<f64>> {
    Ok(linear(cell, extra_missing, ctx)?.map(f64::log2))
}

/// As [`log2_linear`] but returns the linear value (for summing before log2).
pub(crate) fn linear(cell: &str, extra_missing: &[&str], ctx: &str) -> Result<Option<f64>> {
    let s = cell.trim();
    if is_missing(s) || extra_missing.contains(&s) {
        return Ok(None);
    }
    match s.parse::<f64>() {
        // 0 = "not quantified"
        Ok(v) if v.is_finite() && v >= 0.0 => Ok((v > 0.0).then_some(v)),
        _ => Err(Error::InvalidInput(format!(
            "{ctx}: cannot read quantity {s:?} (expected a non-negative number or a missing-value marker)"
        ))),
    }
}

/// Parse an optional numeric cell (probability, q-value); unreadable text is an error.
pub(crate) fn opt_num(cell: &str, ctx: &str) -> Result<Option<f64>> {
    let s = cell.trim();
    if is_missing(s) {
        return Ok(None);
    }
    s.parse::<f64>()
        .map(Some)
        .map_err(|_| Error::InvalidInput(format!("{ctx}: cannot read number {s:?}")))
}

fn is_missing(s: &str) -> bool {
    matches!(
        s,
        "" | "NA" | "na" | "NaN" | "nan" | "null" | "NULL" | "#N/A" | "N/A"
    )
}

/// Site metadata for [`LongGrid`].
#[derive(Debug, Clone)]
pub(crate) struct SiteMeta {
    pub protein: String,
    pub gene: Option<String>,
    pub residue: Option<char>,
    pub position: Option<u32>,
    /// See [`CanonicalRow::protein_group`].
    pub group: Option<String>,
}

/// `Some(all)` when `text` names more than one protein (`;`-separated).
pub(crate) fn protein_group(text: &str) -> Option<String> {
    (text.split(';').filter(|p| !p.trim().is_empty()).count() > 1).then(|| text.to_string())
}

#[derive(Debug, Default, Clone, Copy)]
struct Cell {
    /// Sum of linear quantities (NaN while none seen).
    sum: f64,
    n: usize,
    loc: Option<f64>,
    q: Option<f64>,
}

/// How several input rows for one (site, sample) combine.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Combine {
    /// Sum linear quantities (several precursors / charge states of one site).
    Sum,
    /// The tool reports one value per site and sample: a second one is an error.
    Unique,
}

/// Accumulates long-format input into a complete site × sample grid.
///
/// Missing combinations are written as explicit missing values, so every
/// site has one row per sample in the output.
pub(crate) struct LongGrid {
    combine: Combine,
    sites: BTreeMap<String, SiteMeta>,
    cells: HashMap<(String, String), Cell>,
    samples: Vec<String>,
    /// Number of input rows summed into an existing cell.
    pub n_combined: usize,
}

impl LongGrid {
    pub fn new(combine: Combine) -> Self {
        Self {
            combine,
            sites: BTreeMap::new(),
            cells: HashMap::new(),
            samples: Vec::new(),
            n_combined: 0,
        }
    }

    /// Register a sample even if it ends up with no values.
    pub fn sample(&mut self, s: &str) {
        if !self.samples.iter().any(|x| x == s) {
            self.samples.push(s.to_string());
        }
    }

    /// Add one observation. `linear` is the **linear** quantity (`None` = missing).
    pub fn add(
        &mut self,
        site_id: &str,
        meta: &SiteMeta,
        sample: &str,
        linear: Option<f64>,
        loc: Option<f64>,
        q: Option<f64>,
    ) -> Result<()> {
        self.sample(sample);
        let site = self
            .sites
            .entry(site_id.to_string())
            .or_insert_with(|| meta.clone());
        // a group reported on any row of the site counts
        site.group = site.group.take().or_else(|| meta.group.clone());
        let key = (site_id.to_string(), sample.to_string());
        let existed = self.cells.contains_key(&key);
        if existed && self.combine == Combine::Unique {
            return Err(Error::InvalidInput(format!(
                "two rows for site {site_id:?} in sample {sample:?}; this report should have one"
            )));
        }
        if existed {
            self.n_combined += 1;
        }
        let c = self.cells.entry(key).or_insert(Cell {
            sum: f64::NAN,
            ..Default::default()
        });
        if let Some(v) = linear {
            c.sum = if c.sum.is_nan() { v } else { c.sum + v };
            c.n += 1;
        }
        if let Some(p) = loc {
            c.loc = Some(c.loc.map_or(p, |o| o.max(p)));
        }
        if let Some(v) = q {
            c.q = Some(c.q.map_or(v, |o| o.min(v)));
        }
        Ok(())
    }

    /// Whether no site was added.
    pub fn is_empty(&self) -> bool {
        self.sites.is_empty()
    }

    /// Emit canonical rows (log2 of the summed linear quantity).
    pub fn finish(self) -> (Vec<CanonicalRow>, Vec<String>) {
        let mut rows = Vec::with_capacity(self.sites.len() * self.samples.len());
        for (site, m) in &self.sites {
            for s in &self.samples {
                let c = self.cells.get(&(site.clone(), s.clone()));
                rows.push(CanonicalRow {
                    site_id: site.clone(),
                    protein: m.protein.clone(),
                    gene: m.gene.clone(),
                    residue: m.residue,
                    position: m.position,
                    sample: s.clone(),
                    value: c.map_or(f64::NAN, |c| if c.n == 0 { f64::NAN } else { c.sum.log2() }),
                    sigma: None,
                    localization_prob: c.and_then(|c| c.loc),
                    q_value: c.and_then(|c| c.q),
                    protein_group: m.group.clone(),
                });
            }
        }
        (rows, self.samples)
    }
}

/// A phospho residue within a peptide: 1-based position, residue letter.
pub(crate) type PepSite = (usize, char);

/// Sites marked by a modification tag right after the residue, e.g.
/// DIA-NN `AS(UniMod:21)K`, PEAKS `AS(+79.97)K`, Skyline `AS[+80]K`,
/// FragPipe `AS[79.9663]K`. `is_phospho` decides on the tag text (without
/// brackets). Returns the plain sequence and the phospho sites.
pub(crate) fn tagged_sites(
    modseq: &str,
    is_phospho: impl Fn(&str) -> bool,
) -> (String, Vec<PepSite>) {
    let mut plain = String::new();
    let mut sites = Vec::new();
    let mut it = modseq.chars().peekable();
    while let Some(c) = it.next() {
        match c {
            '(' | '[' | '{' => {
                let close = match c {
                    '(' => ')',
                    '[' => ']',
                    _ => '}',
                };
                let mut depth = 1;
                let mut tag = String::new();
                for d in it.by_ref() {
                    if d == c {
                        depth += 1;
                    } else if d == close {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                    tag.push(d);
                }
                if is_phospho(&tag) && !plain.is_empty() {
                    sites.push((plain.len(), plain.chars().last().unwrap()));
                }
            }
            c if c.is_ascii_uppercase() => plain.push(c),
            _ => {} // `_` flanks, `.`, charge digits, n/c-terminal markers
        }
    }
    (plain, sites)
}

/// Peptide-level site id for exports without protein positions:
/// `<protein>|<plain peptide>|<residue><position in peptide>`.
pub(crate) fn peptide_site_id(protein: &str, plain: &str, s: PepSite) -> String {
    format!("{protein}|{plain}|{}{}", s.1, s.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tagged_site_parsing() {
        let unimod = |t: &str| t == "UniMod:21";
        assert_eq!(
            tagged_sites("AAS(UniMod:21)PEPT(UniMod:21)K", unimod),
            ("AASPEPTK".to_string(), vec![(3, 'S'), (7, 'T')])
        );
        assert_eq!(
            tagged_sites("_(UniMod:1)M(UniMod:35)AS(UniMod:21)K_", unimod),
            ("MASK".to_string(), vec![(3, 'S')])
        );
        assert_eq!(tagged_sites("PEPTIDE", unimod).1, vec![]);
        assert_eq!(tagged_sites("AS[+80]K", |t| t == "+80").1, vec![(2, 'S')]);
    }

    #[test]
    fn strict_quantities() {
        assert_eq!(log2_linear("1024", &[], "t").unwrap(), Some(10.0));
        assert_eq!(log2_linear("0", &[], "t").unwrap(), None);
        assert_eq!(log2_linear("Filtered", &["Filtered"], "t").unwrap(), None);
        assert_eq!(
            log2_linear("3.58E8", &[], "t").unwrap(),
            Some(3.58e8f64.log2())
        );
        assert!(log2_linear("Filtered", &[], "t").is_err());
        assert!(log2_linear("-5", &[], "t").is_err());
    }
}
