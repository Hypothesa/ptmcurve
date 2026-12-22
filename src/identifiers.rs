//! Canonical identifiers, without network access.
//!
//! `site_id` stays the tool's own key. Beside it, a bundle carries `ptm_id`
//! (ptmweave's canonical id `UNIPROTACC-RES-POS-PTM`, e.g.
//! `P04637-S-15-phospho`), `protein` (UniProt accession), `gene`,
//! `residue`, `position` and `ptm`.
//!
//! Sources, in order of precedence: the `--id-map` table, then identifier
//! columns of a long table, then what an ingestion reader parsed. Nothing is
//! guessed: what cannot be resolved is left empty and counted by
//! [`Unresolved`] reason. Accessions are checked for their **form** only
//! (there is no sequence database here), so a residue that does not match the
//! protein's sequence is not detected; an id map made with ptmweave's
//! resolver does check that.
//!
//! The rules (PTM spellings, sites on isoforms not resolved) are ptmweave's
//! (`docs/identifiers.md` there), with one difference: `ACC-1` is an isoform
//! here, not the canonical sequence.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};
use crate::ingest::{Ingested, RawTable, read_raw, sha256_file};

/// Default lowest localisation probability for a `ptm_id` (class I sites).
pub const DEFAULT_MIN_LOCALIZATION: f64 = 0.75;

/// What `site_id` names in a dataset.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EntityKind {
    /// A modification site (the default).
    #[default]
    PtmSite,
    /// A protein.
    Protein,
    /// A transcript (mRNA) or gene.
    Transcript,
}

impl std::str::FromStr for EntityKind {
    type Err = Error;
    fn from_str(s: &str) -> Result<Self> {
        match s {
            "ptm_site" => Ok(Self::PtmSite),
            "protein" => Ok(Self::Protein),
            "transcript" => Ok(Self::Transcript),
            _ => Err(Error::InvalidInput(format!(
                "unknown entity_kind {s:?} (expected ptm_site, protein or transcript)"
            ))),
        }
    }
}

/// Why a site has no `ptm_id`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Unresolved {
    /// The measurement maps to several proteins.
    ProteinGroup,
    /// The site is on a non-canonical isoform.
    Isoform,
    /// Localisation probability below the threshold.
    AmbiguousLocalisation,
    /// The protein is not written as a UniProt accession.
    UnknownAccession,
    /// The modification is not known, or could not be confirmed.
    UnknownPtm,
    /// No position on the protein (peptide-level exports).
    NoProteinPosition,
    /// The residue or position is not valid.
    InvalidSite,
    /// The id map leaves this site unresolved.
    IdMap,
    /// The input carries no identifier information for this site.
    NoInformation,
    /// `ptmweave map`: the gene symbol names several proteins.
    AmbiguousGene,
    /// `ptmweave map`: the residue is not the one in the sequence.
    ResidueMismatch,
    /// `ptmweave map` does not know a site that would otherwise resolve.
    UnknownToResolver,
}

/// Identifier columns of one `site_id`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Identity {
    /// Canonical site id.
    pub ptm_id: Option<String>,
    /// UniProt accession of the canonical isoform.
    pub protein: Option<String>,
    /// Gene symbol (display only: never a join key).
    pub gene: Option<String>,
    /// Modified residue.
    pub residue: Option<char>,
    /// 1-based position in the canonical sequence.
    pub position: Option<u32>,
    /// Canonical PTM name.
    pub ptm: Option<String>,
    /// Why `ptm_id` is empty (PTM sites only).
    pub unresolved: Option<Unresolved>,
}

/// Where an identity came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Source {
    Reader,
    Columns,
    IdMap,
}

#[derive(Debug, Clone)]
struct Entry {
    identity: Identity,
    source: Source,
    /// Resolved although the reader reported no localisation probability.
    no_localisation: bool,
}

/// Identifiers of a dataset's sites.
#[derive(Debug, Clone)]
pub struct Identifiers {
    entity_kind: EntityKind,
    min_localization: f64,
    entries: BTreeMap<String, Entry>,
    id_map: Option<(String, String)>,
    /// What the input said about each site, before resolution.
    raw: BTreeMap<String, Entity>,
    /// Sites the input gave a localisation probability for.
    localised: BTreeSet<String>,
}

/// A row of the entity table `ptmweave map` reads ([`ENTITY_COLUMNS`]).
type Entity = [Option<String>; 5];

/// Columns of the entity table written for `ptmweave map --key site_id`.
pub const ENTITY_COLUMNS: [&str; 6] = ["site_id", "protein", "gene", "residue", "position", "ptm"];

/// Columns of the table `ptmweave map --key site_id` (0.2.1) writes.
const PTMWEAVE_COLUMNS: [&str; 11] = [
    "site_id",
    "input_row",
    "input",
    "id",
    "accession",
    "gene",
    "residue",
    "position",
    "ptm",
    "status",
    "reason",
];

/// ptmweave's description of an entity row, its `input` column.
fn label(e: &Entity) -> String {
    let [protein, gene, residue, position, ptm] = e;
    let site = format!(
        "{}{}",
        residue.as_deref().unwrap_or("").to_uppercase(),
        position.as_deref().unwrap_or("")
    );
    [
        protein.as_deref().or(gene.as_deref()).unwrap_or(""),
        &site,
        ptm.as_deref().unwrap_or(""),
    ]
    .iter()
    .filter(|x| !x.is_empty())
    .copied()
    .collect::<Vec<_>>()
    .join(" ")
}

/// `metadata.json` → `identifiers`.
#[derive(Debug, Clone, Serialize)]
pub struct IdentifierSummary {
    /// Distinct `site_id`s in the dataset.
    pub n_site_ids: usize,
    /// Of them, with a `ptm_id`.
    pub n_with_ptm_id: usize,
    /// Distinct `site_id`s without a `ptm_id`, by reason (PTM sites only).
    pub unresolved: BTreeMap<Unresolved, usize>,
    /// Lowest localisation probability accepted.
    pub min_localization_prob: f64,
    /// `ptm_id`s resolved although the input gave no localisation probability.
    pub n_resolved_without_localization_prob: usize,
    /// `ptm_id`s shared by several `site_id`s (e.g. multiplicity variants):
    /// joining on `ptm_id` then gives several series.
    pub n_ptm_ids_shared: usize,
    /// `site_id`s whose identity came from the reader, the input columns, the
    /// id map.
    pub from_reader: usize,
    /// See `from_reader`.
    pub from_input_columns: usize,
    /// See `from_reader`.
    pub from_id_map: usize,
    /// Id map file name and SHA-256, if one was given.
    pub id_map: Option<serde_json::Value>,
}

// PTM spellings, from ptmweave.ids.PTM_ALIASES.
const PTMS: [(&str, &[&str]); 19] = [
    (
        "phospho",
        &[
            "phospho",
            "phosphorylation",
            "p",
            "ph",
            "phosphorylated",
            "dephosphorylation",
        ],
    ),
    ("acetyl", &["acetyl", "acetylation", "ac", "deacetylation"]),
    (
        "ubiquitin",
        &[
            "ubiquitin",
            "ubiquitination",
            "ubiquitylation",
            "ub",
            "ubi",
            "deubiquitination",
        ],
    ),
    ("sumo", &["sumo", "sumoylation", "desumoylation"]),
    ("methyl", &["methyl", "methylation", "me", "demethylation"]),
    (
        "glcnac",
        &[
            "glcnac",
            "o-glcnac",
            "o-glcnac glycosylation",
            "o-linked glycosylation",
        ],
    ),
    ("nglyco", &["nglyco", "n-linked glycosylation"]),
    (
        "nitrosyl",
        &["nitrosyl", "nitrosylation", "s-nitrosylation"],
    ),
    (
        "palmitoyl",
        &["palmitoyl", "palmitoylation", "s-palmitoylation"],
    ),
    ("hydroxyl", &["hydroxyl", "hydroxylation"]),
    ("succinyl", &["succinyl", "succinylation"]),
    ("sulfation", &["sulfation", "sulfo", "sulfonation"]),
    ("crotonyl", &["crotonyl", "crotonylation"]),
    ("malonyl", &["malonyl", "malonylation"]),
    ("neddyl", &["neddyl", "neddylation"]),
    ("citrullin", &["citrullin", "citrullination"]),
    ("adpribosyl", &["adpribosyl", "adp-ribosylation"]),
    ("carbonyl", &["carbonyl", "carbonylation"]),
    ("cleavage", &["cleavage", "proteolytic cleavage"]),
];

/// The canonical PTM name of a spelling, or `None` if it is not known.
pub fn ptm_name(text: &str) -> Option<&'static str> {
    let t = text.trim().to_ascii_lowercase();
    PTMS.iter()
        .find(|(_, a)| a.contains(&t.as_str()))
        .map(|(n, _)| *n)
}

/// `[OPQ][0-9][A-Z0-9]{3}[0-9]` or `[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}`.
fn is_accession(s: &str) -> bool {
    let b = s.as_bytes();
    let alnum = |c: u8| c.is_ascii_uppercase() || c.is_ascii_digit();
    let block =
        |c: &[u8]| c[0].is_ascii_uppercase() && alnum(c[1]) && alnum(c[2]) && c[3].is_ascii_digit();
    match b.len() {
        6 if matches!(b[0], b'O' | b'P' | b'Q') => {
            b[1].is_ascii_digit() && b[2..5].iter().all(|&c| alnum(c)) && b[5].is_ascii_digit()
        }
        6 => b[0].is_ascii_uppercase() && b[1].is_ascii_digit() && block(&b[2..6]),
        10 => {
            !matches!(b[0], b'O' | b'P' | b'Q')
                && b[0].is_ascii_uppercase()
                && b[1].is_ascii_digit()
                && block(&b[2..6])
                && block(&b[6..10])
        }
        _ => false,
    }
}

/// The canonical accession of a protein written as `ACC`, `sp|ACC|NAME` or
/// `ACC|NAME_SPECIES`; otherwise the reason. A numbered isoform `ACC-n` is
/// [`Unresolved::Isoform`], **including `ACC-1`**: UniProt's canonical
/// sequence need not be isoform 1, and a search on UniProt FASTA writes the
/// canonical sequence without a suffix.
pub fn canonical_accession(text: &str) -> std::result::Result<String, Unresolved> {
    let mut t = text.trim();
    if t.contains(';') {
        return Err(Unresolved::ProteinGroup);
    }
    let parts: Vec<&str> = t.split('|').collect();
    if parts.len() == 3 && matches!(parts[0], "sp" | "tr") {
        t = parts[1];
    } else if let [acc, name] = parts[..]
        && name.contains('_')
    {
        t = acc; // PEAKS writes `ACC|NAME_SPECIES`
    }
    if let Some((acc, iso)) = t.rsplit_once('-')
        && is_accession(acc)
        && !iso.is_empty()
        && iso.bytes().all(|c| c.is_ascii_digit())
    {
        return Err(Unresolved::Isoform);
    }
    if is_accession(t) {
        Ok(t.to_string())
    } else {
        Err(Unresolved::UnknownAccession)
    }
}

/// The accession of a **protein** entity: any isoform maps to its protein.
fn protein_accession(text: &str) -> std::result::Result<String, Unresolved> {
    match canonical_accession(text) {
        Err(Unresolved::Isoform) => {
            let t = text.trim();
            let t = t.split('|').find(|p| p.contains('-')).unwrap_or(t);
            canonical_accession(t.rsplit_once('-').map_or(t, |x| x.0))
        }
        r => r,
    }
}

fn valid_residue(c: char) -> bool {
    "ACDEFGHIKLMNPQRSTVWY".contains(c)
}

/// What is known about a site before resolution.
#[derive(Default)]
struct Parts<'a> {
    protein: Option<&'a str>,
    group: bool,
    gene: Option<&'a str>,
    residue: Option<char>,
    position: Option<u32>,
    ptm: Option<&'a str>,
    localisation: Option<f64>,
}

fn resolve(p: &Parts, min_localization: f64) -> Identity {
    let mut id = Identity {
        residue: p.residue.filter(|&c| valid_residue(c)),
        ptm: p.ptm.and_then(ptm_name).map(str::to_string),
        ..Identity::default()
    };
    if p.group || p.protein.is_some_and(|x| x.contains(';')) {
        // no member is picked
        id.unresolved = Some(Unresolved::ProteinGroup);
        return id;
    }
    let accession = p.protein.map(canonical_accession);
    if let Some(Ok(a)) = &accession {
        id.protein = Some(a.clone());
        id.gene = p
            .gene
            .filter(|g| !g.is_empty() && !g.contains(';'))
            .map(str::to_string);
    }
    let why = match &accession {
        None => Some(Unresolved::NoInformation),
        Some(Err(e)) => Some(*e),
        Some(Ok(_)) if id.ptm.is_none() => Some(Unresolved::UnknownPtm),
        Some(Ok(_)) if p.position.is_none() => Some(Unresolved::NoProteinPosition),
        Some(Ok(_)) if id.residue.is_none() || p.position == Some(0) => {
            Some(Unresolved::InvalidSite)
        }
        Some(Ok(_)) if p.localisation.is_some_and(|l| l < min_localization) => {
            Some(Unresolved::AmbiguousLocalisation)
        }
        Some(Ok(_)) => None,
    };
    if why.is_none() {
        id.position = p.position;
        id.ptm_id = Some(format!(
            "{}-{}-{}-{}",
            id.protein.as_deref().expect("resolved"),
            id.residue.expect("resolved"),
            id.position.expect("resolved"),
            id.ptm.as_deref().expect("resolved"),
        ));
    }
    id.unresolved = why;
    id
}

/// Split a canonical site id into protein, residue, position, PTM.
pub fn parse_ptm_id(s: &str) -> Option<(String, char, u32, String)> {
    let p: Vec<&str> = s.split('-').collect();
    let [acc, res, pos, ptm] = p.as_slice() else {
        return None;
    };
    let mut r = res.chars();
    let residue = r.next().filter(|&c| valid_residue(c))?;
    if r.next().is_some() || !is_accession(acc) || !PTMS.iter().any(|(n, _)| n == ptm) {
        return None;
    }
    let position: u32 = pos.parse().ok().filter(|&x| x >= 1)?;
    (position.to_string() == *pos).then(|| (acc.to_string(), residue, position, ptm.to_string()))
}

/// Identifier columns a long table or id map may carry.
pub const ID_COLUMNS: [&str; 6] = ["ptm_id", "protein", "gene", "residue", "position", "ptm"];

/// One row's identifier cells, checked against each other.
fn from_cells(cells: &[Option<String>; 6], kind: EntityKind, what: &str) -> Result<Identity> {
    let [ptm_id, protein, gene, residue, position, ptm] = cells;
    let bad = |m: String| Error::InvalidInput(format!("{what}: {m}"));
    let residue = match residue {
        Some(r) => {
            let mut c = r.chars();
            match (c.next(), c.next()) {
                (Some(x), None) => Some(x),
                _ => return Err(bad(format!("residue {r:?} is not one letter"))),
            }
        }
        None => None,
    };
    let position = position
        .as_ref()
        .map(|p| {
            p.parse::<u32>()
                .map_err(|_| bad(format!("position {p:?} is not a positive integer")))
        })
        .transpose()?;
    if kind != EntityKind::PtmSite {
        if ptm_id.is_some() || residue.is_some() || position.is_some() || ptm.is_some() {
            return Err(bad(
                "ptm_id, residue, position and ptm must be empty unless entity_kind is ptm_site"
                    .into(),
            ));
        }
        let mut id = Identity {
            gene: gene.clone(),
            ..Identity::default()
        };
        if let (Some(p), EntityKind::Protein) = (protein, kind) {
            match protein_accession(p) {
                Ok(a) => id.protein = Some(a),
                Err(e) => id.unresolved = Some(e),
            }
        }
        return Ok(id);
    }
    if let Some(x) = ptm_id {
        let (acc, r, pos, m) = parse_ptm_id(x)
            .ok_or_else(|| bad(format!("{x:?} is not a canonical ptm_id (ACC-R-POS-PTM)")))?;
        let disagrees = protein
            .as_ref()
            .is_some_and(|p| canonical_accession(p).ok().as_ref() != Some(&acc))
            || residue.is_some_and(|c| c != r)
            || position.is_some_and(|n| n != pos)
            || ptm
                .as_ref()
                .is_some_and(|p| ptm_name(p) != Some(m.as_str()));
        if disagrees {
            return Err(bad(format!("the columns disagree with ptm_id {x:?}")));
        }
        return Ok(Identity {
            ptm_id: Some(x.clone()),
            protein: Some(acc),
            gene: gene.clone(),
            residue: Some(r),
            position: Some(pos),
            ptm: Some(m),
            unresolved: None,
        });
    }
    Ok(resolve(
        &Parts {
            protein: protein.as_deref(),
            group: false,
            gene: gene.as_deref(),
            residue,
            position,
            ptm: ptm.as_deref(),
            localisation: None,
        },
        DEFAULT_MIN_LOCALIZATION,
    ))
}

fn cell(row: &[String], c: Option<usize>) -> Option<String> {
    c.map(|c| row[c].trim())
        .filter(|v| !matches!(*v, "" | "NA" | "na" | "NaN" | "nan" | "null" | "NULL"))
        .map(str::to_string)
}

impl Identifiers {
    /// No identifier information: every column empty.
    pub fn none(entity_kind: EntityKind) -> Self {
        Self {
            entity_kind,
            min_localization: DEFAULT_MIN_LOCALIZATION,
            entries: BTreeMap::new(),
            id_map: None,
            raw: BTreeMap::new(),
            localised: BTreeSet::new(),
        }
    }

    /// What `site_id` names.
    pub fn entity_kind(&self) -> EntityKind {
        self.entity_kind
    }

    /// From an ingested file: the readers' proteins, genes, residues,
    /// positions and modification. The localisation probability of a site is
    /// its largest over the samples. Only `ptm_site` runs can use this.
    pub fn from_ingested(
        ing: &Ingested,
        entity_kind: EntityKind,
        min_localization: f64,
    ) -> Result<Self> {
        if entity_kind != EntityKind::PtmSite {
            return Err(Error::InvalidInput(format!(
                "{} {} is a modification-site export: entity_kind must be ptm_site",
                ing.source.tool, ing.source.file_kind
            )));
        }
        if !(0.0..=1.0).contains(&min_localization) {
            return Err(Error::InvalidInput(
                "the localisation threshold must be between 0 and 1".into(),
            ));
        }
        let mut best: BTreeMap<&str, Option<f64>> = BTreeMap::new();
        let mut first: BTreeMap<&str, &crate::ingest::CanonicalRow> = BTreeMap::new();
        let mut grouped: BTreeSet<&str> = BTreeSet::new();
        for r in &ing.rows {
            first.entry(&r.site_id).or_insert(r);
            if r.protein_group.is_some() {
                grouped.insert(&r.site_id);
            }
            let b = best.entry(&r.site_id).or_insert(None);
            if let Some(p) = r.localization_prob {
                *b = Some(b.map_or(p, |o: f64| o.max(p)));
            }
        }
        let mut out = Self {
            min_localization,
            ..Self::none(entity_kind)
        };
        for (site, r) in first {
            let identity = resolve(
                &Parts {
                    protein: Some(&r.protein),
                    group: grouped.contains(site),
                    gene: r.gene.as_deref(),
                    residue: r.residue,
                    position: r.position,
                    ptm: ing.ptm.as_deref(),
                    localisation: best[site],
                },
                min_localization,
            );
            if best[site].is_some() {
                out.localised.insert(site.to_string());
            }
            out.raw.insert(
                site.to_string(),
                [
                    Some(r.protein_group.as_ref().unwrap_or(&r.protein).clone()),
                    r.gene.clone().filter(|_| !grouped.contains(site)),
                    r.residue.map(String::from),
                    r.position.map(|p| p.to_string()),
                    ing.ptm.clone(),
                ],
            );
            out.entries.insert(
                site.to_string(),
                Entry {
                    no_localisation: identity.ptm_id.is_some() && best[site].is_none(),
                    identity,
                    source: Source::Reader,
                },
            );
        }
        Ok(out)
    }

    /// From a long table's identifier columns ([`ID_COLUMNS`], and optionally
    /// `protein_group` and `localization_prob`, which `ptmcurve convert`
    /// writes). Rows of one `site_id` must agree, except in
    /// `localization_prob`, whose largest value is used.
    pub fn from_long_table(
        path: impl AsRef<Path>,
        entity_kind: EntityKind,
        min_localization: f64,
    ) -> Result<Self> {
        let path = path.as_ref();
        let t = read_raw(path)?;
        let site = t
            .col("site_id")
            .ok_or_else(|| Error::InvalidInput(format!("{}: no site_id column", path.display())))?;
        let cols = ID_COLUMNS.map(|c| t.col(c));
        let (c_group, c_loc) = (t.col("protein_group"), t.col("localization_prob"));
        let mut out = Self {
            min_localization,
            ..Self::none(entity_kind)
        };
        type Seen = ([Option<String>; 6], bool, Option<f64>);
        let mut seen: BTreeMap<String, Seen> = BTreeMap::new();
        for (i, row) in t.rows.iter().enumerate() {
            let at = || format!("{} row {}", path.display(), i + 2);
            let cells = cols.map(|c| cell(row, c));
            let group = cell(row, c_group).is_some();
            let loc = cell(row, c_loc)
                .map(|v| {
                    v.parse::<f64>().map_err(|_| {
                        Error::InvalidInput(format!("{}: localization_prob {v:?}", at()))
                    })
                })
                .transpose()?;
            let id = row[site].trim().to_string();
            match seen.get_mut(&id) {
                Some(prev) if prev.0 != cells || prev.1 != group => {
                    return Err(Error::InvalidInput(format!(
                        "{}: identifier columns differ between rows of site_id {id:?}",
                        at()
                    )));
                }
                Some(prev) => prev.2 = [prev.2, loc].into_iter().flatten().reduce(f64::max),
                None => {
                    seen.insert(id, (cells, group, loc));
                }
            }
        }
        for (id, (mut cells, group, loc)) in seen {
            let [_, protein, gene, residue, position, ptm] = cells.clone();
            out.raw
                .insert(id.clone(), [protein, gene, residue, position, ptm]);
            if loc.is_some() {
                out.localised.insert(id.clone());
            }
            if cells.iter().all(Option::is_none) && !group {
                continue; // nothing to add to what site_id itself says
            }
            // A protein run's site_id is the protein id itself.
            if entity_kind == EntityKind::Protein && cells[1].is_none() {
                cells[1] = Some(id.clone());
            }
            let mut identity = from_cells(&cells, entity_kind, &format!("site_id {id:?}"))?;
            if entity_kind == EntityKind::PtmSite && group {
                identity = Identity {
                    ptm: identity.ptm,
                    residue: identity.residue,
                    unresolved: Some(Unresolved::ProteinGroup),
                    ..Identity::default()
                };
            } else if identity.ptm_id.is_some() && loc.is_some_and(|l| l < min_localization) {
                identity.ptm_id = None;
                identity.position = None;
                identity.unresolved = Some(Unresolved::AmbiguousLocalisation);
            }
            out.entries.insert(
                id,
                Entry {
                    no_localisation: identity.ptm_id.is_some() && loc.is_none(),
                    identity,
                    source: Source::Columns,
                },
            );
        }
        Ok(out)
    }

    /// The entity row of a site, as given to `ptmweave map`.
    fn entity(&self, site_id: &str) -> Entity {
        let [mut protein, mut gene, mut residue, mut position, mut ptm] =
            self.raw.get(site_id).cloned().unwrap_or_default();
        if protein.is_none() && gene.is_none() {
            match (self.entity_kind, parse_ptm_id(site_id)) {
                (EntityKind::PtmSite, Some((a, r, p, m))) => {
                    protein = Some(a);
                    residue = Some(r.to_string());
                    position = Some(p.to_string());
                    ptm = Some(m);
                }
                (EntityKind::Transcript, _) => gene = Some(site_id.to_string()),
                _ => protein = Some(site_id.to_string()),
            }
        }
        // ptmweave does not read `sp|ACC|NAME`
        protein = protein.map(|p| match canonical_accession(&p) {
            Ok(a) => a,
            Err(Unresolved::Isoform) => p
                .split('|')
                .find(|x| x.contains('-'))
                .unwrap_or(&p)
                .to_string(),
            Err(_) => p,
        });
        if gene.as_ref().is_some_and(|g| g.contains(';')) && protein.is_some() {
            gene = None;
        }
        if let Some(name) = ptm.as_deref().and_then(ptm_name) {
            ptm = Some(name.to_string());
        }
        [protein, gene, residue, position, ptm]
    }

    /// Write the entity table for `ptmweave map --key site_id`:
    /// [`ENTITY_COLUMNS`], one row per `site_id`. [`Self::apply_id_map`] reads
    /// the result for the same data.
    pub fn write_entities(&self, path: impl AsRef<Path>, site_ids: &BTreeSet<&str>) -> Result<()> {
        let mut w = csv::Writer::from_path(path)?;
        w.write_record(ENTITY_COLUMNS)?;
        for site in site_ids {
            let entity = self.entity(site).map(Option::unwrap_or_default);
            w.write_record(std::iter::once(*site).chain(entity.iter().map(String::as_str)))?;
        }
        w.flush()?;
        Ok(())
    }

    /// Apply the table `ptmweave map --key site_id` wrote for
    /// [`Self::write_entities`] of this data. Rows are joined on `site_id`,
    /// and each row's `input` must still describe that site. ptmweave sees neither protein groups nor localisation
    /// probabilities, so sites rejected for those stay rejected.
    fn apply_ptmweave(
        &mut self,
        t: &RawTable,
        site_ids: &BTreeSet<&str>,
        file: &str,
    ) -> Result<()> {
        let err = |m: String| Error::InvalidInput(format!("{file}: {m}"));
        if let Some(h) = t
            .headers
            .iter()
            .find(|h| !PTMWEAVE_COLUMNS.contains(&h.as_str()))
        {
            return Err(err(format!("unknown column {h:?}")));
        }
        let col = |n: &str| {
            t.col(n)
                .ok_or_else(|| err(format!("not a `ptmweave map` table: no {n} column")))
        };
        let c_site =
            t.col("site_id").ok_or_else(|| {
                err("no site_id column: run `ptmweave map --key site_id` (ptmweave 0.2.1 or later) \
                 on the table from `ptmcurve entities`"
                .into())
            })?;
        let (c_input, c_id, c_status) = (col("input")?, col("id")?, col("status")?);
        let (c_acc, c_gene) = (col("accession")?, col("gene")?);
        let mut seen = BTreeSet::new();
        for row in &t.rows {
            let key = row[c_site].trim();
            let Some(&site) = site_ids.get(key) else {
                return Err(err(format!("site_id {key:?} is not in the data")));
            };
            if !seen.insert(site) {
                return Err(err(format!("site_id {key:?} appears twice")));
            }
            let want = label(&self.entity(site));
            if row[c_input].trim() != want {
                return Err(err(format!(
                    "site_id {key:?} is described as {:?}, expected {want:?}: \
                     make it from `ptmcurve entities` of the same input",
                    row[c_input]
                )));
            }
            let previous = self.identity(site);
            if matches!(
                previous.unresolved,
                // ptmweave 0.2.1 answers `ok` for `ACC-1` without
                // comparing sequences: it does not override `isoform`
                Some(
                    Unresolved::ProteinGroup
                        | Unresolved::AmbiguousLocalisation
                        | Unresolved::Isoform
                )
            ) {
                continue;
            }
            let mut identity = Identity {
                protein: cell(row, Some(c_acc)),
                gene: cell(row, Some(c_gene)),
                residue: previous.residue,
                ptm: previous.ptm.clone(),
                ..Identity::default()
            };
            identity.unresolved = match row[c_status].trim() {
                "ok" if self.entity_kind != EntityKind::PtmSite => None,
                "ok" => match parse_ptm_id(row[c_id].trim()) {
                    Some((protein, residue, position, ptm)) => {
                        identity.ptm_id = Some(row[c_id].trim().to_string());
                        identity.protein = Some(protein);
                        identity.residue = Some(residue);
                        identity.position = Some(position);
                        identity.ptm = Some(ptm);
                        None
                    }
                    // a protein id for a row without a site: nothing new
                    None => continue,
                },
                "isoform" => Some(Unresolved::Isoform),
                "ambiguous_gene" => Some(Unresolved::AmbiguousGene),
                "residue_mismatch" => Some(Unresolved::ResidueMismatch),
                "unknown" => Some(previous.unresolved.unwrap_or(Unresolved::UnknownToResolver)),
                other => return Err(err(format!("unknown status {other:?}"))),
            };
            let no_localisation = identity.ptm_id.is_some() && !self.localised.contains(site);
            self.entries.insert(
                site.to_string(),
                Entry {
                    no_localisation,
                    identity,
                    source: Source::IdMap,
                },
            );
        }
        if let Some(missing) = site_ids.iter().find(|s| !seen.contains(*s)) {
            return Err(err(format!(
                "{} of {} sites are missing, e.g. site_id {missing:?}",
                site_ids.len() - seen.len(),
                site_ids.len()
            )));
        }
        Ok(())
    }

    /// Apply an id map (CSV or TSV): `site_id` and any of [`ID_COLUMNS`] and
    /// `reason`. A row replaces what was known about its site; a row without
    /// `ptm_id` on a PTM site leaves it unresolved. An unknown column, a
    /// repeated `site_id` or a `site_id` not in `site_ids` is an error.
    pub fn apply_id_map(
        &mut self,
        path: impl AsRef<Path>,
        site_ids: &BTreeSet<&str>,
    ) -> Result<()> {
        let path = path.as_ref();
        let t = read_raw(path)?;
        let file = path.display().to_string();
        let err = |m: String| Error::InvalidInput(format!("{file}: {m}"));
        if t.has("input_row") || t.has("status") {
            self.apply_ptmweave(&t, site_ids, &file)?;
            return self.record_id_map(path);
        }
        for h in &t.headers {
            if h != "site_id" && h != "reason" && !ID_COLUMNS.contains(&h.as_str()) {
                return Err(err(format!("unknown column {h:?}")));
            }
        }
        let site = t
            .col("site_id")
            .ok_or_else(|| err("no site_id column".into()))?;
        let cols = ID_COLUMNS.map(|c| t.col(c));
        let mut seen = BTreeSet::new();
        for row in &t.rows {
            let id = row[site].trim();
            if !site_ids.contains(id) {
                return Err(err(format!("site_id {id:?} is not in the data")));
            }
            if !seen.insert(id.to_string()) {
                return Err(err(format!("site_id {id:?} appears twice")));
            }
            let cells = cols.map(|c| cell(row, c));
            let identity = if self.entity_kind == EntityKind::PtmSite && cells[0].is_none() {
                Identity {
                    unresolved: Some(Unresolved::IdMap),
                    ..Identity::default()
                }
            } else {
                from_cells(&cells, self.entity_kind, &format!("{file}: site_id {id:?}"))?
            };
            self.entries.insert(
                id.to_string(),
                Entry {
                    no_localisation: identity.ptm_id.is_some() && !self.localised.contains(id),
                    identity,
                    source: Source::IdMap,
                },
            );
        }
        self.record_id_map(path)
    }

    fn record_id_map(&mut self, path: &Path) -> Result<()> {
        let name = path
            .file_name()
            .map(|f| f.to_string_lossy().into_owned())
            .unwrap_or_default();
        self.id_map = Some((name, sha256_file(path)?));
        Ok(())
    }

    /// Identifier columns of `site_id`.
    pub fn identity(&self, site_id: &str) -> Identity {
        match self.entries.get(site_id) {
            Some(e) => e.identity.clone(),
            None => {
                // a site id that is already the canonical id needs no resolution
                if self.entity_kind == EntityKind::PtmSite
                    && let Some((protein, residue, position, ptm)) = parse_ptm_id(site_id)
                {
                    return Identity {
                        ptm_id: Some(site_id.to_string()),
                        protein: Some(protein),
                        residue: Some(residue),
                        position: Some(position),
                        ptm: Some(ptm),
                        ..Identity::default()
                    };
                }
                let mut id = Identity::default();
                match self.entity_kind {
                    EntityKind::PtmSite => id.unresolved = Some(Unresolved::NoInformation),
                    EntityKind::Protein => match protein_accession(site_id) {
                        Ok(a) => id.protein = Some(a),
                        Err(e) => id.unresolved = Some(e),
                    },
                    EntityKind::Transcript => {}
                }
                id
            }
        }
    }

    /// Counts over the dataset's `site_ids`.
    pub fn summary(&self, site_ids: &BTreeSet<&str>) -> IdentifierSummary {
        let mut s = IdentifierSummary {
            n_site_ids: site_ids.len(),
            n_with_ptm_id: 0,
            unresolved: BTreeMap::new(),
            min_localization_prob: self.min_localization,
            n_resolved_without_localization_prob: 0,
            n_ptm_ids_shared: 0,
            from_reader: 0,
            from_input_columns: 0,
            from_id_map: 0,
            id_map: self
                .id_map
                .as_ref()
                .map(|(f, h)| serde_json::json!({ "file": f, "sha256": h })),
        };
        let mut used: BTreeMap<String, usize> = BTreeMap::new();
        for site in site_ids {
            let id = self.identity(site);
            if let Some(e) = self.entries.get(*site) {
                match e.source {
                    Source::Reader => s.from_reader += 1,
                    Source::Columns => s.from_input_columns += 1,
                    Source::IdMap => s.from_id_map += 1,
                }
                s.n_resolved_without_localization_prob += usize::from(e.no_localisation);
            }
            if let Some(x) = id.ptm_id {
                s.n_with_ptm_id += 1;
                *used.entry(x).or_default() += 1;
            } else if let Some(why) = id.unresolved {
                *s.unresolved.entry(why).or_default() += 1;
            }
        }
        s.n_ptm_ids_shared = used.values().filter(|&&n| n > 1).count();
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parts<'a>(protein: &'a str, position: Option<u32>, loc: Option<f64>) -> Parts<'a> {
        Parts {
            protein: Some(protein),
            group: false,
            gene: Some("TP53"),
            residue: Some('S'),
            position,
            ptm: Some("Phosphorylation"),
            localisation: loc,
        }
    }

    #[test]
    fn resolution_and_reasons() {
        let r = |p: Parts| resolve(&p, 0.75);
        let ok = r(parts("P04637", Some(15), Some(0.99)));
        assert_eq!(ok.ptm_id.as_deref(), Some("P04637-S-15-phospho"));
        assert_eq!(ok.gene.as_deref(), Some("TP53"));
        for p in ["sp|P04637|P53_HUMAN", "P04637|P53_HUMAN"] {
            assert_eq!(r(parts(p, Some(15), None)).ptm_id, ok.ptm_id, "{p}");
        }
        let why = |p: Parts| r(p).unresolved;
        use Unresolved::*;
        assert_eq!(why(parts("P04637-1", Some(15), None)), Some(Isoform));
        assert_eq!(why(parts("P04637-2", Some(15), None)), Some(Isoform));
        assert_eq!(
            why(parts("P04637;Q9Y243", Some(15), None)),
            Some(ProteinGroup)
        );
        assert_eq!(why(parts("TP53", Some(15), None)), Some(UnknownAccession));
        assert_eq!(why(parts("P04637", None, None)), Some(NoProteinPosition));
        assert_eq!(
            why(parts("P04637", Some(15), Some(0.5))),
            Some(AmbiguousLocalisation)
        );
        // nothing of a group or an unknown protein is filled in
        let g = r(parts("P04637;Q9Y243", Some(15), None));
        assert_eq!((g.protein, g.gene, g.position), (None, None, None));
    }

    #[test]
    fn accession_forms() {
        for a in ["P04637", "Q9Y243", "O15350", "A0A023T778", "A2BC19"] {
            assert!(is_accession(a), "{a}");
        }
        for a in [
            "TP53",
            "P53_HUMAN",
            "ENSP00000269305",
            "NP_000537",
            "P0463",
            "p04637",
        ] {
            assert!(!is_accession(a), "{a}");
        }
    }

    #[test]
    fn ptm_id_round_trip() {
        assert_eq!(
            parse_ptm_id("P04637-S-15-phospho"),
            Some(("P04637".into(), 'S', 15, "phospho".into()))
        );
        for bad in [
            "P04637-S-015-phospho",
            "P04637-B-1-phospho",
            "TP53-S-15-phospho",
            "P04637-S-15-p",
        ] {
            assert_eq!(parse_ptm_id(bad), None, "{bad}");
        }
    }
}
