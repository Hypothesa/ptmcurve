# Integration proposals

Proposals for other repositories. Nothing there was changed, and these are not
agreed. The source of truth for the shared contracts is phoskintime's
`docs/ecosystem/CONTRACTS.md`; ptmcurve was checked against it, and against
`phoskintime/study/`, at commit `e77ba1c` (2026-12-22). On the same day
phoskintime's working tree held uncommitted changes to the contract and the
reader that settle mismatch 1; they are noted there.

## ptmcurve against CONTRACTS.md

Checked by giving bundles of invented data to phoskintime's
`study.sources.read_ptmcurve` and `study.convert`.

In agreement: the id format and PTM names; the value types ptmcurve writes
(`log2_intensity`, `log2_ratio`, `log2_fc`); `observations.csv` rows with
`used = true`; `noise_sd`; `contrasts.csv` and `metadata.json`
`statistics.ref_time` as the reference time.

Mismatches:

1. **`site_id` is not the canonical id.** A bundle keeps the input's key in
   `site_id` and writes the canonical id in `ptm_id`. CONTRACTS.md section 1
   says a row may carry `ptm_id` and that it wins; `read_ptmcurve` reads only
   `site_id` and refuses a bundle whose `site_id`s are not canonical, which is
   every bundle made from a FragPipe or MaxQuant file. Today such a bundle is
   readable only if the long table given to ptmcurve already uses canonical ids
   as `site_id`. See P-7. The uncommitted reader takes `ptm_id` for format 3,
   leaves out and lists rows without one, and refuses two `site_id`s that share
   a `ptm_id` (multiplicity variants).
2. **A used row can have no `noise_sd`.** A series that is not smoothed (for
   example one observation) keeps `used = true` with an empty `noise_sd`. Under
   `noise = "data"` a row without an sd is an error. See P-8.
3. **The same series is dropped or kept depending on `--no-stats`.** A series
   that is not smoothed has no rows in `contrasts.csv`, so with statistics an
   intensity series is dropped for lack of a reference time. Without statistics
   the reference is `metadata.json` `statistics.ref_time`, and the series stays.
4. **Time units.** The contract takes `s`, `min` or `h`. ptmcurve records the
   declared unit of a long table as it is written and does not restrict it.

The contract asks for `ptmweave map` 0.2.0 or later; `ptmcurve --id-map` needs
the key column of 0.2.1.

## phoskintime

* **P-7.** Take the id from `ptm_id`, as section 1 says (done in the
  uncommitted changes; commit them before relying on format 3 bundles).
* **P-8.** Under `noise = "data"`, leave out and list rows without `noise_sd`
  instead of stopping.

## ptmweave

* **W-1.** Done in ptmweave 0.2.1: `ptmweave map --key site_id` carries the
  key, and `ptmcurve --id-map` joins on it.
* **W-2.** Publish the id rules (accession pattern, PTM spellings) as a small
  data file, so ptmcurve's copy (`src/identifiers.rs`) can be tested against it.
* **W-3. Map isoform sites by their sequence window.** Today a site on `ACC-N`
  gets no id. Proposal: take the 15 residues centred on the site in the
  isoform's sequence (padded at the termini); if that window occurs exactly
  once in the canonical sequence, give the site the id at that position, with
  status `mapped_from_isoform`, and keep the original accession and position in
  two more columns (`source_accession`, `source_position`). Otherwise keep
  `isoform`, with the reason (window differs, window repeated, no sequence).
  This needs isoform sequences: the cached UniProt table has only canonical
  ones. ptmcurve would still leave such a site unresolved until the new status
  is adopted here (it accepts only `ok`, and only the 0.2.1 columns).
  phoskintime's uncommitted contract refuses any new status until it adds it.

  Measured on the 9,901 isoform sites of PXD054441 (FragPipe, `-N` other than
  `-1`; UniProt 2026_04 canonical and isoform sequences; each isoform sequence
  checked against the site's own peptide):

  | outcome | sites | share |
  |---|---|---|
  | recoverable (window once in the canonical sequence) | 9,394 | 94.9 % |
  | window differs | 451 | 4.6 % |
  | window repeated | 2 | 0.02 % |
  | no sequence (peptide not at the position: 48; isoform not in UniProt: 6) | 54 | 0.5 % |

  Of the recoverable sites, 5,379 have another position on the canonical
  sequence than on the isoform, so dropping the `-N` suffix is not a mapping.

  Ids collide rarely: the 9,394 sites reach 9,363 distinct ids; 25 sites reach
  an id that a canonical row already has, and 62 share one with another isoform
  row. A mapping has to keep both rows and say so, not merge them.
* **W-4. `-1` is not always the canonical sequence.** UniProt's canonical
  ("displayed") isoform can have another number, and a FASTA-based search
  writes the displayed sequence without a suffix, so `ACC-1` there is a
  different sequence. All 184 `-1` sites of PXD054441 are of this kind. Only 86
  have the same window at the same position on the canonical sequence; 85 have
  another residue there (a residue check refuses them) and 13 the same residue
  letter in another window (accepted at a wrong position). ptmcurve follows the
  same `-1` rule and, without an id map, has no sequence to check, so it gives
  all 184 a `ptm_id`. Proposal: treat `-1` as canonical only when UniProt
  lists no separate `ACC-1` sequence, or check the window as in W-3.

## chronosptm

* **C-1.** Export one long table per layer as in
  [chronosptm_input.md](chronosptm_input.md): `value_type` and `time_unit`
  columns, imputed points with an empty `value` (and `imputed = true`).
* **C-2.** Keep protein groups visible (`protein_group`) instead of reducing
  them to one accession.
