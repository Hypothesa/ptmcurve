# Integration proposals

Proposals for other repositories. Nothing there was changed, and these are not
agreed. The source of truth for the shared contracts is phoskintime's
`docs/ecosystem/CONTRACTS.md`; ptmcurve was checked against it, and against
`phoskintime/study/`, at commit `e77ba1c` and again at `08cc6ef` (both
2026-12-22).

## ptmcurve against CONTRACTS.md

Checked by giving bundles of invented data to phoskintime's
`study.sources.read_ptmcurve` and `study.convert`.

In agreement: the id format and PTM names; the value types ptmcurve writes
(`log2_intensity`, `log2_ratio`, `log2_fc`); `observations.csv` rows with
`used = true`; `noise_sd`; `contrasts.csv` and `metadata.json`
`statistics.ref_time` as the reference time.

Open mismatch (at `08cc6ef`):

1. **Per-series reference times are looked up by the wrong key.** Since it
   reads the id from `ptm_id` (`8fe365b`), `reference_time` still keys the times
   of `contrasts.csv` by `site_id`, and `convert.apply` looks them up by the
   canonical id. When the series of an intensity bundle have different
   reference times and `site_id` is not the canonical id, no key matches and
   **every series is dropped** for lack of a reference. On the PXD054441 bundle
   all 789,144 rows are lost. One reference time for all series (`--ref-time`,
   or a common earliest time) is not affected. See P-9.

Settled at `8fe365b`: the reader takes the id from `ptm_id` (bundles keep the
input's key in `site_id`).

Three further mismatches of the first check are settled in ptmcurve 0.5.0: every used row
has a `noise_sd`; a series with one observed time is in `contrasts.csv` with
empty statistics, so it is kept with and without statistics; a bundle is
always in `min`, and an input unit other than `s`, `min`, `h` or `d` is
refused.

The contract asks for `ptmweave map` 0.2.0 or later; `ptmcurve --id-map` needs
the key column of 0.2.1.

## phoskintime

* **P-9.** In `read_ptmcurve`, key the reference times by the same id as the
  rows (map `site_id` to the id read for it), and test a format 3 bundle whose
  `site_id`s are not canonical and whose series have different reference times.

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
  is adopted here (it accepts only the 0.2.1 columns and statuses).
  phoskintime's contract refuses any new status until it adds it.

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
  another residue there and 13 the same residue letter in another window.
  ptmcurve therefore leaves every `ACC-1` site unresolved (`isoform`), also
  when `ptmweave map` 0.2.1 answers `ok`. Proposal: treat `-1` as canonical
  only when UniProt lists no separate `ACC-1` sequence, or check the window as
  in W-3, and say so with a status of its own. ptmcurve reads a new status
  once it is added to the contract and to ptmcurve; until then `--id-map`
  refuses a table that has one.

## chronosptm

* **C-1.** Export one long table per layer as in
  [chronosptm_input.md](chronosptm_input.md): `value_type` and `time_unit`
  columns, imputed points with an empty `value` (and `imputed = true`).
* **C-2.** Keep protein groups visible (`protein_group`) instead of reducing
  them to one accession.
