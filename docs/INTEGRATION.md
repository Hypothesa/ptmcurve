# Integration proposals

Proposals for other repositories. Nothing there was changed, and these are not
agreed. The source of truth for the shared contracts is phoskintime's
`docs/ecosystem/CONTRACTS.md`; that file was not found in the local phoskintime
clone (no branch had it) when this was written, so these follow the contract
text as given in the task.

## Where ptmcurve differs from the contract text

* Value types: ptmcurve accepts `log2_intensity`, `log2_ratio`, `log2_fc`.
  "Linear FC" and "intensity + baseline" are refused, not converted.
* Bundle columns `ptm_id` and `site_id` are separate: `site_id` stays the
  input's key, `ptm_id` is the canonical id and may be empty.

## phoskintime

* **P-1.** Validate a bundle against `schema/*.schema.json` before reading it;
  refuse `format_version` below 3 for study data (format 2 has no `ptm_id`,
  `noise_sd` or `entity_kind`).
* **P-2.** Fit `observations.csv` rows with `used = true`, weighting by
  `noise_sd`. Do not use `curves.csv` `sd` as measurement noise.
* **P-3.** Join layers on `ptm_id` (sites) and `protein` (accession). Decide
  explicitly what to do with an empty `ptm_id` (report the count from
  `identifiers.unresolved`) and with several `site_id`s sharing one `ptm_id`.
* **P-4.** Take fold changes from `contrasts.csv`; never divide by `baseline`.
* **P-5.** Build t₀ priors only from curve rows with `extrapolated = false`, or
  from observations at t₀.
* **P-6.** Refuse a study whose bundles declare different `time_unit`s, or
  convert explicitly and record it.

## ptmweave

* **W-1.** A command that resolves a list of sites and writes `site_id`,
  `ptm_id`, `protein`, `gene`, `residue`, `position`, `ptm`, `reason` — the
  `ptmcurve --id-map` format, so that sequence-checked ids reach the bundle.
  I found no such command in its CLI.
* **W-2.** Publish the id rules (accession pattern, PTM spellings) as a small
  data file, so ptmcurve's copy (`src/identifiers.rs`) can be tested against it.

## chronosptm

* **C-1.** Export one long table per layer as in
  [chronosptm_input.md](chronosptm_input.md): `value_type` and `time_unit`
  columns, imputed points with an empty `value` (and `imputed = true`).
* **C-2.** Keep protein groups visible (`protein_group`) instead of reducing
  them to one accession.
