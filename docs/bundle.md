# Reading a bundle (format 3)

`ptmcurve smooth` writes plain CSV tables and `metadata.json`. The tables and
their columns are listed in [`crate::bundle`]; `schema/*.schema.json` in the
source package are JSON Schemas for `metadata.json` and for one row of each
table (empty field = null, `inf` = infinite degrees of freedom, `x-columns` =
column order). Validate before reading.

## Numbers that are easy to confuse

| value | meaning |
|---|---|
| `observations.csv` `sigma` | SD of one **measurement**, as given in the input |
| `observations.csv` `noise_sd` | SD the value carried in the fit: √(fitted noise variance + `sigma`² + replicate components). Also describes a **measurement** |
| `curves.csv` `sd` | posterior SD of the **mean curve**. It is not measurement noise |
| `series.csv` `baseline` | the GP's constant mean. It is **not** the value at the first time point |

`noise_sd` is the fitted noise **plus** `sigma`, added as variances:

```text
noise_sd² = noise_var            (metadata.json → hyper.noise_var, fitted to all series)
          + sigma²               (only if the input gave sigma for this row)
          + bio_var + tech_var   (only for a series with nested replicates)
```

So it is never smaller than the fitted noise SD, and never equal to `sigma`
alone. Under `--scale closed_form` the fitted terms are scaled by the series'
`signal_var / hyper.signal_var`. Under `--noise per_series` (opt-in) they are
scaled by the series' `noise_factor` (`series.csv`; `metadata.json` →
`noise.mode` = `per_series`). Under `--hierarchical`, `noise_var` is the
mean of the noise variance over the retained posterior draws, which is not
`hyper.noise_var` (the exponential of the mean log).

**Every used row has a `noise_sd`**; it is empty only where `used = false`. A
series too small to smooth (`series.csv` `not_smoothable = true`) gets the same
pooled terms plus `sigma`: nothing of its own informs them. `metadata.json` →
`noise_sd` counts those series and rows.

## Times

Every time in a bundle is in **minutes**, and `metadata.json` →
`dataset.time_unit` is `min`. A long table may be in `s`, `min`, `h` or `d`
(also `sec`, `second(s)`, `m`, `min(s)`, `minute(s)`, `hr(s)`, `hour(s)`,
`day(s)`); it is converted, and `metadata.json` → `input.source.time_unit`
records a unit other than `min`. Any other unit is an error. `--ref-time`,
`--grid`, `--log-warp-offset` and a `--fixed-hyper` length-scale are in
minutes. A design table's times are converted the same way.

A likelihood for the observations uses `value` and `noise_sd`. `noise_sd` is
estimated from all series together (empirical Bayes), and its uncertainty is
not carried.

## Fold changes

Take them from `contrasts.csv`: `contrast_mean` is f(t) − f(t_ref) on the log2
scale, with `contrast_sd` and an interval. **Never divide or subtract by
`baseline`.** `metadata.json` → `ref_time` is the run's `--ref-time`; `null`
means each series uses its earliest observed time, which the `ref_time` column
of each row states. Contrasts exist at observed times, and need statistics (on
by default).

`--no-stats` changes no series: `series.csv`, `curves.csv` and
`observations.csv` are the same. With statistics, a series too small for them
(one observed time) is still listed: one row in `contrasts.csv` and in
`stats.csv`, its statistics empty.

## Time flags in `curves.csv`

* `interpolated`: no observation at this time.
* `extrapolated`: the time is outside the series' observed range. Such rows
  exist only with `--extrapolate`. A prior for the value at t₀ should not use
  an extrapolated curve value as if it were measured there.

## Identifiers

`site_id` is the key of the input, unchanged. `series.csv` and
`observations.csv` also carry `ptm_id` (`UNIPROTACC-RES-POS-PTM`, e.g.
`P04637-S-15-phospho`), `protein`, `gene`, `residue`, `position` and `ptm`.
Join on `ptm_id`, never on `gene`. `ptm_id` can be empty, and two `site_id`s
can share one (multiplicity variants; counted as `n_ptm_ids_shared`).

Sources, later ones replacing earlier ones: a `site_id` that already is a
canonical id; what the reader parsed, or a long table's columns; `--id-map`.
No network is used and nothing is guessed.
(`ptmweave map` itself needs its UniProt table cached, or `--mapping`.) A site without `ptm_id` is counted
in `metadata.json` → `identifiers.unresolved`:

| reason | when |
|---|---|
| `protein_group` | the measurement maps to several proteins; no member is picked |
| `isoform` | a numbered isoform `ACC-n`, **including `ACC-1`** (the canonical sequence need not be isoform 1): its position is on another sequence. A `ptmweave map` answer of `ok` does not change this |
| `ambiguous_localisation` | localisation probability below `--min-localization-prob` (default 0.75, the "class I" cut-off of [Olsen et al. 2006](https://doi.org/10.1016/j.cell.2006.09.026)) |
| `unknown_accession` | the protein is not written as a UniProt accession |
| `unknown_ptm` | the modification is unknown or the file does not confirm it |
| `no_protein_position` | peptide-level export |
| `invalid_site` | no valid residue or position |
| `id_map` | the id map lists the site without a `ptm_id` |
| `no_information` | the input says nothing about identifiers |
| `ambiguous_gene`, `residue_mismatch`, `unknown_to_resolver` | from `ptmweave map` |

Limits:

* Accessions are checked for their form only. Whether an accession exists, and
  whether the residue is at that position of its sequence, is **not** checked.
  An id map made with a resolver that has the sequences does check this.
* A site without a localisation probability is not filtered; the number of
  such `ptm_id`s is `n_resolved_without_localization_prob`.
* The localisation probability of a site is its largest over the samples.
* Some exports name one protein for a shared peptide and do not list the
  others (FragPipe's site table is read this way): such a group cannot be seen.

### Canonical ids from ptmweave

[ptmweave](https://github.com/bibymaths/ptmweave) (0.2.1 or later) resolves
entry names, gene symbols and isoforms, and checks residues against the
sequence:

```console
ptmcurve entities --input data.csv --out entities.csv
ptmweave map entities.csv --key site_id -o idmap.csv
ptmcurve smooth --input data.csv --id-map idmap.csv --out bundle/
```

`entities` writes one row per site with its `site_id`, which `--key` carries
through `map`. `--id-map` joins on it, needs every site of the data exactly
once, and refuses a row whose `input` does not describe its site. Use the same
input for both commands. `status` other than `ok` leaves `ptm_id` empty
(`isoform`, `ambiguous_gene`, `residue_mismatch`; `unknown_to_resolver` when
ptmweave does not know a site ptmcurve could have written). Sites rejected for
a protein group or low localisation stay rejected: ptmweave is not told about
either. A residue that ptmweave could not check (no sequence in its table)
still gets its id.

### A hand-written id map

Otherwise an id map is CSV or TSV with `site_id` and any of `ptm_id`, `protein`, `gene`,
`residue`, `position`, `ptm`, `reason`. A row replaces everything known about
its site. An unknown column, a `site_id` that is not in the data, a repeated
`site_id` or columns that disagree with `ptm_id` are errors.

## Protein and mRNA layers

One bundle per layer. Give the layer as a long table whose `site_id` is the
protein or gene id and declare what it is:

```console
ptmcurve smooth --input protein.csv --entity-kind protein \
  --value-type log2-fc --time-unit h --out protein_bundle/
ptmcurve smooth --input mrna.csv --entity-kind transcript \
  --value-type log2-fc --time-unit h --out mrna_bundle/
```

`ptm_id`, `residue`, `position` and `ptm` are empty. For `protein`, `protein`
is filled when `site_id` (or the `protein` column) is an accession; an isoform
maps to its protein. For `transcript`, `gene` is filled only from a `gene`
column or an id map. The model is the same for every layer. Its validation and
benchmarks are on phosphosite data; calibration on protein or mRNA series has
not been measured.
