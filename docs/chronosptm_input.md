# Long-table input from chronosptm

What ptmcurve needs from an exported long table. It is the general long-table
format; nothing in ptmcurve is specific to chronosptm, and ptmcurve does not
use chronosptm's API. Test: `tests/cli_identifiers.rs`
(`a_chronosptm_shaped_table_needs_no_flags`), on the invented fixture
`tests/fixtures/chronosptm_long.csv`.

One CSV or TSV file per layer, UTF-8, one row per measurement.

| column | required | content |
|---|---|---|
| `site_id` | yes | the series key: the canonical `ptm_id` for sites where possible; the protein or gene id for those layers |
| `condition` | yes | condition label |
| `replicate` | yes | biological replicate label |
| `time` | yes | a number; no positional columns |
| `value` | yes | a number on the declared scale; **empty when missing or imputed** |
| `value_type` | yes (or `--value-type`) | one value for the file: `log2_intensity`, `log2_ratio` or `log2_fc` |
| `time_unit` | yes (or `--time-unit`) | one value for the file: `s`, `min`, `h` or `d`; the bundle is written in minutes |
| `imputed` | no | `true` / `false`; a `true` row must have an empty `value` |
| `sigma` | no | known SD of the measurement, same scale as `value` |
| `tech_replicate` | no | technical replicate label |
| `ptm_id`, `protein`, `gene`, `residue`, `position`, `ptm` | no | identifiers; constant for a `site_id` |
| `protein_group` | no | non-empty when the site maps to several proteins (or list them in `protein`, `;`-separated) |
| `localization_prob` | no | 0–1; the largest per site is used |

Rules:

* **Any other column is an error.**
* Linear fold changes and intensity-with-baseline are not supported. Convert to
  log2 before export and declare the result; ptmcurve does not transform values.
* A log2 fold change declared as `log2_fc` is modelled with a zero mean, so it
  must be relative to the experiment's own reference.
* Keep missing rows (empty `value`) rather than dropping them: they are counted.
* Entity kind is not read from the file: pass `--entity-kind protein` or
  `--entity-kind transcript` for those layers.

```console
ptmcurve smooth --input phospho_long.csv --out phospho_bundle/
```
