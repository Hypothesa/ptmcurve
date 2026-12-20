# Real-format fixtures

Every file here is an **unmodified copy** of a real export, fetched 2026-12-20.
The table gives its source (repository, path, commit or branch), the repository
licence, and the tool version where the file or a companion file records it.
Only the repository licence was checked, not the licence of the underlying raw
data (PRIDE). SHA-256 sums are listed so that any later change shows up.

| file | tool / kind | version | phospho | source | licence | sha256 (prefix) |
|---|---|---|---|---|---|---|
| `maxquant/deepflr_Phospho_STY_Sites.txt` | MaxQuant Phospho (STY)Sites.txt, no experiments | not recorded | yes (synthetic protein) | github.com/lmsac/DeepFLR `demo_data/Phospho_STY_Sites.txt` (main) | BSD-3-Clause | 55a50354 |
| `maxquant/galaxy_2.0.3.0_evidence.txt` | MaxQuant evidence.txt | 2.0.3.0 (`parameters.txt`) | no (BSA) | github.com/galaxyproteomics/tools-galaxyp `tools/maxquant/test-data/mqpar/txt/` (master) | MIT | c89dda0a |
| `maxquant/galaxy_2.0.3.0_parameters.txt` | MaxQuant parameters.txt (version evidence) | 2.0.3.0 | – | same directory | MIT | 02fe0606 |
| `fragpipe/combined_site_STY_79.9663.tsv` | FragPipe IonQuant site report | FragPipe 21–24 layout, not recorded | yes | github.com/prolfqua/prolfquappPTMreaders @5e866ce `inst/extdata/FP_combined_STY/` | MIT | 432d7104 |
| `fragpipe/pxd054441/STY_79.9663.tsv` | FragPipe site table without `Protein ID` (header + first 3 rows) | FragPipe 18/19.1 per the paper, not recorded | yes | PRIDE PXD054441 `STY_79.9663.tsv` (Maher et al. 2024) | CC0 (PRIDE) | d2efb370 |
| `spectronaut/Report_test.tsv` | Spectronaut PTM site report, Normal format | not recorded (SN 20 columns) | yes | prolfqua/prolfquappPTMreaders @5e866ce `inst/extdata/BGS_site/` | MIT | 9be1968a |
| `diann/pwiz_diann2.0_rep.parquet` | DIA-NN main report (parquet) | 2.0 (per the commit adding it) | no | github.com/ProteoWizard/pwiz `pwiz_tools/BiblioSpec/tests/inputs/diann2-parquet/rep.parquet` (master) | Apache-2.0 | 6ccbaf4a |
| `diann/alphabase_diann_1.8.1_report_head.tsv` | DIA-NN main report (tsv), first 100 rows, re-saved by pandas | 1.8.1 (file name) | no | github.com/MannLabs/alphabase `tests/integration/input_data/` (main) | Apache-2.0 | 5c916d12 |
| `pd/PXD051554_mini_PeptideGroups_pd2.4.txt` | Proteome Discoverer PeptideGroups | 2.4 | no | github.com/MassDynamics/pd-to-md-format-converter @1ffe436 `tests/data/PXD051554/` | data CC0 (PRIDE), repo Apache-2.0 | d9f7e685 |
| `pd/PXD059385_mini_PeptideGroups_pd3.1.txt` | Proteome Discoverer PeptideGroups | 3.1.0.638 | no | same repo, `tests/data/PXD059385/` | data CC0, repo Apache-2.0 | 0d22cb6e |
| `peaks/PrIntMap_PEAKS.db.peptides.H4.OptimizationHXMS.csv` | PEAKS Online DB peptides | not recorded | no | github.com/Champion-Lab/PrIntMap-R @4e91acf `example_data/` | MIT | 0490bf44 |
| `skyline/prp_mrm_Experiment14_20180725.csv` | Skyline report pivoted by isotope label | not recorded (2018) | no | github.com/ericminikel/prp_mrm @b61d883 `data/skyline/` | CC-BY-4.0 | 754a05af |
| `mztab/quantms_out.mzTab` | mzTab 1.0.0, OpenMS/TOPP export | OpenMS 2.8.0-pre | yes | galaxyproteomics/tools-galaxyp `tools/pmultiqc/test-data/quantms/out.mzTab` (master) | MIT | b805dc5f |

Tested locally, not vendored (too large):

- PRIDE PXD000901 `Phospho (STY)Sites.txt` (82 MB; MaxQuant variant with a
  `Contaminant` column; version not recorded). **No time axis, not a velocity
  dataset**: unstimulated ovarian cancer cell lines × 3 biological
  replicates, SILAC against a heavy spike-in standard (Creixell et al., Cell
  2015). It serves only as a MaxQuant format check and for calibrating the
  noise model from the triplicates. PRIDE describes five lines (Es2, Ovas,
  Ovise, Tov-21, Koc-7c); the table has 18 experiments with six prefixes
  (ES2, KOC7C, OVAS, OVISE, OVSAYO, TOV21, each `_1`–`_3`). The `OVSAYO`
  set is not explained by the PRIDE record and is left unresolved.
- PRIDE PXD000293 `combined/txt/Phospho (STY)Sites.txt` (90 MB, MaxQuant
  1.3.0.5 per `parameters.txt`, sha256 66a84129…), range-read out of
  `MaxQuant_output_Jurkat.zip` without downloading the archive. Detected as
  the `Contaminant` variant: 18,619 sites, 102 experiments.

## Gaps: no openly licensed real phospho file found

DIA-NN (main report, `phosphosites_90/99.tsv`, `site_report.parquet`),
Proteome Discoverer, PEAKS, Skyline (long report), MaxQuant evidence.txt with
phospho, FragPipe 25 `combined_site.tsv`, Spectronaut Run Pivot report. For these,
`tests/ingest.rs` uses small synthetic files that keep the verified column names.
A real phospho export for any of them is the most useful contribution.
