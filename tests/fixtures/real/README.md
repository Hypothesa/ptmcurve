# Real-format fixtures

Each file is an unmodified copy (or a header-preserving row subset, stated below)
of a real export, with its source, commit/branch, licence and the tool version
when the file or its companion records it. Only the repository licence was
checked, not the licence of the underlying raw data.

| file | tool / kind | version | source | licence |
|---|---|---|---|---|
| `maxquant/deepflr_Phospho_STY_Sites.txt` | MaxQuant Phospho (STY)Sites.txt, label-free, no experiments | not recorded | https://github.com/lmsac/DeepFLR `demo_data/Phospho_STY_Sites.txt` (branch main, fetched 2026-12-20) | BSD-3-Clause (repo `LICENSE.txt`) |
| `maxquant/galaxy_2.0.3.0_evidence.txt` | MaxQuant evidence.txt | 2.0.3.0 (`parameters.txt`) | https://github.com/galaxyproteomics/tools-galaxyp `tools/maxquant/test-data/mqpar/txt/evidence.txt` (branch master, fetched 2026-12-20) | MIT (repo `LICENSE`) |
| `maxquant/galaxy_2.0.3.0_parameters.txt` | MaxQuant parameters.txt (version evidence) | 2.0.3.0 | same directory | MIT |

PRIDE PXD000901 `Phospho (STY)Sites.txt` (variant with a `Contaminant` column) was
tested locally but is not vendored: it is 82 MB.
