# Subsample benchmark

Real time courses, subsampled to 2, 3 and 4 time points, scored on the
held-out ones (50 % / 90 % coverage, RMSE) against linear and PCHIP
interpolation. Times and designs come from the deposited metadata or the
publication; raw files are never reprocessed.

| Dataset | Tool | Times | Use |
|---|---|---|---|
| PXD000293 (de Graaf 2014) | MaxQuant 1.3.0.5 | 0, 5, 10, 20, 30, 60 min | full benchmark (primary) |
| PXD054441 (Maher 2024) | FragPipe 18/19.1 | 0, 10, 45 min, 24 h | full benchmark; time warp; protein-normalised phospho (benchmark-only variant) |
| PXD043370 (Oliinyk 2024) | Spectronaut 17.2 (authors' collapsed site matrix) | 1, 3, 6, 12 h | 2- and 3-point subsamples; controls excluded |
| PXD043599 (Turewicz 2025) | Proteome Discoverer 3.0 | 0, 1, 2.5, 5, 15, 30, 60 min | point accuracy only (pooled fold changes) |
| PXD058852 (Turewicz 2025, no insulin) | Proteome Discoverer 3.1 (PRIDE) | 0, 2.5, 15, 60 min | point accuracy only; flat-series check |

**Gap:** no DIA-NN phosphoproteomics time course with a deposited
quantified site table has been found yet.

**Not used:** PXD000901 has no time axis (unstimulated cell lines in
triplicate); it is a MaxQuant format check and noise-calibration set only.
Its table has six cell-line prefixes where PRIDE describes five: `OVSAYO`
is an undocumented sixth line, flagged and not resolved.

- `designs/`: one design table per dataset (`sample, condition, replicate,
  time, time_unit` plus optional `tech_replicate` and `exclude`; extra
  columns are annotation).
- `reports/`: provenance, design evidence and decisions per dataset;
  [`reports/RESULTS.md`](reports/RESULTS.md) has the scored results and
  [`reports/SYNTHETIC.md`](reports/SYNTHETIC.md) the synthetic recovery study
  (known true curves).
  [`reports/SPEED.md`](reports/SPEED.md) has run times.
- `results/`: raw output of every run (JSON + log).
