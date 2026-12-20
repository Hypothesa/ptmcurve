What this package does not do, and where its numbers need care.

# Data

* **Two or three points per series is very little.** The curve between two
  observations is mostly the prior: a smooth Matérn 5/2 path with the pooled
  length-scale. The bands say so. Read `constrained = false` as "the shape
  here is the model's, not the data's".
* **Velocity is a by-product.** With 2–3 points, df/dt is weakly identified.
  Its SD is honest under the model, but the model's smoothness assumption
  carries most of the weight.
* **Pooling assumes the series share a time scale.** The default pooled mode
  fits one length-scale per dataset. Fast and slow responders are then
  smoothed alike. The hierarchical mode relaxes this, at the cost of
  sampling.
* **Missing values are treated as missing at random.** Values below the
  detection limit are informative, and a model that treated them that way
  would be more accurate. This package does not model censoring.
* **No normalisation.** Values come in on the tool's scale (log2 of the
  reported quantity). Between-run normalisation, batch correction and
  protein-level correction (occupancy vs abundance) belong upstream.

# Ingestion

* **Peptide-level site IDs.** Several exports have no verified protein
  coordinate per modification: MaxQuant evidence.txt, the DIA-NN main report,
  PEAKS, Skyline and mzTab. Their `site_id` is
  `<protein>|<peptide>|<residue><position in peptide>`, so the same protein
  site seen in two peptides gives two series. Prefer the site-level exports
  (MaxQuant Sites, FragPipe/IonQuant site report, Spectronaut PTM site
  report, DIA-NN `phosphosites_*.tsv`, Proteome Discoverer PeptideGroups).
* **Localisation probabilities are carried, not filtered.** No probability
  threshold is applied. Filter the canonical table if your analysis needs one.
* **Untested phospho paths.** No openly licensed real phospho export was
  found for DIA-NN, Proteome Discoverer, PEAKS, Skyline, or MaxQuant
  evidence.txt. Their phospho parsing is tested on synthetic files with the
  verified headers only (see `tests/fixtures/real/README.md`).
* **Refused layouts.** Spectronaut Run Pivot, Skyline isotope-label pivot,
  FragPipe 25 `combined_site.tsv`, DIA-NN `site_report.parquet` and mzTab
  from software other than OpenMS are not read.
* **Sum over precursors.** Long precursor-level reports are summed per site
  and sample in linear space before log2. This mirrors MaxQuant's site
  tables, but it is not the tool's own site quantification.

# Model

* **Gaussian noise on log2 values**, homoscedastic apart from the optional
  known per-observation SD. Intensity-dependent variance is not modelled.
* **Stationary kernel.** Responses that are fast early and slow late fit
  poorly on a linear time axis. The log-time warp helps; choose it before
  looking at the results.
* **Nested replicate noise is pooled-mode only.** Hierarchical (NUTS) mode
  refuses designs with several measurements per (time, replicate).
* **Conditions are independent.** No information is shared between the
  curves of one site in different conditions, beyond the shared
  hyperparameters.
* **No mechanistic or network model**, and no unified time grid across
  datasets. Both are out of scope by design.

## Real data used for validation

* **PXD000901 has no time axis.** It is a MaxQuant format check and a
  noise-calibration set (biological triplicates of unstimulated cell lines),
  never a smoothing or velocity benchmark. Earlier versions of this project
  attached 0/15/60 min to it; that was an assumption, not data.
* **Smoothing and velocity are benchmarked only on real time courses** whose
  times come from the deposited metadata or the publication: PXD000293
  (MaxQuant), PXD054441 (FragPipe) and PXD043370 (Spectronaut). No DIA-NN
  phospho time course with a deposited site table has been found yet.
