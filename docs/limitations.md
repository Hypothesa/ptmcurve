What this package does not do, and where its numbers need care.

# Data

* **Two or three points per series is very little.** The curve between two
  observations is mostly the prior: a smooth path of the chosen kernel (Matérn 5/2 by default) with the pooled
  length-scale. The bands say so. Read `constrained = false` as "the shape
  here is the model's, not the data's".
* **With only two time points, the length-scale is not identified.**
  - The pooled fit returns the centre of its prior on log ℓ (half the
    median span), whatever the data. On synthetic data whose true dynamics
    are faster than that, the 90 % band covers the true curve only 56–75 %
    of the time; for slower dynamics it is too wide.
  - `smooth` warns when no series has more than two time points.
  - With three or more points, ℓ is recovered and the bands are calibrated
    on well-specified data ([`crate::guide::validation`]).
* **Dynamics faster than the sampling interval are not recovered.** A short
  pulse between two time points pulls the pooled length-scale down. The
  curve then falls back to the series baseline between observations, where
  linear interpolation is closer to the truth. The bands stay wide, so the
  result is uncertain rather than wrong, but the mean curve is not a
  reconstruction of the pulse.
* **Fitted ℓ is long on sparse designs.** When the data support a
  length-scale longer than the experiment, curves are nearly straight.
  That is the data's answer, not an artefact.
  - The length-scale slider of `figures/curves.html` shows how much the data
    support other values of ℓ.
  - Fixing a shorter ℓ (`--fixed-hyper`) makes curves bend, but it
    overrides the evidence; report it as an assumption.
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
* **Real errors are heavier-tailed than Gaussian.** On the benchmark
  datasets, the 90 % predictive intervals cover 0.87–0.93 of held-out
  measurements, but the 50 % intervals cover 0.55–0.66. Read the 50 % band
  as conservative.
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

* **Benchmarks:** five public PRIDE time courses (PXD000293, PXD054441,
  PXD043370, PXD043599, PXD058852) plus a synthetic study with known true
  curves; see [`crate::guide::validation`]. Times come from the deposited
  metadata or the publication.
* **PXD000901 has no time axis.** It is a MaxQuant format check and a
  noise-calibration set (biological triplicates of unstimulated cell lines),
  never a smoothing or velocity benchmark. Earlier versions of this project
  attached 0/15/60 min to it; that was an assumption, not data.
* **No DIA-NN phospho time course** with a deposited site table has been
  found yet.
* **Fold-change datasets.** PXD043599 and PXD058852 are available only as
  the authors' pooled fold changes. Coverage cannot be assessed on them,
  and t0 is 0 by construction.
* **Technical replicates in PXD054441.** Each technical replicate is a
  single injection, so the technical level cannot be separated from the
  residual and is not fitted.
