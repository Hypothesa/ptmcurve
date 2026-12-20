# Subsample benchmark: results (2026-12-20)

Rerun of all five datasets after the hyperparameter-fit fix (commit 449225c:
multi-start L-BFGS, an unconverged fit is an error, never the starting
values). All earlier numbers were discarded. Raw output: `../results/`
(one JSON per run with every subset's hyperparameters and fit status, plus
the run log). Harness: `../harness` (`subsample`, `flat`, `convert`).

**Scoring.** For each subset of k training time points, the hyperparameters
are refitted on the training data only (pooled empirical Bayes), and every
held-out *interior* time point is predicted (no extrapolation). Unit = one
(series, held-out time, biological replicate); target = mean of that unit's
measurements. Coverage = share of units inside the central 50 % / 90 %
predictive interval (curve variance + replicate and residual noise, see
`subsample.rs`). Baselines: linear and PCHIP through the per-time means of
the training data. RMSE in log2 units. "n/a" = coverage not assessable
(pooled fold changes, no replicate spread).

**Fit status.** Every subset fit converged (gradient norm ≤ 1e-4; largest
5.2e-6), except 3 of 38 subsets on the as-deposited PXD043599 table, which
are reported as failed and left out of its pooled scores (see below).

## Summary

| Dataset / variant | k | subsets | units | RMSE GP | linear | PCHIP | cov 50 % | cov 90 % |
|---|---|---|---|---|---|---|---|---|
| PXD000293, sample-centred | 2 | 10 | 633,611 | 0.785 | 0.796 | 0.796 | 0.545 | 0.881 |
| | 3 | 16 | 973,022 | 0.757 | 0.778 | 0.806 | 0.590 | 0.912 |
| | 4 | 12 | 590,947 | 0.747 | 0.771 | 0.801 | 0.591 | 0.915 |
| PXD000293, raw | 2 | 10 | 633,611 | 0.956 | 0.981 | 0.981 | 0.586 | 0.918 |
| | 3 | 16 | 973,022 | 0.929 | 0.959 | 0.994 | 0.609 | 0.931 |
| | 4 | 12 | 590,947 | 0.915 | 0.946 | 0.976 | 0.611 | 0.931 |
| PXD054441, all sites, identity | 2 | 3 | 633,959 | 0.738 | 0.792 | 0.792 | 0.601 | 0.894 |
| | 3 | 2 | 331,451 | 0.700 | 0.752 | 0.749 | 0.654 | 0.923 |
| PXD054441, all sites, log warp (c = 10 min) | 2 | 3 | 633,959 | 0.726 | 0.792 | 0.792 | 0.617 | 0.903 |
| | 3 | 2 | 331,451 | 0.693 | 0.752 | 0.749 | 0.664 | 0.927 |
| PXD043370 (controls excluded) | 2 | 3 | 1,816,540 | 1.044 | 1.042 | 1.042 | 0.571 | 0.870 |
| | 3 | 2 | 908,320 | 1.022 | 1.040 | 1.076 | 0.612 | 0.895 |
| PXD043599 insulin, capped values missing | 2 | 5 | 178,041 | 0.561 | 0.516 | 0.516 | n/a | n/a |
| | 3 | 14 | 477,128 | 0.505 | 0.489 | 0.507 | n/a | n/a |
| | 4 | 19 | 538,003 | 0.464 | 0.480 | 0.503 | n/a | n/a |
| PXD043599 insulin, as deposited | 2 | 4 of 5 | 137,665 | 1.371 | 1.210 | 1.210 | n/a | n/a |
| | 3 | 13 of 14 | 451,979 | 1.304 | 1.165 | 1.180 | n/a | n/a |
| | 4 | 18 of 19 | 540,650 | 1.265 | 1.114 | 1.128 | n/a | n/a |
| PXD058852 no insulin | 2 | 2 | 20,763 | 0.258 | 0.253 | 0.253 | n/a | n/a |
| | 3 | 2 | 13,842 | 0.253 | 0.288 | 0.303 | n/a | n/a |

## What the numbers say

* **90 % intervals are close to nominal; 50 % intervals are too wide.**
  90 % coverage is 0.87–0.93 throughout (lowest: PXD043370 k = 2, 0.870,
  and PXD000293 centred k = 2, 0.881). 50 % coverage is 0.55–0.66, above
  0.50 everywhere: the errors are heavier-tailed than the Gaussian model
  assumes, so a band that is right at 90 % is too wide at 50 %.
* **Point accuracy: small gains over linear interpolation, growing with k.**
  The GP beats linear by 1–3 % (PXD000293) and 7–8 % (PXD054441). It is
  about equal on PXD043370 at k = 2, and worse than linear on the pooled
  insulin fold changes at k = 2 and 3 (0.561 vs 0.516; 0.505 vs 0.489). It
  is better at k = 4 (0.464 vs 0.480). PCHIP is never better than linear here.
* **With k = 2 the length-scale is set by the prior, not the data.** In
  every k = 2 subset the fitted ℓ equals half the training span (e.g.
  5.0 min for training times 0 and 10 min; 720 min for 0 and 1440 min),
  which is the centre of the prior on log ℓ. Two time points do not
  identify ℓ; the k = 2 curves are prior-shaped by construction.
* **Log time warp helps a little on the uneven PXD054441 grid** (0, 10, 45,
  1440 min): RMSE 0.726 vs 0.738 (k = 2), 0.693 vs 0.700 (k = 3), and
  coverage moves slightly up.
* **Sample centring (PXD000293)** lowers RMSE from 0.93–0.96 to 0.75–0.79
  for the GP and the baselines alike; it is a normalisation effect, not a
  smoother effect.
* **Replicate levels.** PXD000293 has both levels identified (biological;
  enrichment), but the fitted biological variance is small (0.01–0.19 in
  the k = 2 subsets) next to the residual (≈0.7 centred), and the enrichment variance is
  fitted at 0. In PXD054441 each technical replicate is one injection, so
  the technical level cannot be separated from the residual and is not
  fitted (`ReplicateLevels::detect`). PXD043370 is pooled (owner decision).

## PXD043599: capped fold changes

The deposited insulin sheet (`Figure 1e-g`) holds 3,741 values that are
exactly 100 or 0.01, the ratio limits of the quantification, not
measurements. As deposited, 3 of 38 subset fits fail (training times
[0, 30]; [0, 1, 60]; [0, 1, 2.5, 30]): every start ends with a gradient
norm between 8e-3 and 16 and ℓ heading to 0 or far beyond the span, and the
fit is reported as an error. The remaining subsets give RMSE 1.27–1.37 for
the GP against 1.11–1.21 for linear. With the capped values set to missing
(counted in the converter log), all 38 fits converge and RMSE drops to
0.46–0.56. Both runs are kept; the masked one is the meaningful one, and
masking is a choice about the data that the owner should confirm.

Caveats as before: t0 is 0 by construction (fold changes), donor pairing is
lost in the pooled values, and the sheet's site filtering is the authors'.

## Flat-series check (no invented dynamics)

Share of series whose 90 % curve band excludes 0 at some time after t0,
next to the share with a raw |log2 FC| ≥ 1 at some time (times 0, 2.5, 15,
60 min for all three; curves on observed times):

| Series | n | curve band excludes 0 | velocity band excludes 0 | raw ≥ 2-fold |
|---|---|---|---|---|
| PXD058852, no insulin (control) | 6,921 | 6.8 % | 0 % | 3.7 % |
| PXD043599, insulin, capped missing | 12,210 | 12.8 % | 0 % | 15.8 % |
| PXD043599, insulin, as deposited | 12,843 | 10.4 % | 0 % | 22.8 % |

On the control the smoother flags fewer series than three independent
pointwise 90 % tests would by chance (up to 27 %), and about half as many
as the insulin series: no sign that it invents dynamics in flat data.
No velocity band excludes 0 anywhere: with four time points velocity is
not resolved, which is the expected honest answer.

## PXD054441: protein-normalised phospho (benchmark-only)

Value = log2 site intensity − log2 protein MaxLFQ intensity of the same
sample (matched on cell line, ligand, time, biological and technical
replicate through the two design tables); sigma = SD of the protein term
from its technical-replicate pairs (pooled when a protein has fewer than 3
pairs); variances add with the GP noise. Not occupancy: true occupancy
needs the unmodified peptide.

**Matching** (`../results/PXD054441_protnorm_matching.json`): 17,314 of
25,098 sites kept; 7,784 dropped because their protein is not in the
proteome table; 0 dropped as ambiguous (no site maps to more than one
protein group). 206,890 values became missing because the protein value is
missing; one phospho sample has no proteome partner (proteome run 11597 is
excluded). Pooled protein SD 0.196 log2 (357,627 technical pairs); 844 of
6,152 protein groups use the pooled SD.

**Comparison on the same 17,314 sites, samples and missing values**
(`matched_uncorrected` = the plain log2 site intensities with exactly the
protein-normalised table's missing pattern):

| Variant | warp | k | RMSE GP | linear | GP vs linear | cov 50 % | cov 90 % |
|---|---|---|---|---|---|---|---|
| uncorrected (matched) | identity | 2 | 0.798 | 0.855 | −6.7 % | 0.605 | 0.894 |
| protein-normalised | identity | 2 | 0.840 | 0.903 | −7.0 % | 0.585 | 0.893 |
| uncorrected (matched) | identity | 3 | 0.756 | 0.813 | −7.0 % | 0.657 | 0.923 |
| protein-normalised | identity | 3 | 0.798 | 0.861 | −7.3 % | 0.640 | 0.923 |
| uncorrected (matched) | log | 2 | 0.784 | 0.855 | −8.3 % | 0.621 | 0.904 |
| protein-normalised | log | 2 | 0.826 | 0.903 | −8.5 % | 0.602 | 0.903 |
| uncorrected (matched) | log | 3 | 0.749 | 0.813 | −7.9 % | 0.648 | 0.927 |
| protein-normalised | log | 3 | 0.792 | 0.861 | −8.0 % | 0.648 | 0.927 |

Protein normalisation adds noise (absolute RMSE up by about 0.04 for every
method, consistent with the added protein term), leaves the GP's relative
gain over linear and its coverage essentially unchanged, and loses 31 % of
the sites. On these data it does not change how well curves are recovered;
whether it changes their *meaning* (removing protein-level changes, notably
at 24 h) is a biological question the benchmark cannot answer.

## Not covered

* No DIA-NN phosphoproteomics time course with a deposited site table
  (gap unchanged).
* Hierarchical (NUTS) mode is not benchmarked here; pooled mode only.
