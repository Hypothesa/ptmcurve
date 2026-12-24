# Experiment B: a noise variance per series (#18, 2026-12-24)

**Question** (from [STATS.md](STATS.md), "Decision on d0"): does a noise
variance per series, shrunk to the pooled one with a scaled inverse χ²
prior (Smyth's d0 and s0²), with the signal variance still pooled, give
better held-out coverage than the default of one pooled noise variance per
dataset?

**Answer: not as a replacement for the default.** On all three datasets
with replicate spread, the per-series noise narrows the bands by 10–21 %:
- **50 % coverage:** moves to nominal, from 0.55–0.66 to 0.46–0.59.
- **90 % coverage:** falls further below 0.90 at k = 2 (0.87–0.90 →
  0.82–0.84). At k = 3 and 4 it is mixed:
  - closer to 0.90 on PXD054441 k = 3 (0.927 → 0.912) and PXD000293
    k = 4 (0.915 → 0.898);
  - about as far on PXD000293 k = 3 (0.912 → 0.887);
  - further on PXD043370 k = 3 (0.895 → 0.878).

  Pooled over all k it is worse on every dataset, by 2.1–3.7 points of
  |coverage − 0.9|.
- **RMSE:** changes by −0.3 % to +0.4 %.

The option stays **opt-in** (`--noise per_series`); the default is
unchanged. Making it the default is the owner's decision.

Protocol: [RESULTS.md](RESULTS.md) (pooled refit on the k training times of
each subset, held-out interior times scored per biological unit, 50 % and
90 % central predictive intervals), with the arguments of `run_kernels.sh`
(Matérn 5/2). The per-series factors are estimated, like the hyperparameters,
from the **training** times of each subset only. Script:
[`../run_noise.sh`](../run_noise.sh). Raw output: `../results/noise/`
(reports, run logs, and the paired-bootstrap tables `<dataset>.md`). The
pooled runs reproduce RESULTS.md exactly; for PXD000293 the units, RMSE and
coverage of every k are identical. The two fold-change datasets
(PXD043599, PXD058852) have no replicate spread: there, B leaves every series
pooled by construction (factor 1), so they are not rerun.

Model (`ptmcurve::noise`, `docs/model.md`). Each series has a factor
λ_g on all its noise terms (σ_n², σ_b², σ_e²):
- **Estimate:** r_g = s_g² / E_pooled[s_g²], where s_g² is the variance
  of the biological-unit means within time.
- **Prior:** d0 and scale λ0² are Smyth's moment estimates over the r_g.
- **Factor:** λ_g = (d0 λ0² + d_g r_g) / (d0 + d_g).

The fitted priors over the subsets:

| dataset | d0 | λ0² |
|---|---|---|
| PXD000293, centred | 2.9–3.8 | 0.42–0.53 |
| PXD043370 | 1.9–2.4 | 0.24–0.33 |
| PXD054441, log warp | 2.2–2.3 | 0.32–0.34 |

## Results

| dataset | noise | k | units | RMSE | cov 50 % | cov 90 % | mean 90 % width |
|---|---|---|---|---|---|---|---|
| PXD000293, centred | pooled | 2 | 633,611 | 0.7852 | 0.545 | 0.881 | 2.330 |
| | per_series | 2 | | 0.7870 | 0.462 | 0.834 | 1.983 |
| | pooled | 3 | 973,022 | 0.7571 | 0.590 | 0.912 | 2.514 |
| | per_series | 3 | | 0.7578 | 0.526 | 0.887 | 2.237 |
| | pooled | 4 | 590,947 | 0.7474 | 0.591 | 0.915 | 2.491 |
| | per_series | 4 | | 0.7477 | 0.531 | 0.898 | 2.242 |
| PXD043370 (controls excluded) | pooled | 2 | 1,816,540 | 1.0436 | 0.571 | 0.870 | 2.686 |
| | per_series | 2 | | 1.0400 | 0.461 | 0.824 | 2.210 |
| | pooled | 3 | 908,320 | 1.0217 | 0.612 | 0.895 | 2.921 |
| | per_series | 3 | | 1.0196 | 0.541 | 0.878 | 2.573 |
| PXD054441, log warp (c = 10 min) | pooled | 2 | 633,959 | 0.7260 | 0.617 | 0.903 | 2.277 |
| | per_series | 2 | | 0.7292 | 0.488 | 0.842 | 1.793 |
| | pooled | 3 | 331,451 | 0.6932 | 0.664 | 0.927 | 2.454 |
| | per_series | 3 | | 0.6934 | 0.591 | 0.912 | 2.128 |

Paired bootstrap over series, all k, per_series minus pooled, with the 95 %
interval. The series of one protein are not independent, so the intervals
are optimistic.

| dataset | Δ\|cov50 − 0.5\| | Δ\|cov90 − 0.9\| | ΔRMSE |
|---|---|---|---|
| PXD000293, centred | −0.069 [−0.070, −0.067] | +0.021 [+0.017, +0.026] | +0.0009 [+0.0006, +0.0013] |
| PXD043370 | −0.072 [−0.075, −0.070] | +0.037 [+0.036, +0.038] | −0.0031 [−0.0033, −0.0029] |
| PXD054441, log warp | −0.110 [−0.111, −0.109] | +0.023 [+0.020, +0.025] | +0.0022 [+0.0019, +0.0025] |

## What the numbers say

* **The bands get narrower, and the 90 % band too narrow at k = 2.** The
  prior scale λ0² is 0.24–0.53, so the typical series gets less noise than
  the pool. The pooled ML noise sits near the mean of a heavy-tailed spread
  (d0 ≈ 2–4), while λ0² is near its typical value. Series with little
  replicate information are shrunk towards λ0², not towards 1.
* **50 % coverage is better everywhere.** The default's 50 % bands were too
  wide (RESULTS.md: "errors are heavier-tailed than the Gaussian model
  assumes"). Per-series noise moves the centre of the predictive
  distribution to the right width, and the tails go with it.
* **The plug-in factor ignores its own uncertainty.** With d_g = 2–12 and
  d0 ≈ 2–3, λ_g is uncertain. Its posterior is a scaled inverse χ² on
  d0 + d_g degrees of freedom, so the predictive of a held-out unit is
  closer to a Student-t than to a Gaussian with λ_g plugged in. That would
  widen the 90 % band and leave the 50 % band about where it is. This is a
  hypothesis for a follow-up (call it B-t); it was not built or tested here.
* **Point accuracy does not change** (|ΔRMSE| ≤ 0.4 %). The factor moves the
  curve only through the noise-to-signal ratio.

## Consequences

* The default stays pooled noise, and bundles without the option are
  unchanged (`tests/noise_per_series.rs`; a golden run against 0.5.1 is
  byte-identical).
* Under `--noise per_series`, `noise_sd`, `series.csv` `noise_factor` and
  `curves.csv` `sd` change, and the statistics are not computed (their null
  references assume the pooled noise; see [LLR_PVALUES.md](LLR_PVALUES.md)).
  `metadata.json` → `noise.mode` = `per_series` marks such a bundle. The
  format version stays 3, because a reader that checks the format version
  only accepts 2 and 3.
* Option C (a prior scale that trends with mean intensity) was not tried.
