### PXD054441

225882 series; times [0.0, 10.0, 45.0, 1440.0]; coverage assessable: True. Bootstrap: 2000 paired resamples of series, seed 20261220. Δ columns: variant minus Matérn 5/2, ml, with the 95 % paired-bootstrap interval; ** = the interval excludes 0. Series of one protein are not independent, so the intervals are optimistic.

Fit status and runtime:

| variant | subsets fitted / total (per k) | runtime (s) |
|---|---|---|
| Matérn 5/2, ml | k=2: 3/3, k=3: 2/2 | 79 |
| Matérn 5/2, ml, noise per_series (opt-in) | k=2: 3/3, k=3: 2/2 | 74 |

**k=2** (74948 series scored by every variant)

| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\|cov50−0.5\| | Δ\|cov90−0.9\| | ΔRMSE |
|---|---|---|---|---|---|---|---|
| Matérn 5/2, ml | 0.617 ± 0.001 | 0.903 ± 0.001 | 0.7260 ± 0.0024 | 2.277 | — | — | — |
| Matérn 5/2, ml, noise per_series (opt-in) | 0.488 ± 0.001 | 0.842 ± 0.001 | 0.7292 ± 0.0024 | 1.793 | -0.1045 [-0.1084, -0.1006] ** | +0.0548 [+0.0524, +0.0573] ** | +0.0031 [+0.0028, +0.0035] ** |

**k=3** (74948 series scored by every variant)

| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\|cov50−0.5\| | Δ\|cov90−0.9\| | ΔRMSE |
|---|---|---|---|---|---|---|---|
| Matérn 5/2, ml | 0.664 ± 0.001 | 0.927 ± 0.001 | 0.6932 ± 0.0022 | 2.454 | — | — | — |
| Matérn 5/2, ml, noise per_series (opt-in) | 0.591 ± 0.001 | 0.912 ± 0.001 | 0.6934 ± 0.0022 | 2.128 | -0.0730 [-0.0743, -0.0715] ** | -0.0152 [-0.0162, -0.0143] ** | +0.0003 [+0.0001, +0.0004] ** |

**all k** (74948 series scored by every variant)

| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\|cov50−0.5\| | Δ\|cov90−0.9\| | ΔRMSE |
|---|---|---|---|---|---|---|---|
| Matérn 5/2, ml | 0.633 ± 0.001 | 0.912 ± 0.001 | 0.7149 ± 0.0024 | 2.338 | — | — | — |
| Matérn 5/2, ml, noise per_series (opt-in) | 0.523 ± 0.001 | 0.866 ± 0.001 | 0.7171 ± 0.0024 | 1.908 | -0.1098 [-0.1112, -0.1085] ** | +0.0225 [+0.0202, +0.0247] ** | +0.0022 [+0.0019, +0.0025] ** |
