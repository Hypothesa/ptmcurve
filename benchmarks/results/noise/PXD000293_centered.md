### PXD000293

18619 series; times [0.0, 5.0, 10.0, 20.0, 30.0, 60.0]; coverage assessable: True. Bootstrap: 2000 paired resamples of series, seed 20261220. Δ columns: variant minus Matérn 5/2, ml, with the 95 % paired-bootstrap interval; ** = the interval excludes 0. Series of one protein are not independent, so the intervals are optimistic.

Fit status and runtime:

| variant | subsets fitted / total (per k) | runtime (s) |
|---|---|---|
| Matérn 5/2, ml | k=2: 10/10, k=3: 16/16, k=4: 12/12 | 782 |
| Matérn 5/2, ml, noise per_series (opt-in) | k=2: 10/10, k=3: 16/16, k=4: 12/12 | 904 |

**k=2** (13896 series scored by every variant)

| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\|cov50−0.5\| | Δ\|cov90−0.9\| | ΔRMSE |
|---|---|---|---|---|---|---|---|
| Matérn 5/2, ml | 0.545 ± 0.002 | 0.881 ± 0.001 | 0.7852 ± 0.0046 | 2.330 | — | — | — |
| Matérn 5/2, ml, noise per_series (opt-in) | 0.462 ± 0.002 | 0.834 ± 0.001 | 0.7870 ± 0.0046 | 1.983 | -0.0063 [-0.0128, -0.0001] ** | +0.0475 [+0.0459, +0.0492] ** | +0.0018 [+0.0014, +0.0022] ** |

**k=3** (13896 series scored by every variant)

| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\|cov50−0.5\| | Δ\|cov90−0.9\| | ΔRMSE |
|---|---|---|---|---|---|---|---|
| Matérn 5/2, ml | 0.590 ± 0.002 | 0.912 ± 0.001 | 0.7571 ± 0.0043 | 2.514 | — | — | — |
| Matérn 5/2, ml, noise per_series (opt-in) | 0.526 ± 0.002 | 0.887 ± 0.001 | 0.7578 ± 0.0043 | 2.237 | -0.0646 [-0.0663, -0.0630] ** | +0.0002 [-0.0035, +0.0040] | +0.0007 [+0.0004, +0.0010] ** |

**k=4** (13896 series scored by every variant)

| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\|cov50−0.5\| | Δ\|cov90−0.9\| | ΔRMSE |
|---|---|---|---|---|---|---|---|
| Matérn 5/2, ml | 0.591 ± 0.002 | 0.915 ± 0.001 | 0.7474 ± 0.0043 | 2.491 | — | — | — |
| Matérn 5/2, ml, noise per_series (opt-in) | 0.531 ± 0.002 | 0.898 ± 0.001 | 0.7477 ± 0.0043 | 2.242 | -0.0600 [-0.0618, -0.0581] ** | -0.0123 [-0.0161, -0.0085] ** | +0.0004 [-0.0001, +0.0008] |

**all k** (13896 series scored by every variant)

| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\|cov50−0.5\| | Δ\|cov90−0.9\| | ΔRMSE |
|---|---|---|---|---|---|---|---|
| Matérn 5/2, ml | 0.577 ± 0.002 | 0.904 ± 0.001 | 0.7627 ± 0.0044 | 2.454 | — | — | — |
| Matérn 5/2, ml, noise per_series (opt-in) | 0.509 ± 0.002 | 0.875 ± 0.001 | 0.7637 ± 0.0044 | 2.165 | -0.0686 [-0.0704, -0.0670] ** | +0.0214 [+0.0173, +0.0256] ** | +0.0009 [+0.0006, +0.0013] ** |
