### PXD043599_masked

13196 series; times [0.0, 1.0, 2.5, 5.0, 15.0, 30.0, 60.0]; coverage assessable: False. Bootstrap: 2000 paired resamples of series, seed 20261220. Δ columns: variant minus Matérn 5/2 ml, with the 95 % paired-bootstrap interval; ** = the interval excludes 0. Series of one protein are not independent, so the intervals are optimistic.

Fit status and runtime:

| variant | subsets fitted / total (per k) | runtime (s) |
|---|---|---|
| Matérn 5/2, ml (default) | k=2: 5/5, k=3: 14/14, k=4: 19/19 | 165 |
| Matérn 3/2, ml | k=2: 5/5, k=3: 14/14, k=4: 19/19 | 160 |
| Matérn 7/2, ml | k=2: 5/5, k=3: 14/14, k=4: 19/19 | 150 |
| SE (reference, outside theory), ml | k=2: 5/5, k=3: 14/14, k=4: 19/19 | 141 |
| Matérn 5/2, closed_form (experimental) | k=2: 5/5, k=3: 14/14, k=4: 19/19 | 162 |

**k=2** (12217 series scored by every variant)

| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\|cov50−0.5\| vs 5/2 | Δ\|cov90−0.9\| vs 5/2 | ΔRMSE vs 5/2 |
|---|---|---|---|---|---|---|---|
| Matérn 5/2, ml (default) | n/a | n/a | 0.5607 ± 0.0068 | 1.052 | — | — | — |
| Matérn 3/2, ml | n/a | n/a | 0.5596 ± 0.0067 | 1.084 | n/a | n/a | -0.0012 [-0.0013, -0.0010] ** |
| Matérn 7/2, ml | n/a | n/a | 0.5567 ± 0.0067 | 0.917 | n/a | n/a | -0.0040 [-0.0042, -0.0038] ** |
| SE (reference, outside theory), ml | n/a | n/a | 0.5510 ± 0.0066 | 0.829 | n/a | n/a | -0.0097 [-0.0103, -0.0092] ** |
| Matérn 5/2, closed_form (experimental) | n/a | n/a | 0.5607 ± 0.0068 | 0.697 | n/a | n/a | +0.0000 [+0.0000, +0.0000] |

**k=3** (12217 series scored by every variant)

| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\|cov50−0.5\| vs 5/2 | Δ\|cov90−0.9\| vs 5/2 | ΔRMSE vs 5/2 |
|---|---|---|---|---|---|---|---|
| Matérn 5/2, ml (default) | n/a | n/a | 0.5051 ± 0.0054 | 1.264 | — | — | — |
| Matérn 3/2, ml | n/a | n/a | 0.5051 ± 0.0054 | 1.280 | n/a | n/a | -0.0000 [-0.0000, +0.0000] |
| Matérn 7/2, ml | n/a | n/a | 0.5051 ± 0.0054 | 1.257 | n/a | n/a | +0.0000 [-0.0000, +0.0000] |
| SE (reference, outside theory), ml | n/a | n/a | 0.5052 ± 0.0054 | 1.241 | n/a | n/a | +0.0001 [+0.0001, +0.0002] ** |
| Matérn 5/2, closed_form (experimental) | n/a | n/a | 0.5051 ± 0.0054 | 0.927 | n/a | n/a | +0.0000 [-0.0000, +0.0000] |

**k=4** (12217 series scored by every variant)

| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\|cov50−0.5\| vs 5/2 | Δ\|cov90−0.9\| vs 5/2 | ΔRMSE vs 5/2 |
|---|---|---|---|---|---|---|---|
| Matérn 5/2, ml (default) | n/a | n/a | 0.4641 ± 0.0047 | 1.451 | — | — | — |
| Matérn 3/2, ml | n/a | n/a | 0.4644 ± 0.0047 | 1.453 | n/a | n/a | +0.0003 [+0.0003, +0.0003] ** |
| Matérn 7/2, ml | n/a | n/a | 0.4640 ± 0.0047 | 1.450 | n/a | n/a | -0.0001 [-0.0001, -0.0001] ** |
| SE (reference, outside theory), ml | n/a | n/a | 0.4638 ± 0.0047 | 1.448 | n/a | n/a | -0.0003 [-0.0003, -0.0002] ** |
| Matérn 5/2, closed_form (experimental) | n/a | n/a | 0.4641 ± 0.0047 | 1.107 | n/a | n/a | +0.0000 [-0.0000, +0.0000] |

**all k** (12217 series scored by every variant)

| variant | cov 50 % (± SD) | cov 90 % (± SD) | RMSE (± SD) | mean 90 % width | Δ\|cov50−0.5\| vs 5/2 | Δ\|cov90−0.9\| vs 5/2 | ΔRMSE vs 5/2 |
|---|---|---|---|---|---|---|---|
| Matérn 5/2, ml (default) | n/a | n/a | 0.4960 ± 0.0054 | 1.317 | — | — | — |
| Matérn 3/2, ml | n/a | n/a | 0.4960 ± 0.0054 | 1.329 | n/a | n/a | -0.0001 [-0.0001, -0.0001] ** |
| Matérn 7/2, ml | n/a | n/a | 0.4953 ± 0.0054 | 1.293 | n/a | n/a | -0.0007 [-0.0008, -0.0007] ** |
| SE (reference, outside theory), ml | n/a | n/a | 0.4943 ± 0.0054 | 1.273 | n/a | n/a | -0.0017 [-0.0018, -0.0016] ** |
| Matérn 5/2, closed_form (experimental) | n/a | n/a | 0.4960 ± 0.0054 | 0.974 | n/a | n/a | +0.0000 [-0.0000, +0.0000] |

