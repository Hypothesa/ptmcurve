# Speed (2026-12-20)

Measured with `cargo bench --bench smooth` ([`benches/smooth.rs`](../../benches/smooth.rs)).

- **Machine:** 2 × AMD EPYC 7451 (96 threads), rustc 1.95.0, release
  profile.
- **Series:** each has 3 time points (0, 15, 60 min) with 3 replicates per
  time.
- **Parallelism:** the per-series work runs in parallel over the series
  (rayon), so wall times scale with the core count. The L-BFGS iterations
  themselves run one after another.

The table gives criterion's median, with the 95 % interval of the median
in brackets.

| operation | series | time |
|---|---|---|
| posterior: condition on 9 observations, predict 61 grid points | 1 | 92.9 µs [92.9, 93.0] |
| log marginal likelihood + gradient | 1 | 6.27 µs [6.26, 6.28] |
| `smooth`, fixed hyperparameters (61-point grid) | 1,000 | 11.4 ms [11.1, 11.9] |
| | 10,000 | 98.7 ms [94.9, 104.7] |
| | 100,000 | 835 ms [812, 862] |
| `smooth`, pooled empirical Bayes (3 starts, then smoothing) | 1,000 | 616 ms [612, 620] |
| | 10,000 | 3.36 s [3.30, 3.43] |

The pooled hyperparameter fit dominates. Real data has more observations
per series. One `ptmcurve smooth` run on PXD000293 (MaxQuant, 18,619 sites
× 6 time points, up to 102 observations per series) took 46 s end to end:

- about 5 s to read the 90 MB site table;
- 38 s for the pooled fit;
- 3 s to smooth and write.
