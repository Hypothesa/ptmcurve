# Speed (2026-12-22)

Measured with `cargo bench --bench smooth` ([`benches/smooth.rs`](../../benches/smooth.rs)),
0.4.0 (tag `v0.4.0`) and 0.5.0 side by side.

- **Date:** 2026-12-22.
- **Machine:** 2 × AMD EPYC 7451 (96 threads), Linux 7.0, rustc 1.100.1,
  release profile. A shared machine: the 1-minute load average was 15–38 when
  the four runs started.
- **Series:** each has 3 time points (0, 15, 60 min) with 3 replicates per
  time.
- **Parallelism:** the per-series work runs in parallel over the series
  (rayon), so wall times scale with the core count. The L-BFGS iterations
  themselves run one after another.

Two rounds, alternating 0.4.0 and 0.5.0. Each cell is criterion's estimate in
round 1 and round 2.

| operation | series | 0.4.0 | 0.5.0 |
|---|---|---|---|
| posterior: condition on 9 observations, predict 61 grid points | 1 | 109.3 / 109.5 µs | 109.3 / 109.3 µs |
| log marginal likelihood + gradient | 1 | 6.59 / 6.50 µs | 6.54 / 6.58 µs |
| `smooth`, fixed hyperparameters (61-point grid) | 1,000 | 12.1 / 12.2 ms | 12.0 / 12.1 ms |
| | 10,000 | 105 / 107 ms | 102 / 104 ms |
| | 100,000 | 863 / 879 ms | 911 / 871 ms |
| `smooth`, pooled empirical Bayes (3 starts, then smoothing) | 1,000 | 675 / 641 ms | 633 / 643 ms |
| | 10,000 | 3.63 / 3.61 s | 3.80 / 3.56 s |

The two versions do not differ beyond the spread between rounds.

The earlier version of this page (2026-12-20, rustc 1.95.0) gave 92.9 µs for
the single-series posterior. That value did not reproduce: 0.4.0 takes about
109 µs on the same machine now, and 108 µs when built with rustc 1.92. The
cause is not known (rustc 1.95.0 was not tried again).

The pooled hyperparameter fit dominates. Real data has more observations
per series. One `ptmcurve smooth` run on PXD000293 (MaxQuant, 18,619 sites
× 6 time points, up to 102 observations per series) took 46 s end to end (measured 2026-12-20):

- about 5 s to read the 90 MB site table;
- 38 s for the pooled fit;
- 3 s to smooth and write.
