# Synthetic recovery (2026-12-20)

The subsample benchmark ([RESULTS.md](RESULTS.md)) scores predictions
against noisy held-out measurements. Here the true curve is known, so the
50 % and 90 % bands are checked as bands for the **curve itself**.

- **Harness:** `../harness/src/bin/synthetic.rs`
  (`synthetic --n 2000 --out benchmarks/results/synthetic.json`, seed 1).
- **Raw output:** `../results/synthetic.json` and `synthetic.log`.

## Set-up

- **Series:** 2,000 per configuration.
- **Baseline:** each series gets a random baseline from N(20, 2²).
- **Measurements:** 3 replicates per time point, Gaussian noise with variance 0.1.
- **Truths:**
  - `gp(ℓ)`: drawn from the model itself (Matérn 5/2, σf² = 1), with
    ℓ = 5, 15 or 60 min. This is the well-specified case.
  - `sigmoid`: a saturating rise. Amplitude 1.5·N(0, 1), midpoint
    uniform on 5–25 min, scale 3 min.
  - `transient`: a rise-and-decay pulse a·(t/τ)·e^(1−t/τ), with τ
    uniform on 3–15 min. Not a GP draw, so the model is misspecified.
- **Designs:** time points within 0–60 min:
  - 2 points: 0, 60;
  - 3 points: 0, 15, 60;
  - 4 points: 0, 5, 15, 60;
  - 6 points: 0, 5, 10, 20, 30, 60.
- **Fitting:** exactly as `ptmcurve smooth` does (pooled empirical
  Bayes, constant mean). All 20 fits converged; the largest gradient norm
  was 6.5e-7.
- **Scoring:** on 61 grid points over 0–60 min, inside each series'
  observed range. Coverage = share of grid points whose true value lies
  inside the band. RMSE is against the true curve; "linear" interpolates
  the per-time means.

## Results

| truth | design (min) | fitted ℓ | cov 50 % | cov 90 % | RMSE GP | RMSE linear |
|---|---|---|---|---|---|---|
| gp(ℓ=5) | 0, 60 | 30.00 | 0.250 | 0.555 | 1.171 | 1.157 |
| gp(ℓ=5) | 0, 15, 60 | 6.02 | 0.470 | 0.870 | 0.957 | 1.014 |
| gp(ℓ=5) | 0, 5, 15, 60 | 5.04 | 0.502 | 0.901 | 0.902 | 0.965 |
| gp(ℓ=5) | 0, 5, 10, 20, 30, 60 | 4.91 | 0.497 | 0.899 | 0.741 | 0.788 |
| gp(ℓ=15) | 0, 60 | 30.00 | 0.354 | 0.745 | 0.857 | 0.855 |
| gp(ℓ=15) | 0, 15, 60 | 15.45 | 0.491 | 0.895 | 0.658 | 0.661 |
| gp(ℓ=15) | 0, 5, 15, 60 | 14.99 | 0.501 | 0.901 | 0.630 | 0.642 |
| gp(ℓ=15) | 0, 5, 10, 20, 30, 60 | 14.79 | 0.508 | 0.908 | 0.377 | 0.392 |
| gp(ℓ=60) | 0, 60 | 30.00 | 0.662 | 0.973 | 0.276 | 0.276 |
| gp(ℓ=60) | 0, 15, 60 | 65.58 | 0.487 | 0.890 | 0.196 | 0.202 |
| gp(ℓ=60) | 0, 5, 15, 60 | 60.75 | 0.493 | 0.895 | 0.193 | 0.204 |
| gp(ℓ=60) | 0, 5, 10, 20, 30, 60 | 58.17 | 0.508 | 0.904 | 0.135 | 0.159 |
| sigmoid | 0, 60 | 30.00 | 0.656 | 0.945 | 0.503 | 0.499 |
| sigmoid | 0, 15, 60 | 20.83 | 0.683 | 0.946 | 0.321 | 0.343 |
| sigmoid | 0, 5, 15, 60 | 21.17 | 0.677 | 0.944 | 0.315 | 0.336 |
| sigmoid | 0, 5, 10, 20, 30, 60 | 22.71 | 0.601 | 0.929 | 0.173 | 0.158 |
| transient | 0, 60 | 30.00 | 0.262 | 0.515 | 0.761 | 0.773 |
| transient | 0, 15, 60 | 2.75 | 0.791 | 0.957 | 0.456 | 0.416 |
| transient | 0, 5, 15, 60 | 0.93 | 0.769 | 0.979 | 0.456 | 0.259 |
| transient | 0, 5, 10, 20, 30, 60 | 3.78 | 0.768 | 0.979 | 0.280 | 0.176 |

Coverage at grid points strictly between observation times differs from
the overall coverage by at most 0.03 (see the JSON).

## What this shows

* **With 3 or more time points and a well-specified model, the bands are
  calibrated and ℓ is recovered.**
  - Fitted ℓ: 6.0, 15.5 and 65.6 for true ℓ of 5, 15 and 60 at three
    points, and within 3 % of the truth at four or six points.
  - Coverage: 0.47–0.51 for the 50 % band and 0.87–0.91 for the 90 % band.
  - Point accuracy: the GP mean beats linear interpolation in all nine
    of these configurations, by 0.5–16 %.
* **With 2 time points, ℓ is not identified, and the bands are only as good
  as the prior.**
  - The fitted ℓ is 30 min (half the span, the centre of the prior on
    log ℓ) whatever the truth.
  - If the truth is faster than that (ℓ = 5 or 15), the 90 % band covers the
    true curve only 56 % and 75 % of the time.
  - If it is slower (ℓ = 60), the bands are too wide (0.97).
  - A pulse that is back near baseline at both time points is invisible
    (`transient` at 0 and 60 min). The fitted signal variance is then
    near 0, and the 90 % band covers the truth only 52 % of the time.
  - The GP mean is no better than linear interpolation at 2 points.
  - `ptmcurve smooth` now warns when no series has more than 2 time points.
* **A misspecified saturating rise is handled conservatively.** Coverage is
  above nominal (0.60–0.68 and 0.93–0.95). RMSE is within 10 % of linear
  interpolation: better at 3–4 points, slightly worse at 2 and 6.
* **Short pulses between sparse time points are not recovered.**
  - With the `transient` truth, the pooled ℓ collapses to 0.9–3.8 min at
    3 or more points.
  - Between observations, the mean then falls back to the series
    baseline. Linear interpolation is clearly better (RMSE 0.26 vs 0.46 at
    4 points; 0.18 vs 0.28 at 6).
  - At 3 or more points the bands stay wide enough (90 % coverage
    0.96–0.98), so the result is uncertain but not overconfident.
  - Dynamics faster than the sampling interval cannot be recovered by any
    smoother. The bands say so; the mean curve does not.

## Relation to the real-data results

On real data the 90 % predictive intervals cover 0.87–0.93 of held-out
measurements, and the 50 % intervals 0.55–0.66
([RESULTS.md](RESULTS.md)). The well-specified synthetic case is close to
nominal at both levels. So the heavier tails on real data most likely come
from the data rather than from the curve bands: outlying measurements and
non-Gaussian noise. This is an inference, not something the synthetic
study tests.
