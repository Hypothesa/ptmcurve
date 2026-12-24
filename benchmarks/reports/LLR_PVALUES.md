# LLR p-value histograms and the uniformity warning (#19, 2026-12-24)

**Question** (from [STATS.md](STATS.md), "Observations, not conclusions"):
many LLR p-value histograms on the real datasets trigger the uniformity
warning and rise towards p = 1 as well as p = 0. Why?

**Answer: the pooled noise model.** Residual variances differ between
series far more than one pooled noise level allows (Smyth's d0 = 2.3–3.3).
Under a pooled noise variance, a series that is quieter than the pool looks
flatter than the null reference expects, so its LLR p-value goes towards 1.
A series that is noisier than the pool has its noise read as signal, so its
p-value goes towards 0. Both effects are visible in the real data. A null
simulation with no signal at all reproduces the shape and the warning; it
does not reproduce the real fit. No change
was made to the statistics; nothing here changes an output.

Code:
- [`../llr/strata.py`](../llr/strata.py) reads the bundles of default
  `ptmcurve smooth` runs (real data).
- [`../llr/sim.py`](../llr/sim.py) writes the simulated tables and runs the
  `ptmcurve` binary on them (set `PTMCURVE_BIN`). Its output is in
  [`../llr/sim_output.txt`](../llr/sim_output.txt).

The statistics code path is the same as in 0.5.1.

## 1. Real data: p-values by the series' own replicate variance

These are default `ptmcurve smooth` runs with the statistics on:
- PXD043370 is the long table of [RESULTS.md](RESULTS.md) without the
  controls (113,648 series).
- PXD000293 is the deposited MaxQuant table with
  `designs/PXD000293.csv`. It is not sample-centred: the CLI has no
  centring, so the pooled noise variance is larger than in the benchmark.

The series with an LLR p-value and replicate degrees of freedom
(`stats.csv` `d_resid > 0`) are split into deciles of their replicate
variance `s2_resid`.

PXD043370 (pooled noise variance 0.558; Spearman(s2_resid, p_llr) = −0.50):

| decile of s2_resid | median s2_resid | share p < 0.1 | share p > 0.9 |
|---|---|---|---|
| 1 (quietest) | 0.034 | 0.097 | 0.300 |
| 2 | 0.071 | 0.149 | 0.208 |
| 3 | 0.113 | 0.189 | 0.162 |
| 4 | 0.166 | 0.230 | 0.123 |
| 5 | 0.237 | 0.268 | 0.093 |
| 6 | 0.330 | 0.325 | 0.077 |
| 7 | 0.463 | 0.383 | 0.053 |
| 8 | 0.666 | 0.476 | 0.033 |
| 9 | 1.009 | 0.601 | 0.016 |
| 10 (noisiest) | 1.931 | 0.799 | 0.006 |

PXD000293 (pooled noise variance 2.08; Spearman = −0.25) shows the same
pattern, less steep. The share of p > 0.9 falls from 0.172 to 0.043, and
the share of p < 0.1 rises from 0.109 to 0.425, from the quietest decile to
the noisiest.

The excess at p ≈ 1 comes almost entirely from the quiet deciles. In the
quietest decile of PXD043370, 30 % of p-values are above 0.9, three times
the uniform share. The real data cannot separate this from biology:
changing sites might also be noisier. Hence the simulation.

## 2. Null simulation: no signal, only the noise spread

The simulation uses 20,000 flat series (constant 7.0, no curve) on the
PXD043370 design: 1, 3, 6 and 12 h, four independent replicates. The noise
variance of series g is 0.5583 · λ_g, the pooled noise of the real fit.
There are three cases:

* **equal_fixed**: λ_g = 1, with the hyperparameters fixed at the real fit
  (ℓ = 122.5 min, σ_f² = 0.2913, σ_n² = 0.5583).
* **spread_fixed**: λ_g ~ scaled inverse χ²(d0 = 2.295, scale 0.3231),
  the spread fitted on PXD043370 by `--noise per_series` (its d0 equals the
  moderated statistics' d0 there), with the same fixed hyperparameters.
* **spread_fitted**: the same λ_g, with the hyperparameters refitted by the
  default pooled fit, as in a real run.
* **spread_mean1_fixed** and **spread_median1_fixed**: the same λ_g divided
  by their mean or their median. These cases separate the spread from the
  level. The fitted spread has median ≈ 0.44 and a heavy right tail, so in
  spread_fixed most series are quieter than the fixed pooled noise.

| case | p_llr histogram, % per bin of 0.1 | share p < 0.05 | uniformity warning | quietest 10 %: p > 0.9 / p < 0.1 | noisiest 10 %: p > 0.9 / p < 0.1 |
|---|---|---|---|---|---|
| equal_fixed | 10.4 9.6 9.8 10.5 9.7 10.3 9.7 9.9 9.9 10.2 | 0.051 | no | 0.095 / 0.110 | 0.099 / 0.097 |
| spread_fixed | 11.7 3.9 3.5 4.3 4.7 5.8 7.2 10.1 15.4 33.5 | 0.091 | yes (a bin 133 % off) | 0.853 / 0.000 | 0.011 / 0.725 |
| spread_fitted | 4.6 3.0 4.0 5.0 6.0 8.9 11.7 14.0 16.9 25.8 | 0.033 | yes (a bin 67 % off) | 0.504 / 0.000 | 0.041 / 0.345 |
| spread_mean1_fixed | 5.8 2.1 1.9 2.6 3.0 4.1 5.4 8.3 14.4 52.5 | 0.045 | yes (a bin 210 % off) | 0.977 / 0.000 | 0.036 / 0.497 |
| spread_median1_fixed | 24.3 6.7 6.0 6.6 6.7 6.8 7.9 8.7 11.0 15.3 | 0.195 | yes (a bin 53 % off) | 0.524 / 0.000 | 0.004 / 0.868 |

With equal noise the LLR p-values are uniform, as the gate requires
([STATS.md](STATS.md), step 7). Adding only the real data's spread of noise
variances, with no signal anywhere, produces the shape seen on the real
data: a peak at 1 from the quiet series, a peak at 0 from the noisy ones,
and the warning.

This does not depend on where the pooled level sits. With the factors
rescaled to mean 1 or median 1, the quietest series still go to p ≈ 1 and
the noisiest to p ≈ 0. The level only decides which peak is larger: at mean
1 most series are quieter than the pool, so p ≈ 1 dominates; at median 1
the noisy tail dominates and 19 % of the null series have p < 0.05.

When the pooled fit absorbs the spread (spread_fitted), it raises σ_n² to
1.03 and the length-scale to 47 h, against 0.558 and 2.0 h in the real fit.
Fewer series are then called (3.3 % at 0.05 with no signal), and the excess
at p = 1 grows. So the simulation reproduces the shape and the warning, not
the real fit: real series also carry signal, which this null has none of.

## Conclusion

* **Cause:** heteroscedastic series under a pooled noise variance. The
  null reference of each design pattern is right for a series at the pooled
  noise level, and too wide or too narrow for the others. The U shape and
  the warning follow; the warning is doing its job.
* **What the simulation rules out for this design:** the reference sample
  itself. With equal noise, the same Matérn 5/2 reference (B = 9999)
  gives uniform p-values. Other kernels and other reference sizes were not
  varied here. At equal noise they are covered by the gate
  ([STATS.md](STATS.md), step 7). PXD043370 has no replicate levels, so the
  nested noise model cannot be the cause there.
* **Consequence for users:** an LLR p-value near 1 marks a series quieter
  than the pool, not a "very null" one. Under heteroscedasticity, q-values
  from the LLR are conservative for quiet series and anti-conservative for
  noisy ones. The moderated F already uses each series' own variance
  (shrunk), so it does not have this problem in the same way.
* **Related:** a noise variance per series (#18) is the matching model.
  `--noise per_series` (opt-in, 2026-12-24) estimates it, but the
  statistics are switched off under that option. Testing the LLR under
  per-series noise needs null references per series, or per noise factor,
  instead of per design pattern. That is not built; it is the next step if
  the LLR is to be kept under that option.
