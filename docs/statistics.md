# Statistics

Every `ptmcurve smooth` run also writes statistics (`stats.csv`,
`contrasts.csv`, and a `statistics` section in `metadata.json`). They are
additive: the smoothing numbers (`mean`, `sd`, `velocity_mean`,
`velocity_sd`) are the same with or without them. Opt out with
`--no-stats` (library: `StatsOptions::disabled()`).

## Principles

1. **Two kinds of output, never mixed.**
   - **Type A**: p-values, each with a stated reference distribution and
     assumptions. Columns: `llr`, `p_llr`, `q_llr`, and where replicates
     exist `mod_f`, `p_mod_f`, `q_mod_f`, `mod_t`, `p_mod_t`, `q_mod_t`.
   - **Type B**: Bayesian posterior probabilities from the GP at the pooled
     hyperparameters. Columns: `contrast_mean`, `contrast_sd`, `p_gt0`,
     `p_lt0`, `lo95`, `hi95`, `bfdr`, `p_velocity_gt0`.
2. **No per-time-point p-values from a GP posterior.** Per-time results are
   contrasts (type B) or, where replicates exist, moderated t (type A).
3. **One kernel per run, chosen before testing.** Choose the kernel on
   held-out score (see the benchmarks), not on p-values. Statistics are
   reported for that one run. Never combine kernels, and never pick the
   kernel that gives the best p-values.
4. **Additive.** Statistics do not change the noise model, the
   hyperparameter fit or any smoothing number. What changes with 0.4.0 is
   the default output: two more files and the bundle format (see the
   CHANGELOG).

## Standing rule: the statistics gate

Statistics are on by default for every run. Every new kernel, every change
to the likelihood, noise model, hyperparameter fit or data handling, every
new dataset adapter, and every release must pass the statistics gate before
it is merged or released:

- null calibration of the log-likelihood ratio, for every kernel;
- coverage of the contrast intervals;
- correctness of the null cache;
- the real-data summary.

The gate iterates over every `KernelKind` variant; a new variant that the
gate does not cover fails to compile. The commands are in `RELEASING.md`.

The calibration test gives every simulated no-signal series its **own**
reference sample (B = 9999, seeds recorded in the test). A run shares one
simulated reference between all series of a design pattern, which keeps the
statistics fast. Each of those p-values is valid, but they are not
independent: they share that one sample's Monte Carlo error, so a
one-sample Kolmogorov–Smirnov test of their uniformity does not apply. On a
dataset where one pattern covers almost every series it fails by chance for
some seeds, although the p-values are correct. The gate therefore tests the
method with independent references; it reports the shared-reference path
over 20 seeds for information only, and checks that the shared (cached)
reference gives exactly the p-values of an uncached simulation.

## Site-level log-likelihood ratio (type A)

For each series with at least 2 distinct times,

\\[ \mathrm{llr} = \log p(y \mid \mathrm{GP}, \hat\theta) - \log p(y \mid \mathrm{null}), \\]

at the pooled hyperparameters \\(\hat\theta\\). The null has no curve: the same
noise (residual, known per-observation variances, biological and technical
replicate terms) and, for the constant mean, the same flat-prior baseline,
integrated out by the same formula. Both models use the same parameter and
the same flat measure for the baseline, so the improper-prior constant
cancels exactly in the ratio.

**Calibration.** The p-value is \\((1 + \\#\\{\mathrm{llr}_{\rm sim} \ge \mathrm{llr}\\})/(B + 1)\\)
over \\(B\\) (default 9999) simulations from the null at the pooled noise, with
the same times, known variances and replicate structure. Hyperparameters
stay fixed at the pooled fit; they are not refitted per simulation. The null
depends on a series only through this design pattern (for the constant mean
the statistic does not depend on the baseline), so it is simulated once per
pattern and shared. Each pattern's seed is derived from the run seed and the
pattern; the run seed is recorded.

Under the null the statistic is \\(c + \tfrac12\sum_i \lambda_i w_i^2\\) with
\\(w \sim \mathcal N(0, I)\\) and \\(\lambda\\) the eigenvalues of
\\(L_0^\top(P_0 - P_1)L_0\\) (\\(K_0 = L_0L_0^\top\\) the noise covariance, \\(P\\)
as in the model guide); the simulation draws \\(w\\) directly.

**Assumptions.** The pooled noise is right for every series; series are
independent (sites of one protein are not); the hyperparameters were
estimated from the same data, which the reference distribution ignores.
Series with exactly 2 distinct times are tested but flagged `low_power`;
with fewer than 2 the statistics are empty.

**Origin.** The log-ratio of the marginal likelihoods of a GP and a
noise-only model is from Kalaitzis & Lawrence (2011). They used it only to
*rank* profiles (judged by ROC curves; it is never turned into a p-value),
with hyperparameters optimised per profile, a squared-exponential kernel,
the noise-only model's variance fixed at the profile's sample variance, and
simulated profiles of 11 time points. The simulated calibration, the
pooled hyperparameters and the shared noise of both models are this
package's own.

## Contrasts and velocity (type B)

For each series with at least 2 distinct times, and each of its distinct
observed times \(t \ne t_{\rm ref}\):

\[ \Delta(t) = f(t) - f(t_{\rm ref}),\qquad
\operatorname{sd} = \sqrt{C_{tt} + C_{rr} - 2C_{tr}}, \]

with \(C\) the posterior covariance of \((f(t), f(t_{\rm ref}))\) at the pooled
hyperparameters, including the term of the integrated constant mean.
Reported: the mean, the SD, \(P(\Delta > 0) = \Phi(m/s)\), \(P(\Delta < 0)\),
and the central 95 % interval \(m \pm 1.96\,s\). The default
\(t_{\rm ref}\) is each series' earliest observed time; `--ref-time` sets one
reference for all series. When the reference lies outside a series' observed
range the contrasts are left empty (no extrapolation).

**Velocity.** \(P(df/dt > 0)\) at each observed time, from the velocity
mean and SD of the same posterior. It is pointwise: it says nothing about
the sign over an interval.

**Bayesian FDR.** Within one family (all contrasts of one condition), sort
by \(pd = \max(P_{>0}, P_{<0})\), descending; `bfdr` of a contrast is the
mean of \(1 - pd\) over the contrasts ranked at or above it. It is the
expected share of wrong signs among those contrasts **if the pooled prior
is right**; it is not a frequentist error rate.

These are posterior probabilities. They are calibrated when the GP prior at
the pooled hyperparameters describes the data (checked by simulation in the
gate); they are not p-values.

## Moderated t and F (type A, only with replicates)

Where a series has within-time replicates, the classical cell-means model
(one mean per time point) gives a test that does not use the GP. The
measurements of one biological unit (same time and replicate) are first
averaged, so technical repeats are not counted as replicates. With \(b_t\)
units at time \(t\), \(d_g = \sum_t (b_t - 1)\) and \(s_g^2\) the residual
variance of the unit means around their time means.

The variances are moderated as in Smyth (2004): \(d_0\) and \(s_0^2\) are
estimated from every series with \(d_g > 0\) by Smyth's closed-form moment
estimators (moments of \(\log s_g^2\), inverse trigamma by Newton iteration;
\(d_0 = \infty\) and \(s_0^2 = \exp(\bar e)\) when the spread of the
\(s_g^2\) is no more than \(\chi^2\) sampling variation). Series with
\(d_g = 0\) get \(\tilde s^2 = s_0^2\). Then

- moderated t for \(\bar y_t - \bar y_{\rm ref}\) (`mod_t`, two-sided
  `p_mod_t`), reference \(t\) on \(d_0 + d_g\) df;
- moderated F for equal means at all times (`mod_f`, `p_mod_f`), reference
  \(F\) on \((r, d_0 + d_g)\) df, \(r\) = distinct times − 1.

\(d_0\) and \(s_0^2\) are written to `metadata.json` as a diagnostic: the GP
assumes one pooled noise level for every series, which corresponds to
\(d_0 = \infty\). A small \(d_0\) says the residual variances differ between
series more than sampling explains. They are **not** fed into the GP.

When no series has \(d_g > 0\) (one value per series and time, as in the
fold-change tables), the moderated statistics are `not_available`.

**Assumptions.** Exchangeable residual variances (Smyth 2004). In mass
spectrometry the variance depends on intensity and on the number of PSMs
(DEqMS, Zhu et al. 2020), so this can fail. Series are assumed independent;
sites of the same protein are not. With constant variances the estimator
returns \(d_0 = \infty\) only when the estimated excess spread is \(\le 0\),
which happens about half the time; otherwise \(d_0\) is large and the prior
dominates (checked in the tests).

## Multiple testing and diagnostics

**Families.** Benjamini–Hochberg q-values are computed within one family:
all testable series of one condition for `llr` (`q_llr`) and for the
moderated F (`q_mod_f`), and all contrasts of one condition together for the
moderated t (`q_mod_t`). Conditions are never pooled, and neither are tests.

**Diagnostics** (`metadata.json` → `statistics.diagnostics`, one entry per
test and condition): the number of p-values, how many have q < 0.05,
Storey's \(\hat\pi_0\) at \(\lambda = 0.5\), and a 10-bin histogram of the
p-values. Where most series are null, the p-values above 0.5 should be close
to uniform; with at least 100 p-values a warning is written when one of the
five bins above 0.5 is more than 25 % away from their mean (a heuristic of
this package). The warning means the reference distribution may not fit
the data, for instance because the pooled noise is wrong for many series.

## Output and options

| file | one row per | columns |
|---|---|---|
| `stats.csv` | series | `n_obs`, `n_distinct_times`, `d_resid`, `s2_resid`, `low_power`; type A: `llr`, `p_llr`, `q_llr`, `mod_f`, `mod_f_df1`, `mod_f_df2`, `p_mod_f`, `q_mod_f` |
| `contrasts.csv` | series × distinct observed time | `time`, `ref_time`, `is_ref`; type B: `contrast_mean`, `contrast_sd`, `p_gt0`, `p_lt0`, `lo95`, `hi95`, `bfdr`, `p_velocity_gt0`; type A: `mod_t`, `mod_t_df`, `p_mod_t`, `q_mod_t` |
| `metadata.json` → `statistics` | — | `status` (`enabled`/`disabled`, with `reason`), `kernel`, `n_sim` (\(B\)), `seed`, `ref_time` (`null` = earliest per series), `n_design_patterns`, `moderated` (`d0`, `s0_sq`, or `not_available`), `diagnostics`, and the lists of type-A and type-B columns |

A series with one observed time has one `contrasts.csv` row and its
`stats.csv` row, both with empty statistics. Empty fields are not applicable
(for example, fewer than 2 distinct times, or no replicates); infinite degrees of freedom are written `inf`.

| option (CLI) | library (`StatsOptions`) | default |
|---|---|---|
| `--no-stats` | `StatsOptions::disabled()` | statistics on |
| `--ref-time T` | `ref_time: Some(T)` | earliest observed time per series |
| `--stats-nsim B` | `n_sim` | 9999 |
| `--seed S` | `seed` | 0 (the run seed; also used for posterior samples) |

Statistics are written for the kernel chosen with `--kernel`; the program
never loops over kernels. They are disabled, with the reason recorded, under
`--scale closed_form` ("statistics not validated for closed_form scale"),
under `--noise per_series` ("statistics not validated for per_series noise")
and in hierarchical mode (no single pooled set of hyperparameters).

In the library, `bundle::write_bundle` and `write_bundle_with_input` compute
them with `StatsOptions::default()` (seeded with the run's seed);
`stats::compute` followed by `bundle::write_bundle_with_stats` gives full
control.

## References

- Kalaitzis, A. A. & Lawrence, N. D. (2011). A simple approach to ranking
  differentially expressed gene expression time courses through Gaussian
  process regression. *BMC Bioinformatics* 12, 180.
  doi:10.1186/1471-2105-12-180
- Smyth, G. K. (2004). Linear models and empirical Bayes methods for
  assessing differential expression in microarray experiments.
  *Statistical Applications in Genetics and Molecular Biology* 3(1), 3.
  doi:10.2202/1544-6115.1027
- Zhu, Y. et al. (2020). DEqMS: a method for accurate variance estimation in
  differential protein expression analysis. *Molecular & Cellular
  Proteomics* 19(6), 1047–1057. doi:10.1074/mcp.TIR119.001646
- Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery rate:
  a practical and powerful approach to multiple testing. *JRSS B* 57(1),
  289–300. doi:10.1111/j.2517-6161.1995.tb02031.x
- Storey, J. D. (2002). A direct approach to false discovery rates. *JRSS B*
  64(3), 479–498. doi:10.1111/1467-9868.00346
