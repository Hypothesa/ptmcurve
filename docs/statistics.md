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

## References

- Kalaitzis, A. A. & Lawrence, N. D. (2011). A simple approach to ranking
  differentially expressed gene expression time courses through Gaussian
  process regression. *BMC Bioinformatics* 12, 180.
  doi:10.1186/1471-2105-12-180
