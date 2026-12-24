Statistical model, end to end.

This page ties the modules together; each module documents its own formulas
in full. Notation: one *series* is one (site, condition) pair with
observations \\(y_i\\) at times \\(t_i\\), \\(i = 1..n\\), typically
\\(n = 2..6\\) distinct times.

# 1. Input

* **Quantified file → canonical table.** [`crate::ingest::read`] detects the
  tool and variant from the column names and writes one long table: site,
  sample, value (log2), optional SD, localisation probability and q-value.
  Values are never imputed. Missing values stay missing and are counted.
* **Design.** [`crate::design::resolve`] attaches condition, replicate and
  time to every sample, from SDRF, a design table, or unambiguous sample
  names. Otherwise it fails.
* **Dataset.** [`crate::ingest::to_dataset`] (or a plain long table,
  [`crate::data`]) groups observations into series. Replicates at the same
  time are separate observations, not averaged.

# 2. Curve: a Gaussian process per series

\\[ y_i = \beta + f(u_i) + \varepsilon_i,\qquad f\sim\mathcal{GP}(0,k_\theta),\qquad
\varepsilon_i\sim\mathcal N(0,\ \sigma_n^2 + s_i^2), \\]

* **Kernel.** \\(k_\theta\\) is stationary in \\(u\\), with \\(r = |u-u'|\\),
  length-scale \\(\ell\\) and signal variance \\(\sigma_f^2\\)
  ([`crate::kernel`]). It is chosen once per run (`--kernel`), never fitted
  per series:

  | `--kernel` | \\(k(r)/\sigma_f^2\\), \\(z = \sqrt{2\nu}\,r/\ell\\) | mean-square derivatives |
  |---|---|---|
  | `matern52` (default) | \\((1 + z + z^2/3)e^{-z}\\) | 2: curve, velocity, acceleration |
  | `matern32` | \\((1 + z)e^{-z}\\) | 1: curve and velocity; acceleration is an error ([`crate::Error::NotDifferentiable`]) |
  | `matern72` | \\((1 + z + 2z^2/5 + z^3/15)e^{-z}\\) | 3 |
  | `se` | \\(\exp(-r^2/2\ell^2)\\) | all; **reference, outside theory** |

  A Matérn-\\(\nu\\) process with half-integer \\(\nu\\) has \\(\nu - 1/2\\)
  mean-square derivatives (Rasmussen & Williams 2006, §4.2.1), so the
  velocity \\(f'\\) is itself a Gaussian process for all four kernels. The
  squared exponential is infinitely differentiable; Stein (1999) argues that
  such smoothness is unrealistic for many physical processes and recommends
  the Matérn class (as summarised by Rasmussen & Williams 2006, §4.2.1). It
  is included only as a reference point. No kernel is claimed to be better
  at 2–3 points; the benchmark guide reports how they compare. With the
  default Matérn 5/2 every number is the same as in 0.3.0.

  All four use the same prior on \\(\log\ell\\) (centred at half the median
  span, SD 1): it is set from the time design, not from the kernel. The
  pooled fit is made for the kernel of the run, and the bundle stores the
  fitted hyperparameters and prior with the kernel's name.
* **Time warp.** \\(u = t\\), or \\(u = \log(t + c)\\) with
  [`crate::data::Warp::Log`]. Under the warp, velocities are reported in
  original time units by the chain rule.
* **Noise.** \\(s_i\\) is a known per-observation SD, if the input has one.
  Variances add, so the total SD is \\(\sqrt{\sigma_n^2+s_i^2}\\).
* **Nested replicates.** When every time point was stimulated separately,
  the biological replicates at different times are different cultures, so
  they are not trajectories. All measurements of a (site, condition) feed one
  curve, and repeated measurements of one unit share effects: with an
  optional `tech_replicate` (e.g. an enrichment) in the design,
  \\[ y_i = \beta + f(u_i) + \eta_{b(i)} + \zeta_{e(i)} + \varepsilon_i,\quad
  \eta\sim\mathcal N(0,\sigma_b^2),\ \zeta\sim\mathcal N(0,\sigma_e^2), \\]
  where \\(b\\) is the (time, replicate) unit and \\(e\\) the (time, replicate,
  tech replicate) unit; \\(\varepsilon\\) is then the injection-level residual.
  Technical repeats therefore count as repeats, not as independent
  observations. \\(\sigma_b^2, \sigma_e^2\\) are pooled across series and only
  estimated where the design identifies them
  ([`crate::gp::ReplicateNoise`], [`crate::hyper::ReplicateLevels`]); with one
  measurement per unit the model is the independent-noise one above.
* **Baseline.** \\(\beta\\) is either fixed at 0, for log ratios or fold
  changes, or is a constant with a flat prior integrated out, for absolute
  log2 intensities (R&W §2.7). A zero-mean GP on absolute intensities would
  pull every curve towards 0 between and beyond the data. The constant mean
  removes that bias ([`crate::gp::MeanModel`]).
* **Posterior.** Curve and velocity come from the same exact posterior: the
  velocity mean is the derivative of the curve mean, and the velocity
  variance comes from \\(\partial^2 k/\partial t\,\partial t'\\)
  ([`crate::gp`]). The full posterior covariance over the grid is available,
  and so are posterior sample curves.

# 3. Hyperparameters \\(\theta = (\ell, \sigma_f^2, \sigma_n^2)\\)

Two or three points cannot identify a length-scale. Three modes:

| mode | what is shared | method |
|---|---|---|
| pooled (default) | one \\(\theta\\) (and \\(\sigma_b^2, \sigma_e^2\\) when identified) for all series | type-II maximum likelihood / MAP with a weak Normal prior on \\(\log\ell\\), L-BFGS (Liu & Nocedal 1989) with Moré–Thuente line search (1994), falling back to backtracking (Armijo 1966); analytic gradient; three starts (ℓ × 1, 1/10, 10), keeping the best converged one, because the pooled likelihood of sparse series can have several optima; converged means gradient norm ≤ 1e-4, and an unconverged fit is an error ([`crate::hyper`]) |
| fixed | user-supplied \\(\theta\\) | none |
| hierarchical (feature `bayes`) | per-series \\(\ell_s, \sigma^2_{f,s}\\) partially pooled, shared \\(\sigma_n^2\\) | NUTS (Hoffman & Gelman 2014) via `nuts-rs`, split-\\(\hat R\\) diagnostics (Gelman et al. 2013, §11.4). Curves are combined over draws by the law of total variance (module `bayes`, feature `bayes`) |

## Experimental: closed-form scale per series (`--scale closed_form`)

The default (`--scale ml`) gives every series the pooled
\\(\sigma_f^2, \sigma_n^2, \sigma_b^2, \sigma_e^2\\). `--scale closed_form`
keeps \\(\ell\\) and the noise-to-signal ratios
\\(\eta_n = \sigma_n^2/\sigma_f^2,\ \eta_b,\ \eta_e\\) of the pooled fit and gives
each series its own scale \\(s^2\\):
\\[ K = s^2 K_\eta,\qquad K_\eta = R + \eta_n I + \eta_b B + \eta_e E, \\]
with \\(R\\) the kernel's correlation matrix and \\(B, E\\) the replicate
indicator matrices. Then \\(\log|K| = n\log s^2 + \log|K_\eta|\\), and the
maximiser of the (restricted) marginal likelihood over \\(s^2\\) is
\\[ \hat s^2 = \frac{y^\top K_\eta^{-1} y}{n}\ \text{(zero mean)},\qquad
\hat s^2 = \frac{(y-\hat\beta\mathbf 1)^\top K_\eta^{-1}(y-\hat\beta\mathbf 1)}{n-1}\ \text{(constant mean)}, \\]
where \\(\hat\beta = \mathbf 1^\top K_\eta^{-1}y / \mathbf 1^\top K_\eta^{-1}\mathbf 1\\) does
not depend on \\(s^2\\); the divisor is \\(n - 1\\) because integrating out the
flat-prior baseline adds \\(-\tfrac12\log a = +\tfrac12\log s^2 + \text{const}\\)
([`crate::gp::closed_form_signal_var`]). Caveats:

* **Experimental.** It is not the default and has not been shown to help.
* **Very noisy at 2–3 points.** \\(\hat s^2\\) rests on \\(n - p\\) degrees of
  freedom, 1–2 for most series, and **no shrinkage** towards the pooled
  value is applied.
* **A different noise model.** The noise variances scale with each
  series' \\(s^2\\); under `ml` they are shared.
* **Not with known per-observation SDs** (`sigma`), which are absolute and
  do not scale with \\(s^2\\): that is an error, never a silent fallback.
  Not in hierarchical mode.
* The bundle's `series.csv` gains a `signal_var` column; the HTML figure
  has no length-scale slider (its pooled profile assumes the `ml` scale).

## Opt-in: a noise variance per series (`--noise per_series`)

The default (`--noise pooled`) gives every series the pooled noise terms
\\(\sigma_n^2, \sigma_b^2, \sigma_e^2\\). The residual variances of real
series differ far more than that allows (Smyth's \\(d_0\\) = 2.3–3.3 on the
benchmark datasets, [`guide::statistics`](crate::guide::statistics)).
`--noise per_series` keeps \\(\ell\\) and \\(\sigma_f^2\\) pooled, and multiplies
every noise term of series \\(g\\) by a factor \\(\tilde\lambda_g\\)
([`crate::noise`]):

* \\(r_g = s_g^2 / v_g\\), where \\(s_g^2\\) is the variance of the
  biological-unit means around their time means (on
  \\(d_g = \sum_t (b_t - 1)\\) degrees of freedom, as for the moderated
  statistics), and \\(v_g\\) is its exact expectation under the pooled noise
  model for that series' design;
* \\(\lambda_g\\) gets a scaled inverse \\(\chi^2\\) prior. Its \\(d_0\\) and scale
  \\(\lambda_0^2\\) are Smyth's moment estimates over the \\(r_g\\), and
  \\(\tilde\lambda_g = (d_0\lambda_0^2 + d_g r_g)/(d_0 + d_g)\\). A series without
  replicate spread gets \\(\lambda_0^2\\). With fewer than two series with
  replicate spread (the fold-change datasets), every factor is 1.

Caveats:

* **Opt-in, not the default.** Pooled noise stays the default (owner's
  decision, 2026-12-24). Held-out coverage against the default, on the three
  datasets with replicate spread, is in `benchmarks/reports/NOISE.md`.
  The bands are 10–21 % narrower, and 50 % coverage moves to nominal. But
  the 90 % band under-covers at k = 2 (0.82–0.84), and over all k it is
  further from 0.90 than the default on every dataset. RMSE is unchanged.
* The pooled hyperparameters are not refitted with the factors.
* **No statistics** ("statistics not validated for per_series noise"): the
  null references of the LLR are per design pattern under the pooled noise.
  Why that matters is in `benchmarks/reports/LLR_PVALUES.md`.
* **Not with known per-observation SDs** (`sigma`), the closed_form scale
  or hierarchical mode: each is an error, never a silent fallback.
* The bundle's format version stays 3. `series.csv` gains a `noise_factor`
  column, `observations.csv` `noise_sd` includes the factor, and
  `metadata.json` gains `noise` (`mode: per_series` and the prior) and
  `options.noise`. The HTML figure has no length-scale slider. `curves.csv`
  `sd` changes with the factor. A reader that relies on the pooled noise
  should check `metadata.json` → `noise`.

# 4. Optional comparison: parametric shapes

Three families, linear given a time constant: constant, saturating and
transient. Each has exact evidence, and predictions are averaged over
families and a grid of time constants (Bayesian model averaging; Hoeting et
al. 1999). This is a cross-check on the GP, not a replacement
([`crate::shapes`]).

# 5. Output

See [`crate::bundle`]. Every grid point carries mean, SD, velocity mean and
velocity SD. Each grid point also has an `interpolated` flag: true where no
observation exists at that time. Each series is flagged `not_smoothable`
(fewer than 2 distinct times) and `constrained` (the data, not the prior, set
the band width; a heuristic of this package, threshold 0.5·σ_f). There is no
extrapolation beyond a series' first and last observation unless asked for.
`metadata.json` records the provenance: package version, source file and
SHA-256, detected tool, design source, hyperparameters, options and seed.

# References

* Rasmussen, C. E. & Williams, C. K. I. (2006). *Gaussian Processes for
  Machine Learning.* MIT Press. doi:10.7551/mitpress/3206.001.0001
* Liu, D. C. & Nocedal, J. (1989). On the limited memory BFGS method for
  large scale optimization. *Mathematical Programming* 45, 503–528.
  doi:10.1007/BF01589116
* Armijo, L. (1966). Minimization of functions having Lipschitz continuous
  first partial derivatives. *Pacific J. Math.* 16(1), 1–3.
  doi:10.2140/pjm.1966.16.1
* Moré, J. J. & Thuente, D. J. (1994). Line search algorithms with
  guaranteed sufficient decrease. *ACM Trans. Math. Softw.* 20(3), 286–307.
  doi:10.1145/192115.192132
* Stein, M. L. (1999). *Interpolation of Spatial Data: Some Theory for
  Kriging.* Springer. doi:10.1007/978-1-4612-1494-6
* Hoffman, M. D. & Gelman, A. (2014). The No-U-Turn Sampler: adaptively
  setting path lengths in Hamiltonian Monte Carlo. *JMLR* 15, 1593–1623.
* Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A. &
  Rubin, D. B. (2013). *Bayesian Data Analysis*, 3rd ed. CRC Press.
* Hoeting, J. A., Madigan, D., Raftery, A. E. & Volinsky, C. T. (1999).
  Bayesian model averaging: a tutorial. *Statistical Science* 14(4),
  382–417. doi:10.1214/ss/1009212519
* Griss, J. et al. (2014). The mzTab data exchange format. *Mol. Cell.
  Proteomics* 13(10), 2765–2775. doi:10.1074/mcp.O113.036681
* Dai, C. et al. (2021). A proteomics sample metadata representation for
  multiomics integration and big data analysis (SDRF-Proteomics). *Nat.
  Commun.* 12, 5854. doi:10.1038/s41467-021-26111-3
