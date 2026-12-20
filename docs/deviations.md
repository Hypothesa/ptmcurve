Changes from the Python package (≤ 0.2), and why.

The Python package was frozen under `reference/python/` in commit `a4281e0`
and used to generate `tests/fixtures/parity.json`; the frozen copy was
removed from the tree before the 0.3.0 release and stays available in the
git history (`git show a4281e0:reference/python/make_fixtures.py`). The Rust kernel and
zero-mean posterior match it to ≤ 1e-10 relative error (kernel) and ≤ 1e-8
(posterior); see `tests/parity.rs`. Everything below is a deliberate
departure from it.

# Statistical fixes

1. **Zero-mean GP on absolute log2 intensities.** A zero-mean prior pulls
   curves towards log2 = 0 between and beyond observations. The Rust code
   integrates out a constant mean by default for intensities ([`crate::gp`],
   R&W §2.7); `tests/gp_properties.rs` shows the size of the old bias.
2. **Fixed hyperparameters; velocity from a different model than the
   curve.** Python used a fixed length-scale (default 30 min) and took the
   velocity from a separate fit. Here the hyperparameters are fitted (pooled
   empirical Bayes, or hierarchical NUTS), and curve and velocity are one
   posterior.
3. **`BayesianPhosphositeModel` mixed kernels and added SDs.** The latent GP
   used `ExpQuad` (`inference/gp_inference.py:111`), but the velocity step
   used Matérn 5/2. The observation noise was built as `noise + uncertainty`,
   a sum of SDs (`gp_inference.py:272`). Now one kernel is used throughout,
   and the noise SD is \\(\sqrt{\sigma_n^2 + s_i^2}\\).
4. **`HierarchicalBayesianPhosphositeModel`** crashed and differentiated by
   finite differences. It is replaced by the `bayes` module: GPs integrated out
   analytically, NUTS on the hyperparameters only, and analytic velocities.
5. **`PhosphositeGP.predict_derivative` overstated the SD.** It used a
   central finite difference and combined the SDs at \\(t\pm\varepsilon\\) as
   if independent (`model/gp.py:141`). The positive correlation between
   \\(f(t+\varepsilon)\\) and \\(f(t-\varepsilon)\\) was ignored, so the SD
   was too large. Here it comes from the exact derivative covariance.
6. **Hardcoded `DEFAULT_TIME_MAP` and replicate-as-time**
   (`preprocessing/normalize.py:18`). The Python prototype mapped the
   PXD000901 samples to 0/15/60 min. That was an assumption, not data:
   PXD000901 (Creixell et al., Cell 2015, doi:10.1016/j.cell.2015.08.056)
   is unstimulated ovarian cancer cell lines in biological triplicate, with
   **no time axis**. It is not a velocity dataset. Here no time is ever
   assumed: it comes from SDRF, a design table, or unambiguous sample names
   ([`crate::design`]).
7. **Citations.** The Python docs attributed the localisation-probability
   rule and the variance model to Robin et al. (2019), and a network prior to
   Creixell et al. (2015). This package uses none of those methods, so the
   attributions are removed. Bowhead (Engel et al. 2018,
   doi:10.1371/journal.pcbi.1005900) models cell velocity during migration.
   It was only a loose inspiration for the name and the idea, and is credited
   as such in `CITATION.cff`.
8. **Differentiability.** The docs said Matérn 5/2 is "once-differentiable
   almost surely".
   It is *twice* mean-square differentiable (R&W §4.2.1), which is what makes
   the derivative GP well defined.

# Interface changes

* **Input.** Python had a MaxQuant reader and a generic table reader, with
  time taken from a mapping. Rust detects and reads ten file formats from eight tools
  automatically ([`crate::ingest`]); the design is the only external input.
* **Output.** A bundle of plain CSV files plus `metadata.json`, with the
  full covariance, samples, flags and provenance ([`crate::bundle`]). Plots
  and the network module are not ported: they are out of scope.
* **Missing values and filters.** Missing values are kept, counted and
  reported. Decoy and contaminant rows are dropped and counted. Python
  filtered only a `Potential contaminant` column
  (`io/maxquant.py:159`). In files that name it `Contaminant`, such as
  PXD000901, contaminants were kept without notice (135 rows there).
* **Docs.** The mkdocs site is replaced by rustdoc.
