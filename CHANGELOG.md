# Changelog

## [Unreleased]

Without the new option, the output, command line and file formats are unchanged from 0.5.1: a golden run of every subcommand writes byte-identical files and logs. The bundle format stays 3.

### 🚀 Features

- `ptmcurve::pipeline`: the steps of `inspect`, `convert`, `entities`, `smooth` and `plot` as library functions (`SmoothRequest` with the command's defaults, `Observer` for progress). The binary and the Python package both call them, so they cannot drift apart (#22).
- `--noise per_series` (opt-in; Python `smooth(..., noise="per_series")`). Each series' noise terms are scaled by a factor from its own replicate spread, shrunk to the pooled level with Smyth's d0 and scale; the signal variance and length-scale stay pooled (module `ptmcurve::noise`). Under it, `series.csv` gains `noise_factor`, `noise_sd` and `curves.csv` `sd` include the factor, `metadata.json` gains `noise` and `options.noise`, and the statistics are disabled. The default stays pooled. Held-out coverage is in `benchmarks/reports/NOISE.md`: 50 % coverage improves, 90 % coverage is worse at k = 2 (#18).

### ⚠️ API

- New public fields: `SmoothOptions::noise`, `SeriesResult::noise_factor` and `SmoothResult::noise_prior`. Code that builds these structs with a struct literal and no `..Default::default()` needs the new fields. Under Cargo's semver rules this makes the next release 0.6.0, not 0.5.2.
- The Python package's own log lines now use the target `ptmcurve`, like the binary's (they used `_ptmcurve`). Only a `RUST_LOG` directive naming `_ptmcurve` notices.
- `metadata.schema.json` and `series.schema.json` describe the opt-in `noise` and `noise_factor`.

### 📚 Investigations

- The LLR p-value histograms that rise towards 1 and trigger the uniformity warning are explained by the spread of noise variances between series under one pooled noise level. A null simulation reproduces them (`benchmarks/reports/LLR_PVALUES.md`, #19).

## [0.5.1] - 2026-12-24

The crate's code, output and command line are unchanged from 0.5.0.

### 🚀 Features

- Python bindings, `import ptmcurve` (`ptmcurve-py/`, PyO3 and maturin, one abi3 wheel per platform for Python ≥ 3.11). `ptmcurve.convert`, `entities`, `smooth`, `plot` and `inspect` are the commands of the same names, with the same options and defaults, and they write the same files (tested against the binary). `ptmcurve.Bundle(folder)` reads a bundle's tables as pandas DataFrames, its `metadata.json` as a dict and its interactive page as a path. Messages go to the Python logger `ptmcurve`, and errors raise `ptmcurve.PtmcurveError` with the command line's message. See `docs/python.md`.
- Wheels for Linux (x86_64, aarch64), macOS (x86_64, arm64) and Windows (x86_64), built and smoke-tested by `.github/workflows/wheels.yml` and published to PyPI on a release by `.github/workflows/release.yml`.

## [0.5.0] - 2026-12-22

### ⚠️ Breaking changes

- Bundle format 3 (formats 1 and 2 stay readable). No existing column or value changes.
- A long table with an unknown or repeated column is an error (it was ignored).
- `ingest::CanonicalRow` has a new field `protein_group`; `ingest::Normalised` and `ingest::Ingested` have a new field `ptm`.
- `ptmcurve convert` writes two more columns, `protein_group` and `ptm`.
- **Bundles are written in minutes.** A long table in `s`, `h` or `d` is converted (0.4.0 copied its unit and times), so `--ref-time`, `--grid`, `--log-warp-offset` and a fixed length-scale are in minutes. Any unit other than `s`, `min`, `h`, `d` (and their spellings) is an error. `bundle::write_bundle*` refuses a dataset not in `min`; new `Dataset::into_minutes` and `data::TIME_UNITS`.
- With statistics, `contrasts.csv` has one row, with empty statistics, for a series with one observed time; `p_velocity_gt0` is empty there.

### 🐛 Fixes

- **`--hierarchical` can hang in 0.4.0: the run never ends. 0.5.0 fixes it.** A trial point of the sampler with an infinite variance made the Cholesky jitter loop endless; it is now an error at that point, which the sampler records as a divergence. Which seeds hang depends on the data. On the four invented series of four points in `tests/hierarchical_hang.rs` (100 tuning steps, 100 draws, 2 chains), 0.4.0 did not finish within 30 s for seeds 0 (the default), 2, 3, 7, 8, 12, 14, 16 and 19 of 0–19; 0.5.0 finished all twenty. On 0.4.0, stop such a run and try another `--seed`.
- `--ref-time` with `--no-stats` is now recorded in `metadata.json` (it was written as `null`, which means each series' earliest time).

### 🚀 Features

- `--max-tree-depth` for `--hierarchical` (default 8, as before).
- Canonical identifiers in `series.csv` and `observations.csv`, with every numbered isoform (also `ACC-1`) left unresolved (`ptm_id`, `protein`, `gene`, `residue`, `position`, `ptm`), resolved without network access; unresolved sites counted by reason. `--id-map`, `--min-localization-prob` (default 0.75); module `identifiers`, `bundle::write_bundle_with_ids`.
- `ptmcurve entities` writes the entity table for `ptmweave map --key site_id` (ptmweave 0.2.1), and `--id-map` joins its output on `site_id`.
- `--entity-kind ptm_site|protein|transcript`, recorded as `entity_kind`.
- `observations.csv` `noise_sd`, on every used row (`metadata.json` → `noise_sd` counts those of series too small to smooth); `curves.csv` `extrapolated`; `metadata.json` `ref_time` and `identifiers`.
- A long table may declare `value_type` and `time_unit` in columns, and mark `imputed` rows (which must be missing).
- JSON Schemas in `schema/`; guides `bundle`, `chronosptm_input`; `docs/INTEGRATION.md`.

## [0.4.0] - 2026-12-21

### ⚠️ Breaking changes

- `Hyper` has a new public field `kernel` (struct literals need it; Matérn 5/2 is the 0.3.0 kernel).
- `Hyper::kernel()` returns `kernel::AnyKernel` instead of `Matern52`; `Hyper::from_log` takes the kernel as its first argument.
- `SmoothOptions` has new fields `kernel` and `scale` (struct literals without `..Default::default()` need them).
- The default output gains `stats.csv`, `contrasts.csv` and a `statistics` section in `metadata.json` (`--no-stats` turns the statistics off). The smoothing numbers are unchanged with the default kernel.

### 🚀 Features

- Kernels: `--kernel {matern52,matern32,matern72,se}` (library: `SmoothOptions::kernel`, `Hyper::kernel`, `kernel::KernelKind`). Matérn 5/2 stays the default and its numbers are unchanged. Matérn 3/2 is once differentiable: velocity is defined, acceleration is an explicit error. The squared exponential is a reference, outside theory. The kernel is a run-level choice, never fitted per series.
- Experimental `--scale closed_form` (library: `smooth::ScaleMode`): ℓ and every noise-to-signal ratio come from the pooled fit, and each series gets its own signal variance in closed form. With 2–3 points that variance rests on 1–2 degrees of freedom and is very noisy; no shrinkage is applied; the noise then scales with each series, a different noise model from the default. Known per-observation SDs are an error. Default `ml` is unchanged.

### 📈 Statistics (on by default)

- New module `stats`, run by default for every `ptmcurve smooth` and by `bundle::write_bundle`: **type A** p-values (site-level log-likelihood ratio of the GP against a noise-only model, calibrated by simulation from the null, B = 9999, cached per design pattern; moderated t and F after Smyth 2004 where replicates exist; BH q-values per condition and test) and **type B** posterior probabilities (contrasts f(t) − f(t_ref) with P(> 0), P(< 0), 95 % interval and Bayesian FDR; pointwise P(velocity > 0)). Calibration diagnostics: Storey π₀, p-value histograms, a warning when the p-values above 0.5 are not uniform. See `guide::statistics`.
- Flags `--no-stats`, `--ref-time`, `--stats-nsim`; `--seed` also seeds the null simulations. Library: `stats::StatsOptions` (default enabled, `StatsOptions::disabled()`), `stats::compute`, `bundle::write_bundle_with_stats`. Disabled with the reason recorded under `--scale closed_form` and in hierarchical mode.
- **The default output changes:** two more files (`stats.csv`, `contrasts.csv`) and a `statistics` section in `metadata.json`. The smoothing numbers (`mean`, `sd`, `velocity_mean`, `velocity_sd`) do not change; with `--no-stats` the bundle is identical apart from the statistics flag.
- Standing rule: every new kernel, change to the likelihood, noise model, hyperparameter fit or data handling, new dataset adapter, and every release must pass the statistics gate (`cargo test --release --test stats_gate`, plus the real-data summary for releases; see `RELEASING.md`).

### 📊 Benchmarks

- Kernel evaluation on the five benchmark datasets ([benchmarks/reports/KERNELS.md](benchmarks/reports/KERNELS.md)): no alternative kernel and not the closed-form scale moves coverage toward nominal without worse RMSE; differences are below 0.002 log2 units in RMSE. The default stays Matérn 5/2 with `ml` scale.

### 📦 Bundle format 2

- `metadata.json`: `format_version` 2; `kernel` now names the kernel used; new `kernel_label`, `scale` and `prior`; `hyper.kernel`. `series.csv` gains `signal_var` under `closed_form` only. Readers treat missing fields as Matérn 5/2 and `ml`; 0.3.0 bundles load and plot unchanged (migration note in `bundle`).
- Statistics extend format 2 instead of bumping it again (one bump for 0.4.0): `metadata.json` → `statistics` (always present: enabled or disabled and why), and `stats.csv`, `contrasts.csv` when enabled. Bundles from 0.3.0 and bundles written with `--no-stats` load unchanged.
- Figures: observation error bars, always drawn and only from the data: replicate mean ± 1 SE at a time with ≥ 2 biological replicates (technical repeats averaged first), or ± the known σ of a single observation; no bar otherwise.
- HTML page: new layout (header with kernel, fitted ℓ and series count; side panel with layers, scale, length-scale and a legend). For log2 fold changes and ratios, a fold-change display relabels the same log axis as 2^y; the model stays on the log2 scale (the line is then the posterior median fold change).
- Figures: the title names the kernel. The HTML slider's WebAssembly module takes the kernel (C ABI change; pages written by 0.3.0 carry their own module and keep working). Closed-form bundles get no slider.

## [0.3.0] - 2026-12-20

First release of the Rust crate `ptmcurve`. It replaces the Python package
phospho-velocity (≤ 0.2). The model is the same; what changed and which bugs
were fixed are listed in the deviations guide (`guide::deviations`).

### 🏷️ Rename

- Renamed from phospho-velocity to ptmcurve: crate, library (`ptmcurve`), binary and GitHub repository (bibymaths/ptmcurve).

### 🚀 Features

- Pure-Rust Gaussian-process smoothing: Matérn 5/2 kernel, posterior mean and SD of the curve and of its time derivative (velocity), optional full covariance and posterior sample curves, flags for where an estimate rests on data and where on the prior. Parity with the Python package: ≤ 1e-10 for kernels, ≤ 1e-8 for posteriors.
- Pooled empirical-Bayes hyperparameters by L-BFGS with an analytic gradient and three starts; an unconverged fit is an error, never a silent fallback. Nested replicate noise (biological and technical levels) when the design identifies it.
- *(bayes)* Hierarchical full-Bayes mode sampled with nuts-rs.
- *(shapes)* Optional parametric comparison (constant, saturating, transient) with Bayesian model averaging.
- *(ingest)* Automatic readers for MaxQuant, FragPipe, Spectronaut, DIA-NN, Proteome Discoverer, PEAKS, Skyline and mzTab site reports, with tool and version detected from the columns; design from SDRF, a design table or unambiguous sample names; any PTM through the canonical long table.
- *(cli)* `ptmcurve inspect`, `convert` and `smooth` (feature `cli`).
- *(progress)* `Progress` trait in the library (stage, done, total, non-converged starts), reported by `smooth_with_progress` and `fit_pooled_with_progress`. The CLI renders it with indicatif (spinners, a bar with ETA, hidden when stderr is not a terminal), as `--progress json`, or not at all with `--quiet`.
- *(plot)* Figures in every bundle: `ptmcurve smooth` writes `figures/curves.svg`, `.pdf` and `.html`, a self-contained page with hover values and a live length-scale slider that runs the GP posterior compiled to WebAssembly (`ptmcurve-wasm`, embedded as `plot::WASM`). `ptmcurve plot` redraws a bundle with other sites, ranking, conditions, fixed length-scales or a log time axis; `--no-plot` skips the figures. Feature `plot` (in `cli`; Rust ≥ 1.92), library API `plot::plot_bundle`.

### 📦 Output

- Output bundle: `curves.csv`, `series.csv`, `observations.csv` (every input observation, unchanged, with whether it was used and its technical replicate), optional `covariance.csv`, `samples.csv` and `shapes.csv`, and `metadata.json` with full provenance (input SHA-256, tool, design source, hyperparameters, fit status per start, options, seed).

### 🐛 Bug Fixes

- *(hyper)* A failed pooled fit never returns its starting values as if they were fitted.
- *(cli)* `--fixed-hyper L,SF2,SN2` is accepted; errors are readable.
- Bugs of the Python package fixed in the rewrite are listed in `guide::deviations`.

### 🔬 Validation

- Subsample benchmark on five public PRIDE time courses (PXD000293, PXD054441, PXD043370, PXD043599, PXD058852): 90 % predictive intervals cover 0.87–0.93 of held-out measurements (`benchmarks/reports/RESULTS.md`).
- Synthetic recovery study (`benchmarks/reports/SYNTHETIC.md`): with ≥ 3 time points and a well-specified model, the 50 %/90 % bands cover the true curve 0.47–0.51 / 0.87–0.91 and ℓ is recovered; with 2 time points ℓ is set by its prior and coverage depends on whether the truth matches it.
- `smooth` warns when no series has more than 2 distinct time points.
- Criterion benchmarks and run times (`benchmarks/reports/SPEED.md`).

### 📚 Documentation

- rustdoc guide: model (with references), limitations, validation, deviations.
- Interactive gallery (`docs/gallery/`): one page with a live length-scale slider per benchmarked dataset, with the commands that made it and the dataset references.
- Documentation site on GitHub Pages (https://bibymaths.github.io/ptmcurve/), built and deployed by GitHub Actions: landing page, rustdoc API reference and guide, live gallery.
- Brand (logo, wordmark, favicons; `tools/build_brand.py`) in the visual language of the PhosKinTime family.
- README, contributing guide, code of conduct, security policy, issue and PR templates, CITATION.cff with verified references.

### 🗑️ Removed

- The Python package. The frozen Python copy used for the parity fixtures stays in the git history at commit `a4281e0`; `tests/fixtures/parity.json` keeps the numbers it produced.

### ⚙️ CI

- fmt, clippy, tests on Linux, macOS and Windows, rustdoc with `-D warnings`, MSRV 1.89 for the library without `plot` and 1.92 with every feature, cargo-deny, package dry run; clippy and a wasm32 build of `ptmcurve-wasm`, whose committed module is checked against the native posterior.
