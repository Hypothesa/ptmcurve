## [unreleased]

### 🏷️ Rename

- Renamed from phospho-velocity to ptmcurve: crate, library (`ptmcurve`), binary and GitHub repository (bibymaths/ptmcurve). No change to the model or the output format.

### 🚀 Features

- *(progress)* `Progress` trait in the library (stage, done, total, non-converged starts), reported by `smooth_with_progress` and `fit_pooled_with_progress`; the CLI renders it with indicatif (spinners, a bar with ETA, hidden when stderr is not a terminal), `--progress json` or `--quiet`.
- *(plot)* `ptmcurve-plot` (figures and a self-contained HTML viewer, optional log time axis) and `ptmcurve-wasm` (the GP posterior in WebAssembly for the viewer's length-scale slider), as workspace crates outside the library.
- *(docs)* Interactive gallery (`docs/gallery/`): one page with a live length-scale slider per benchmarked dataset (PXD000293, PXD054441, PXD043370, PXD043599, PXD058852), with the commands that made it and the dataset references.
- *(docs)* Validation guide (`guide::validation`): benchmark and synthetic results, speed, dataset references.

### 🔬 Validation

- Synthetic recovery study (`benchmarks/reports/SYNTHETIC.md`): with ≥ 3 time points and a well-specified model the 50 %/90 % bands cover the true curve 0.47–0.51 / 0.87–0.91 and ℓ is recovered; with 2 time points ℓ is set by its prior and coverage depends on whether the truth matches it.
- `smooth` warns when no series has more than 2 distinct time points.

### 🗑️ Removed

- The frozen Python copy under `reference/python/` (parity established; it stays in the git history at commit `a4281e0`, and `tests/fixtures/parity.json` keeps the numbers it produced).

### 📦 Output

- `observations.csv` gains a last column, `tech_replicate` (empty without a technical level), so a bundle records every input of the posterior.

### 🚀 Features

- Implement production-grade phospho-velocity Python package
- Rust crate with Matérn 5/2 kernel and GP posterior for curve and velocity
- Long-table input, pooled empirical-Bayes hyperparameters, smoothing driver and output bundle
- MaxQuant adapter driven by an explicit sample sheet, and a clap CLI
- *(bayes)* Hierarchical full-Bayes mode sampled with nuts-rs
- *(shapes)* Parametric constant/saturating/transient families with Bayesian model averaging
- *(ingest)* Auto-detected tool readers, canonical schema, design resolution
- *(cli)* Inspect, convert and smooth via automatic ingestion
- *(ingest)* FragPipe, Spectronaut, DIA-NN, Proteome Discoverer, PEAKS, Skyline and mzTab normalisers

### 🐛 Bug Fixes

- Address code review issues
- Address code review issues - NaN guard in run_bayesian_velocity, improved interpolation test, docstring spelling
- *(cli)* Accept --fixed-hyper L,SF2,SN2; readable errors; input provenance in metadata.json

### 💼 Other

- Adjust indentation for readability in hierarchical Bayesian model instantiation and GP inference typing annotations
- Remove finite-diff, gp_fd, rbf, and method/kernel_type config options
- MSRV 1.89, calamine 0.40, faer without npy

### 📚 Documentation

- Drop mkdocs site in favour of rustdoc with KaTeX header
- Crate front page, model / limitations / deviations guide in rustdoc
- Contributing guide, code of conduct, security policy, issue/PR templates
- README for the Rust crate, CITATION.cff with verified references

### 🎨 Styling

- Apply ruff formatting

### ⚙️ Miscellaneous Tasks

- Freeze Python implementation under reference/python and add parity fixtures
- Fmt, clippy, tests on 3 OSes, docs, MSRV, cargo-deny, package dry run
