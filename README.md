<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/bibymaths/ptmcurve/main/docs/assets/brand/wordmark-dark.svg">
    <img alt="ptmcurve: curves with uncertainty for sparse PTM time series" src="https://raw.githubusercontent.com/bibymaths/ptmcurve/main/docs/assets/brand/wordmark-light.svg" width="580">
  </picture>
</p>

<p align="center">
  <a href="https://github.com/bibymaths/ptmcurve/releases"><img alt="Latest release" src="https://img.shields.io/github/v/release/bibymaths/ptmcurve?sort=semver&color=1f2a44"></a>
  <a href="https://github.com/bibymaths/ptmcurve/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/bibymaths/ptmcurve/actions/workflows/ci.yml/badge.svg?branch=main"></a>
  <a href="https://bibymaths.github.io/ptmcurve/"><img alt="Documentation" src="https://github.com/bibymaths/ptmcurve/actions/workflows/deploy-docs.yml/badge.svg?branch=main"></a>
  <a href="https://github.com/bibymaths/ptmcurve/blob/main/LICENSE"><img alt="License: BSD-3-Clause" src="https://img.shields.io/badge/license-BSD--3--Clause-c4692f"></a>
  <br>
  <a href="https://www.rust-lang.org/"><img alt="Rust 1.89+" src="https://img.shields.io/badge/rust-1.89%2B-3a8fd6"></a>
  <a href="https://bibymaths.github.io/ptmcurve/gallery/"><img alt="Live examples" src="https://img.shields.io/badge/examples-live%20gallery-2ec4b6"></a>
  <a href="https://bibymaths.github.io/ptmcurve/api/ptmcurve/"><img alt="API docs" src="https://img.shields.io/badge/docs-bibymaths.github.io%2Fptmcurve-1f2a44"></a>
  <a href="https://docs.rs/ptmcurve"><img alt="docs.rs" src="https://img.shields.io/docsrs/ptmcurve?label=docs.rs&color=3a8fd6"></a>
</p>

# ptmcurve

Smooth curves with calibrated uncertainty for **sparse PTM time series**:
2–3 time points per site is the case it is built for.

Formerly phospho-velocity.

For every (site, condition) series, `ptmcurve` fits a Gaussian process
(Matérn 5/2 kernel by default; `--kernel` also offers Matérn 3/2, Matérn 7/2
and a squared-exponential reference) and reports on a time grid:

- **the curve:** posterior mean and SD, with flags that say where an
  estimate rests on data and where on the prior;
- **optionally,** the full covariance and sample curves;
- **as a by-product,** the time derivative (velocity), from the same
  posterior.

Hyperparameters are shared across all series of a dataset (pooled
empirical Bayes) or partially pooled (hierarchical, NUTS). This makes it
possible to fit series with only a few time points each.

The model knows nothing specific to phosphorylation. It works for any PTM
site time series (phosphorylation, acetylation, ubiquitination, …) given
as a long table: `site_id, condition, replicate, time, value[, sigma,
tech_replicate, …]` (unknown columns are refused), passed to `ptmcurve smooth --input` with `--value-type`
and `--time-unit`. The automatic file readers recognise phospho site
reports; with them you supply only the experimental design.

> **Status:** 0.6.0: library pipeline (`ptmcurve::pipeline`) and an opt-in
> noise variance per series (`--noise per_series`); Python bindings since
> 0.5.1 (`import ptmcurve`, see [Use it from Python](docs/python.md)); bundle format 3 since 0.5.0
> (canonical identifiers, the noise each value carried, extrapolation flags,
> JSON schemas); see the [changelog](CHANGELOG.md). 0.3.0 was the first release of the Rust crate;
> it replaced the Python package (≤ 0.2). See
> [deviations](https://bibymaths.github.io/ptmcurve/api/ptmcurve/guide/deviations/index.html)
> for what changed and which bugs were fixed.

## See it on real data

Each page below is a live interactive view of one public time course:

- selected sites with curves, 50 % and 90 % bands and raw observations;
- values on hover;
- a **length-scale slider** that recomputes every curve in your browser
  with the library's own posterior, compiled to WebAssembly.

| dataset | what | page |
|---|---|---|
| PXD000293 | Jurkat T cells + PGE2, 6 time points (de Graaf et al. 2014) | [open](https://bibymaths.github.io/ptmcurve/gallery/PXD000293.html) |
| PXD054441 | neuroblastoma NTRK signalling, 4 time points (Maher et al. 2024) | [open](https://bibymaths.github.io/ptmcurve/gallery/PXD054441.html) |
| PXD043370 | CML cells under 4 kinase inhibitors, 4 time points (Oliinyk et al. 2024) | [open](https://bibymaths.github.io/ptmcurve/gallery/PXD043370.html) |
| PXD043599 | insulin in human myotubes, 7 time points (Turewicz et al. 2025) | [open](https://bibymaths.github.io/ptmcurve/gallery/PXD043599.html) |
| PXD058852 | the same without insulin, 4 time points (Turewicz et al. 2025) | [open](https://bibymaths.github.io/ptmcurve/gallery/PXD058852.html) |

The same self-contained files are in [`docs/gallery/`](docs/gallery/);
download one and open it in a browser, with no network needed.

## What it does and doesn't do

* ✅ Reads phospho site reports from MaxQuant, FragPipe, Spectronaut, DIA-NN,
  Proteome Discoverer, PEAKS, Skyline and mzTab output. The tool and its
  version are detected from the columns, with no configuration.
* ✅ Fits hyperparameters across all series: pooled empirical Bayes
  (multi-start L-BFGS, with an error, never a silent fallback, if it does
  not converge), or hierarchical full Bayes with NUTS (feature `bayes`).
* ✅ Never imputes or silently drops observations. Missing values stay
  missing and are counted, and every filter is reported.
* ✅ Records full provenance in `metadata.json`: input file SHA-256, tool,
  design source, hyperparameters, fit status per start, options and seed.
* ❌ No normalisation, mechanistic modelling, kinase networks or unified
  time grids. Those are out of scope.
* ❌ No extrapolation beyond a series' observed range unless asked for.

## How good are the curves?

Validated on five public time courses and on synthetic data with known
true curves
([validation guide](https://bibymaths.github.io/ptmcurve/api/ptmcurve/guide/validation/index.html),
[`benchmarks/`](benchmarks/)):

- **Real data, held-out time points:**
  - the 90 % intervals cover 87–93 % of held-out measurements;
  - the 50 % intervals cover 55–66 %, because real errors are
    heavier-tailed than Gaussian;
  - point predictions beat linear interpolation by 1–7 % on PXD000293 and
    PXD054441 (8 % with a log time warp), and are about equal on PXD043370.
- **Synthetic data drawn from the model, with three or more time points:**
  - the bands cover the true curve at nominal rates (50 %: 0.47–0.51;
    90 %: 0.87–0.91);
  - the length-scale is recovered;
  - for truths outside the model (sigmoids, short pulses) the bands are
    conservative.
- **With only two time points:**
  - the length-scale is set by its prior, and the bands are calibrated
    only if the true dynamics happen to match it;
  - `ptmcurve smooth` warns in this case.

Read the
[limitations](https://bibymaths.github.io/ptmcurve/api/ptmcurve/guide/limitations/index.html)
before interpreting curves from sparse data.

## Install

```sh
cargo install --git https://github.com/bibymaths/ptmcurve --tag v0.6.0 --features cli
# with the hierarchical NUTS mode:
cargo install --git https://github.com/bibymaths/ptmcurve --tag v0.6.0 --features cli,bayes
```

Pure Rust, with no C or LAPACK dependencies. The command needs Rust 1.92 or
newer (the PDF backend of the figures); the library without the `plot`
feature needs 1.89.

## Use

```sh
# What is in this file? Prints the tool, version variant, sites, samples,
# rows dropped and why, and the design (or what is missing).
ptmcurve inspect "Phospho (STY)Sites.txt"

# Smooth it. The design comes from --design, an *.sdrf.tsv next to the input,
# or unambiguous sample names (e.g. EGF_15min_1); otherwise you are asked
# for a table.
ptmcurve smooth --input "Phospho (STY)Sites.txt" --design design.csv --out results/

# Any PTM, as the canonical long table:
ptmcurve smooth --input sites.csv --value-type log2-intensity --time-unit min --out results/

# The canonical long table of a tool's file:
ptmcurve convert report.parquet --out canonical.csv
```

A minimal design table:

```csv
sample,condition,replicate,time,time_unit
EGF_0_1,EGF,1,0,min
EGF_15_1,EGF,1,15,min
EGF_60_1,EGF,1,60,min
```

Every design file uses one time unit (for example s, min, h or d); times are converted
to minutes. An optional `tech_replicate` column marks repeated measurements
of one sample, such as separate enrichments.

Useful `smooth` options:

- `--grid 0,5,10,30,60`: report the curve at these times;
- `--samples 100`: draw posterior sample curves;
- `--covariance`: write the full covariance;
- `--log-warp-offset 1`: smooth in log(t + 1), for uneven grids;
- `--fixed-hyper L,SF2,SN2`: use fixed hyperparameters instead of fitting
  them;
- `--shapes`: add a parametric comparison;
- `--hierarchical`: use the NUTS mode;
- `--no-stats`, `--ref-time T`, `--stats-nsim B`: statistics (below).

Run `ptmcurve smooth --help` for the full list.

Progress goes to stderr:

- **On a terminal:** spinners while the input is read and the
  hyperparameters are fitted, then a bar with ETA over the series.
- **Not a terminal:** nothing is drawn.
- **`--progress json`:** one JSON object per line instead.
- **`--quiet`:** only warnings and errors.

Library users get the same reports through `ptmcurve::progress::Progress`
and `smooth::smooth_with_progress`.

### Output (`--out` directory)

| file | content |
|---|---|
| `curves.csv` | per series × grid time: `mean, sd, velocity_mean, velocity_sd, interpolated` |
| `series.csv` | per series: counts, observed range, `not_smoothable`, `constrained`, baseline, fit status |
| `observations.csv` | every input observation, unchanged, whether it was used, and its technical replicate (if the design has one) |
| `covariance.csv`, `samples.csv`, `shapes.csv` | optional |
| `stats.csv` | per series: log-likelihood-ratio test of a curve against noise only (simulated p-value, BH q-value) and, where replicates exist, a moderated F |
| `contrasts.csv` | per series × observed time: posterior contrast f(t) − f(t_ref) with P(> 0), P(< 0), 95 % interval and Bayesian FDR; P(velocity > 0); moderated t where replicates exist |
| `metadata.json` | provenance, and the statistics' settings and calibration diagnostics |
| `figures/` | SVG, PDF and the interactive HTML page (below) |

Statistics are on by default and never change the curves. P-values (type A)
and posterior probabilities from the GP (type B) are kept in separate,
labelled columns; see the
[statistics guide](https://bibymaths.github.io/ptmcurve/api/ptmcurve/guide/statistics/index.html)
for their assumptions. `--no-stats` turns them off.

### Figures and the interactive viewer

Every `ptmcurve smooth` run also writes `figures/` into the bundle:

| file | contents |
|---|---|
| `figures/curves.svg`, `figures/curves.pdf` | the twelve sites with the largest change: 90 % and 50 % bands, posterior mean, observations and their error bars (replicate mean ± SE, or ± known σ), one panel per site |
| `figures/curves.html` | the same figure in one self-contained page: hover values, a live length-scale slider that recomputes every curve in the browser, and (for log2 fold changes and ratios) a fold-change display |

The slider runs the library's own GP posterior, compiled to WebAssembly and
embedded in the page; no network access is needed. Next to it, a chart
shows how strongly the data support each length-scale. `--no-plot` skips
the figures.

`ptmcurve plot` redraws a bundle with other sites or options:

```sh
ptmcurve plot results/ --sites "P12345_S10,P12345_T20" --out figs/two
ptmcurve plot results/ --top 6 --rank bend --log-time 1
ptmcurve plot results/ --length-scales 10,30   # fixed-ℓ panels next to the fitted ones
```

Before drawing, the fitted curves are recomputed and compared with
`curves.csv`; a difference above 1e-8 is an error. See
[`ptmcurve::plot`](https://bibymaths.github.io/ptmcurve/api/ptmcurve/plot/index.html).

### As a library

```rust,no_run
use ptmcurve::{bundle, data::Warp, design, ingest, smooth};
use std::path::Path;

let path = Path::new("combined_site_STY_79.9663.tsv");
let ing = ingest::read(path)?;
let design = design::resolve(&ing.samples, path, Some(Path::new("design.csv")))?;
let ds = ingest::to_dataset(&ing, &design, "my-dataset", Warp::Identity)?;
let res = smooth::smooth(&ds, &smooth::SmoothOptions::default())?;
bundle::write_bundle("out", &ds, &res)?;
# Ok::<(), ptmcurve::Error>(())
```

## Supported input

| tool | file | tested on a real export |
|---|---|---|
| MaxQuant | `Phospho (STY)Sites.txt`, `evidence.txt` | yes |
| FragPipe (IonQuant) | `combined_site_<mod>.tsv` (21–24); `<mod>.tsv` without `Protein ID` (18/19) | yes |
| Spectronaut | PTM site report, Normal format | yes |
| DIA-NN | main report (`.parquet` 2.x / `.tsv` ≤ 1.9), `phosphosites_90/99.tsv` | yes / header only |
| Proteome Discoverer | PeptideGroups (2.4, 3.1) | yes |
| PEAKS | peptide export | yes |
| Skyline | long custom report | column names from Skyline source |
| mzTab 1.0 | peptide section (OpenMS) | yes |

Inputs can be `.tsv`, `.csv`, `.txt`, `.xlsx` or `.parquet`. Several of
these real fixtures contain no phosphopeptides; see
[`tests/fixtures/real/README.md`](tests/fixtures/real/README.md) for
exactly what was tested on what. If your file is not recognised, the error
names the closest formats and the columns that did not match. Please
[open an issue](https://github.com/bibymaths/ptmcurve/issues/new/choose)
with the header line.

## Documentation

* [Documentation site](https://bibymaths.github.io/ptmcurve/): API reference,
  live examples and the guide pages on
  [model](https://bibymaths.github.io/ptmcurve/api/ptmcurve/guide/model/index.html),
  [limitations](https://bibymaths.github.io/ptmcurve/api/ptmcurve/guide/limitations/index.html),
  [validation](https://bibymaths.github.io/ptmcurve/api/ptmcurve/guide/validation/index.html),
  [statistics](https://bibymaths.github.io/ptmcurve/api/ptmcurve/guide/statistics/index.html),
  [reading a bundle](docs/bundle.md) (identifiers, noise, fold changes, protein and mRNA layers)
  and
  [deviations from the Python package](https://bibymaths.github.io/ptmcurve/api/ptmcurve/guide/deviations/index.html).
* Benchmarks: [`benchmarks/`](benchmarks/), with
  [results](benchmarks/reports/RESULTS.md), the
  [synthetic study](benchmarks/reports/SYNTHETIC.md) and
  [speed](benchmarks/reports/SPEED.md).
* [CONTRIBUTING.md](CONTRIBUTING.md), including how to add a new tool or
  version, and [RELEASING.md](RELEASING.md) with the statistics gate.
* [CHANGELOG.md](CHANGELOG.md)

## Citing

See [CITATION.cff](CITATION.cff). Please also cite the methods you rely on,
listed in the model guide: Rasmussen & Williams (2006) for the GP, and
Hoffman & Gelman (2014) for NUTS if you use the hierarchical mode.

The example pages and benchmarks use public PRIDE data (Perez-Riverol et
al. 2025); if you reuse them, cite the original studies:

* de Graaf, E. L. et al. (2014). *Mol. Cell. Proteomics* 13(9), 2426–2434.
  doi:10.1074/mcp.O113.036608 (PXD000293)
* Maher, S. et al. (2024). *Sci. Data* 11, 1111.
  doi:10.1038/s41597-024-03965-y (PXD054441)
* Oliinyk, D. et al. (2024). *Mol. Syst. Biol.* 20(8), 972–995.
  doi:10.1038/s44320-024-00050-9 (PXD043370)
* Turewicz, M. et al. (2025). *Nat. Commun.* 16, 1570.
  doi:10.1038/s41467-025-56335-6 (PXD043599, PXD058852)
* Perez-Riverol, Y. et al. (2025). *Nucleic Acids Res.* 53(D1), D543–D553.
  doi:10.1093/nar/gkae1011

## License

BSD-3-Clause. See [LICENSE](LICENSE).
