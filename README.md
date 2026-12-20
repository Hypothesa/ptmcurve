<p align="center">
  <img src="https://raw.githubusercontent.com/bibymaths/ptmcurve/main/docs/assets/logo.png" alt="ptmcurve logo" width="200" />
</p>

<p align="center">
  <a href="https://github.com/bibymaths/ptmcurve/actions/workflows/ci.yml"><img src="https://github.com/bibymaths/ptmcurve/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <img src="https://img.shields.io/badge/rust-1.89%2B-orange" alt="MSRV 1.89">
  <img src="https://img.shields.io/badge/license-BSD--3--Clause-blue" alt="BSD-3-Clause">
</p>

# ptmcurve

Smooth curves with calibrated uncertainty for **sparse PTM time series**:
2–3 time points per site is the case it is built for.

Formerly phospho-velocity.

For every (site, condition) series, `ptmcurve` fits a Gaussian process with
a Matérn 5/2 kernel and reports, on a time grid:
- the curve: posterior mean and SD, with flags saying where an estimate
  rests on data and where on the prior;
- optionally, the full covariance and sample curves;
- as a by-product, the time derivative (velocity) from the same posterior.

The model knows nothing specific to phosphorylation: it works for any PTM
site time series (phosphorylation, acetylation, ubiquitination, …) given
as a long table (`site_id, condition, replicate, time, value[, sigma]`,
passed to `ptmcurve smooth --input` with `--value-type` and `--time-unit`).
The automatic file readers below currently recognise phospho site reports
only; with them you supply only the experimental design.

> **Status:** pre-release (0.3.0, not yet on crates.io). The Python package
> (≤ 0.2) is replaced by this Rust crate. See
> [deviations](https://docs.rs/ptmcurve/latest/ptmcurve/guide/deviations/index.html)
> for what changed and which bugs were fixed.

## What it does and doesn't do

* ✅ Reads phospho site reports from MaxQuant, FragPipe, Spectronaut, DIA-NN,
  Proteome Discoverer, PEAKS, Skyline and mzTab output. The tool and its
  version are detected from the columns, with no configuration.
* ✅ Fits hyperparameters across all series: pooled empirical Bayes by
  default, or hierarchical full Bayes with NUTS (feature `bayes`).
* ✅ Never imputes or silently drops observations. Missing values stay
  missing and are counted, and every filter is reported.
* ✅ Records full provenance in `metadata.json`: input file SHA-256, tool,
  design source, hyperparameters, options and seed.
* ❌ No normalisation, mechanistic modelling, kinase networks or unified
  time grids. Those are out of scope.
* ❌ No extrapolation beyond a series' observed range unless asked for.

## Install

```sh
cargo install --git https://github.com/bibymaths/ptmcurve --features cli
# with the hierarchical NUTS mode:
cargo install --git https://github.com/bibymaths/ptmcurve --features cli,bayes
```

Pure Rust, with no C or LAPACK dependencies.

## Use

```sh
# What is in this file? Prints the tool, version variant, sites, samples,
# rows dropped and why, and the design (or what is missing).
ptmcurve inspect "Phospho (STY)Sites.txt"

# Smooth it. The design comes from --design, an *.sdrf.tsv next to the input,
# or unambiguous sample names (e.g. EGF_15min_1); otherwise you are asked
# for a table.
ptmcurve smooth --input "Phospho (STY)Sites.txt" --design design.csv --out results/

# The canonical long table only:
ptmcurve convert report.parquet --out canonical.csv
```

A minimal design table:

```csv
sample,condition,replicate,time,time_unit
EGF_0_1,EGF,1,0,min
EGF_15_1,EGF,1,15,min
EGF_60_1,EGF,1,60,min
```

Useful `smooth` options:
- `--grid 0,5,10,30,60`: report the curve at these times;
- `--samples 100`: draw posterior sample curves;
- `--covariance`: write the full covariance;
- `--log-warp-offset 1`: smooth in log(t + 1);
- `--shapes`: add a parametric comparison;
- `--hierarchical`: use the NUTS mode.

Run `ptmcurve smooth --help` for the full list.

Progress goes to stderr. A terminal shows spinners while the input is read
and the hyperparameters are fitted, then a bar with ETA over the series.
Nothing is drawn when stderr is not a terminal. `--progress json` writes
one JSON object per line instead, and `--quiet` shows only warnings and
errors. Library users get the same reports through
`ptmcurve::progress::Progress` and `smooth::smooth_with_progress`.

### Output (`--out` directory)

| file | content |
|---|---|
| `curves.csv` | per series × grid time: `mean, sd, velocity_mean, velocity_sd, interpolated` |
| `series.csv` | per series: counts, observed range, `not_smoothable`, `constrained`, baseline |
| `observations.csv` | every input observation, unchanged, whether it was used, and its technical replicate (if the design has one) |
| `covariance.csv`, `samples.csv`, `shapes.csv` | optional |
| `metadata.json` | provenance |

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

* API and model: `cargo doc --open --all-features`, or docs.rs once released.
  The guide pages cover
  [model](https://docs.rs/ptmcurve/latest/ptmcurve/guide/model/index.html),
  [limitations](https://docs.rs/ptmcurve/latest/ptmcurve/guide/limitations/index.html)
  and
  [deviations from the Python package](https://docs.rs/ptmcurve/latest/ptmcurve/guide/deviations/index.html).
* [CONTRIBUTING.md](CONTRIBUTING.md), including how to add a new tool or
  version.
* [CHANGELOG.md](CHANGELOG.md)

## Citing

See [CITATION.cff](CITATION.cff). Please also cite the methods you rely on,
listed in the model guide: Rasmussen & Williams (2006) for the GP, and
Hoffman & Gelman (2014) for NUTS if you use the hierarchical mode.

## License

BSD-3-Clause. See [LICENSE](LICENSE).
