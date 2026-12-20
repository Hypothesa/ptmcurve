# ptmcurve-plot

Figures and an interactive HTML viewer for a bundle written by
`ptmcurve smooth`. This tool is part of the ptmcurve repository but is not part
of the `ptmcurve` library: the library has no plotting dependencies.

For each site and condition it draws:

- the posterior mean of the curve;
- its 50 % and 90 % credible bands;
- the raw observations.

It writes:

- `<out>.svg` and `<out>.pdf`: vector output with embedded fonts;
- `<out>.html`: one self-contained file with no network access and no
  framework. It contains the figure, the curve tables and a small script with:
  - hover values: mean, SD, both intervals and nearby observations;
  - toggles for the bands and the points;
  - optionally, a **length-scale slider** (see below).

## Build

Requires Rust 1.92 or newer, because charton's PDF backend needs it. The
`ptmcurve` library itself stays at Rust 1.89.

```sh
cargo build --release -p ptmcurve-plot
# optional: the WebAssembly module for the length-scale slider
rustup target add wasm32-unknown-unknown
cargo build -p ptmcurve-wasm --target wasm32-unknown-unknown --profile wasm
```

The module is written to
`target/wasm32-unknown-unknown/wasm/ptmcurve_wasm.wasm` (about 0.6 MB).

## Use

```sh
ptmcurve smooth --input sites.tsv --design design.csv --out bundle/

# 12 sites with the largest change, all conditions, with the slider
ptmcurve-plot bundle/ --out figs/top12 \
  --wasm target/wasm32-unknown-unknown/wasm/ptmcurve_wasm.wasm

# chosen sites, two conditions
ptmcurve-plot bundle/ --out figs/three --sites P23528_S3,Q13283_S230,P04792_S15 \
  --conditions "SH-SY5Y/NTRK1+NGF,SH-SY5Y/NTRK2+BDNF"

# the same sites at the fitted length-scale and at fixed 30 and 10 min
ptmcurve-plot bundle/ --out figs/compare --sites P23528_S3 --length-scales 30,10
```

`--rank bend` ranks sites by their departure from a straight line, and
`--min-times` ranks only sites observed at enough distinct times. See
`ptmcurve-plot --help` for all options.

For uneven designs (say 0, 10, 45 min and 24 h), `--log-time 10` draws
time as log10(time + 10 min). The SVG and PDF label the axis that way. The
HTML viewer puts ticks at the observed time points and labels them in time
units. This changes only the drawing. To *smooth* on a log time axis, use
`ptmcurve smooth --log-warp-offset`; ℓ is then in log-time units, and the
viewer says so.

Pages made this way for every benchmarked dataset are in
[`docs/gallery/`](../docs/gallery/), with the exact commands.

## What the figures show, and how they are checked

The bundle is read back into a `ptmcurve::data::Dataset`. Every curve drawn
at a length-scale other than the fitted one is computed by the library's
own `GpPosterior`. The other hyperparameters (signal, noise and replicate
variances) stay at their fitted values. Before writing anything, the tool
recomputes the fitted curves and compares them with the bundle's
`curves.csv`. If they differ by more than 1e-8 it stops.

## The length-scale slider

The length-scale ℓ sets how fast a curve can change. `ptmcurve smooth`
fits ℓ once for the whole dataset (pooled empirical Bayes). With 2–3 time
points per series, the fitted ℓ is often longer than the experiment, so the
curves come out nearly straight. That is what the data support. The slider
shows what the same data would look like under other values of ℓ:

- **Curves:** each slider move recomputes every curve in the browser. The
  calculation is the library's `GpPosterior`, compiled to WebAssembly
  (`ptmcurve-wasm`); it is not a copy written in JavaScript. It agrees with
  the native build to within 2e-14 on the gallery pages.
- **Plausibility of ℓ:** the chart under the slider shows the pooled log
  posterior of ℓ, relative to the fitted value. It is computed over every
  series in the fit, with the other hyperparameters fixed. A drop of more
  than a few units means the data reject that ℓ. For example, on the
  PXD000293 gallery page (fitted ℓ = 8.4 min), ℓ = 30 min scores −1,696.6.
- **Fixed axes:** the y axes do not rescale, so curves can leave the panel.

### Why the module needs no JavaScript glue

`ptmcurve-wasm` exports plain C-ABI functions (`alloc`, `dealloc` and
`posterior`) over `f64` buffers. The library depends on `argmin`, which
links `wasm-bindgen` on wasm32. Its imports are only reached by code the
viewer never calls. The page therefore supplies stubs that throw if called,
and has no other dependency. The repository's `.cargo/config.toml` selects
getrandom's "unsupported" backend for wasm32. ptmcurve never draws OS
randomness: all seeds are explicit.

## Limits

- **Technical replicates:** bundles written before the `tech_replicate`
  column was added to `observations.csv` cannot be redrawn if the fit has
  a technical-replicate variance. The tool refuses them instead of
  drawing different curves.
- **Hierarchical mode:** not supported. The tool uses the pooled
  hyperparameters in `metadata.json`.
- **File size:** an HTML file with the slider is about 1 MB, mostly the
  embedded module.
- **Fonts:** charton embeds Inter (SIL Open Font License 1.1) in the PDFs.
  cargo-deny does not check font licences.

## Licence

BSD-3-Clause, like ptmcurve.
