# Gallery: interactive results on public time courses

One self-contained HTML page per benchmarked dataset ([index](index.html)).
Open a page in any browser: no server or network access is needed. Each
page shows twelve sites with:

- the posterior mean, 50 % and 90 % bands, and every raw observation with
  error bars where the data define them (replicate mean ± 1 SE, or ± a known
  σ; the two fold-change datasets have one value per time and no bars);
- values on hover;
- a **length-scale slider** that recomputes all curves in the browser with
  `ptmcurve`'s posterior, compiled to WebAssembly (`ptmcurve-wasm`);
- beside the slider, the pooled log posterior of the whole dataset at each
  length-scale, relative to the fitted value;
- on the two fold-change pages, a fold-change display (the same log axis
  relabelled as 2^y).

The WebAssembly curves agree with the native ones to ≤ 2e-14 on every page.

## How the pages were made

Version 0.5.0. The smoothing uses default options unless listed:

| page | input | `ptmcurve smooth` | `ptmcurve plot` |
|---|---|---|---|
| PXD000293 | `Phospho (STY)Sites.txt` (MaxQuant), design `benchmarks/designs/PXD000293.csv` | — | `--min-times 4` |
| PXD054441 | `STY_79.9663.tsv` (FragPipe), design `benchmarks/designs/PXD054441_phospho.csv` | `--log-warp-offset 10` | `--min-times 4 --conditions SH-SY5Y/NTRK1+NGF,SH-SY5Y/NTRK2+BDNF,SH-SY5Y/NTRK3+NT-3` |
| PXD043370 | long table from the authors' collapsed site matrix, control conditions (`CTRL`, `CTRL_400nM`) removed | `--value-type log2-intensity --time-unit h` | `--min-times 3` |
| PXD043599 | long table from the authors' fold changes, capped values set missing | `--value-type log2-fc --time-unit min` | `--min-times 5 --log-time 1 --columns 2` |
| PXD058852 | long table from the authors' fold changes (no insulin) | `--value-type log2-fc --time-unit min` | `--min-times 3 --log-time 1 --columns 2` |

The committed PXD043370 page was drawn before long tables were converted to
minutes: its axis is in hours, and regenerating it gives minutes.

The long tables are written by `benchmarks/harness` (`convert`) from the
authors' tables deposited in PRIDE; `benchmarks/reports/` names each file
and records the dataset's provenance and decisions. PXD054441 is drawn on a
log time axis, log10(time + 10 min), because its bundle was smoothed under
that warp; the two fold-change pages ask for one with `--log-time 1`.

Sites are the twelve with the largest change from the first time point
beyond one posterior SD (`--rank change`, the default). They are chosen
among sites observed at the `--min-times` distinct times in every plotted
condition. That makes the pages show the clearest dynamics, not typical
sites.

### What differs from the benchmark runs

- **PXD000293:** the page shows raw intensities as deposited. The
  benchmark's headline numbers use per-sample median centring
  (`--center-samples` in the harness); `ptmcurve` itself does no
  normalisation.
- **PXD054441:** smoothed in log(t + 10 min), the benchmark's warp variant.
  Its fitted ℓ is therefore in log-time units. Only the three SH-SY5Y
  conditions are drawn, but all nine conditions are in the fit.
- **PXD043599, PXD058852:** pooled fold changes have one value per time
  point and no replicate spread. Large single-point swings are shrunk
  strongly towards the pooled prior; that is the model working as
  specified, not a fit failure.

## Data

Public PRIDE datasets (Perez-Riverol et al. 2025), used as deposited.

* de Graaf, E. L., Giansanti, P., Altelaar, A. F. M. & Heck, A. J. R.
  (2014). *Mol. Cell. Proteomics* 13(9), 2426–2434.
  doi:10.1074/mcp.O113.036608 (PXD000293)
* Maher, S., Wynne, K. J., Zhernovkov, V. & Halász, M. (2024). *Sci. Data*
  11, 1111. doi:10.1038/s41597-024-03965-y (PXD054441)
* Oliinyk, D. et al. (2024). *Mol. Syst. Biol.* 20(8), 972–995.
  doi:10.1038/s44320-024-00050-9 (PXD043370)
* Turewicz, M. et al. (2025). *Nat. Commun.* 16, 1570.
  doi:10.1038/s41467-025-56335-6 (PXD043599, PXD058852)
* Perez-Riverol, Y. et al. (2025). *Nucleic Acids Res.* 53(D1), D543–D553.
  doi:10.1093/nar/gkae1011
