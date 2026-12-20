How well the curves and their bands hold up: on real time courses, and on
synthetic data with a known true curve.

Full reports, raw outputs and the harness are in the repository under
[`benchmarks/`](https://github.com/bibymaths/ptmcurve/tree/main/benchmarks).
Every number on this page comes from those files.

# Interactive results

For each benchmarked dataset, an interactive page shows selected sites with
their curves, 50 % and 90 % bands and raw observations. A **live
length-scale slider** recomputes every curve in the browser. The
computation is the library's own posterior, compiled to WebAssembly, so
you can see how the curves would change under other values of ℓ. Beside the
slider, a chart shows how strongly the data support each value.

| dataset | page |
|---|---|
| all five | [gallery](https://bibymaths.github.io/ptmcurve/gallery/) |
| PXD000293, Jurkat T cells + PGE2, 6 time points | [PXD000293](https://bibymaths.github.io/ptmcurve/gallery/PXD000293.html) |
| PXD054441, neuroblastoma NTRK signalling, 4 time points | [PXD054441](https://bibymaths.github.io/ptmcurve/gallery/PXD054441.html) |
| PXD043370, CML cells and four tyrosine-kinase inhibitors, 4 time points | [PXD043370](https://bibymaths.github.io/ptmcurve/gallery/PXD043370.html) |
| PXD043599, insulin time course, 7 time points (pooled fold changes) | [PXD043599](https://bibymaths.github.io/ptmcurve/gallery/PXD043599.html) |
| PXD058852, no-insulin control, 4 time points (pooled fold changes) | [PXD058852](https://bibymaths.github.io/ptmcurve/gallery/PXD058852.html) |

Each page is one self-contained HTML file with no network access. The same
files are in the repository under `docs/gallery/` and open in any browser.
They are made with `ptmcurve-plot` (see its README); how each page was made
is listed in `docs/gallery/README.md`.

# Real data: subsample benchmark

Each time course is reduced to 2, 3 or 4 of its time points, and the
held-out interior time points are predicted. Hyperparameters are refitted
on each training subset.

- **Point accuracy** is compared with linear and PCHIP interpolation
  (Fritsch & Carlson 1980).
- **Coverage** is the share of held-out values (replicate means) inside the central
  50 % and 90 % predictive intervals.

All fits converged, except 3 of 38 on PXD043599 as deposited (capped fold
changes, below).

| dataset | k | RMSE GP / linear | coverage 50 % / 90 % |
|---|---|---|---|
| PXD000293 (sample-centred) | 2 / 3 / 4 | 0.785 / 0.796 · 0.757 / 0.778 · 0.747 / 0.771 | 0.545 / 0.881 · 0.590 / 0.912 · 0.591 / 0.915 |
| PXD054441 | 2 / 3 | 0.738 / 0.792 · 0.700 / 0.752 | 0.601 / 0.894 · 0.654 / 0.923 |
| PXD043370 | 2 / 3 | 1.044 / 1.042 · 1.022 / 1.040 | 0.571 / 0.870 · 0.612 / 0.895 |
| PXD043599 (capped values missing) | 2 / 3 / 4 | 0.561 / 0.516 · 0.505 / 0.489 · 0.464 / 0.480 | not assessable |
| PXD058852 | 2 / 3 | 0.258 / 0.253 · 0.253 / 0.288 | not assessable |

- **90 % intervals are close to nominal** on every dataset where coverage
  can be assessed (0.87–0.93).
- **50 % intervals are too wide** (0.55–0.66), because the errors are
  heavier-tailed than Gaussian.
- **Point accuracy:** the GP beats linear interpolation by 1–7 % on
  PXD000293 and PXD054441 (8 % with a log time warp on PXD054441). On
  PXD043370 it is equal at k = 2 and 2 % better at k = 3. On the pooled
  fold changes it is worse than linear at k = 2 (by 9 % on PXD043599, 2 %
  on PXD058852). At k = 3 it is
  worse on PXD043599 but 12 % better on the no-insulin control
  PXD058852. At
  k = 4 it is 3 % better on PXD043599.
- **Fold-change data:** coverage cannot be assessed on pooled fold changes,
  which have no replicate spread.
- **Flat control series:** on the no-insulin control (PXD058852) the
  smoother flags fewer series than chance would. It does not invent
  dynamics.

Details, the protein-normalised variant of PXD054441 and the capped
PXD043599 values are in
[`benchmarks/reports/RESULTS.md`](https://github.com/bibymaths/ptmcurve/blob/main/benchmarks/reports/RESULTS.md).

# Synthetic data: known true curves

Here the true curve is known, so coverage is measured for the curve
itself, not for new measurements. Each configuration has 2,000 series, 3
replicates per time and noise variance 0.1. See
[`benchmarks/reports/SYNTHETIC.md`](https://github.com/bibymaths/ptmcurve/blob/main/benchmarks/reports/SYNTHETIC.md).

* **≥ 3 time points, data drawn from the model:**
  - the bands cover the true curve at 0.47–0.51 (50 %) and 0.87–0.91 (90 %);
  - the length-scale is recovered;
  - the mean beats linear interpolation by 0.5–16 %.
* **2 time points:**
  - the length-scale is set by its prior (half the span), whatever the
    truth;
  - for faster true dynamics, the 90 % band covers the truth only 56–75 %
    of the time;
  - `ptmcurve smooth` warns in this case.
* **Pulses shorter than the sampling interval** cannot be recovered. The
  mean falls back to the baseline between observations, and linear
  interpolation is more accurate. The bands stay wide (90 % coverage
  0.96–0.98).

# Speed

On 2 × AMD EPYC 7451 (96 threads):

- `smooth` with fixed hyperparameters takes 0.84 s for 100,000 three-point
  series;
- pooled empirical Bayes takes 3.4 s for 10,000 series.

See
[`benchmarks/reports/SPEED.md`](https://github.com/bibymaths/ptmcurve/blob/main/benchmarks/reports/SPEED.md).

# Datasets

All are public PRIDE datasets (Perez-Riverol et al. 2025). They were used
as deposited, and no raw files were reprocessed. Times come from the
deposited metadata or the publication.

| PRIDE | tool | times | reference |
|---|---|---|---|
| PXD000293 | MaxQuant 1.3.0.5 | 0, 5, 10, 20, 30, 60 min | de Graaf et al. 2014 |
| PXD054441 | FragPipe 18/19.1 | 0, 10, 45 min, 24 h | Maher et al. 2024 |
| PXD043370 | Spectronaut 17.2 | 1, 3, 6, 12 h | Oliinyk et al. 2024 |
| PXD043599 | Proteome Discoverer 3.0 (authors' source data) | 0, 1, 2.5, 5, 15, 30, 60 min | Turewicz et al. 2025 |
| PXD058852 | Proteome Discoverer 3.1 (authors' source data) | 0, 2.5, 15, 60 min | Turewicz et al. 2025 |

PXD000901 (Creixell et al. 2015) is used only as a MaxQuant format check
and to calibrate the noise model. It has no time axis.

# References

* Creixell, P. et al. (2015). Kinome-wide decoding of network-attacking
  mutations rewiring cancer signaling. *Cell* 163(1), 202–217.
  doi:10.1016/j.cell.2015.08.056
* de Graaf, E. L., Giansanti, P., Altelaar, A. F. M. & Heck, A. J. R.
  (2014). Single-step enrichment by Ti⁴⁺-IMAC and label-free quantitation
  enables in-depth monitoring of phosphorylation dynamics with high
  reproducibility and temporal resolution. *Mol. Cell. Proteomics* 13(9),
  2426–2434. doi:10.1074/mcp.O113.036608
* Fritsch, F. N. & Carlson, R. E. (1980). Monotone piecewise cubic
  interpolation. *SIAM J. Numer. Anal.* 17(2), 238–246. doi:10.1137/0717021
* Maher, S., Wynne, K. J., Zhernovkov, V. & Halász, M. (2024). A temporal
  (phospho-)proteomic dataset of neurotrophic receptor tyrosine kinase
  signalling in neuroblastoma. *Sci. Data* 11, 1111.
  doi:10.1038/s41597-024-03965-y
* Oliinyk, D. et al. (2024). µPhos: a scalable and sensitive platform for
  high-dimensional phosphoproteomics. *Mol. Syst. Biol.* 20(8), 972–995.
  doi:10.1038/s44320-024-00050-9
* Perez-Riverol, Y. et al. (2025). The PRIDE database at 20 years: 2025
  update. *Nucleic Acids Res.* 53(D1), D543–D553. doi:10.1093/nar/gkae1011
* Turewicz, M. et al. (2025). Temporal phosphoproteomics reveals circuitry
  of phased propagation in insulin signaling. *Nat. Commun.* 16, 1570.
  doi:10.1038/s41467-025-56335-6
