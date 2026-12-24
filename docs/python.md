# Use it from Python

`import ptmcurve` gives the `ptmcurve` commands as functions and reads a bundle
as pandas DataFrames. The work runs in Rust (the GIL is released) and calls the
crate's functions in the order the command line calls them, so the bundle is the
one `ptmcurve smooth` writes for the same input and options.

## Install

From a checkout (Rust ≥ 1.92 and Python ≥ 3.11):

```sh
cd ptmcurve-py
pip install "maturin>=1.7,<2"
maturin develop --release          # add --features bayes for hierarchical=True
```

## Example

```python
import logging

import ptmcurve

logging.basicConfig(level="INFO")  # show ptmcurve's messages, as the command line does

# An invented long table: one site, two replicates, four times in minutes.
rows = ["site_id,condition,replicate,time,value"]
for rep, shift in (("r1", 0.0), ("r2", 0.1)):
    for t, v in ((0, 0.0), (5, 0.9), (15, 1.4), (60, 0.3)):
        rows.append(f"P04637_S15,EGF,{rep},{t},{v + shift}")
open("sites.csv", "w").write("\n".join(rows) + "\n")

# ptmcurve smooth --input sites.csv --out bundle --value-type log2-fc --time-unit min
bundle = ptmcurve.smooth("sites.csv", "bundle", value_type="log2-fc", time_unit="min")

print(bundle.curves[["site_id", "time", "mean", "sd", "velocity_mean"]].head())
print(bundle.stats[["site_id", "q_mod_f"]])     # None with no_stats=True
print(bundle.metadata["hyper"])

# Any bundle folder, written here or by the command line:
again = ptmcurve.Bundle("bundle")
assert again.observations.shape[0] == 8
```

## What is there

| Python | command | returns |
|---|---|---|
| `ptmcurve.convert(file, out, design=None)` | `ptmcurve convert FILE --out OUT` | `Converted(path, dropped, notes, design)`: the CSV's `Path`, rows dropped by reason, the reader's notes, and with `design=` the design resolved as `ptmcurve inspect --design` reports it |
| `ptmcurve.entities(input, out, entity_kind="ptm_site")` | `ptmcurve entities --input INPUT --out OUT` | the CSV's `Path` |
| `ptmcurve.smooth(input, out, value_type=None, time_unit=None, id_map=None, **options)` | `ptmcurve smooth --input INPUT --out OUT ...` | `Bundle(out)` |
| `ptmcurve.plot(bundle, out=None, sites=None, top=12, rank="change", ...)` | `ptmcurve plot BUNDLE [--out OUT] ...` | `{"svg": Path, "pdf": Path, "html": Path}` |
| `ptmcurve.inspect(file, design=None)` | `ptmcurve inspect FILE [--design D]` | the report the command prints, as a dict |
| `ptmcurve.Bundle(folder)` | — | `.curves`, `.series`, `.observations`, `.stats`, `.contrasts`, `.shapes`, `.samples`, `.covariance` (DataFrames; `stats` and `contrasts` are `None` without statistics, the last three unless `smooth` was asked for them), `.metadata` (dict), `.page()` (`figures/curves.html`, the page with the length-scale slider) |

Every option of `smooth` is the command's option with `-` written `_`, and
the same default: `design=`, `entity_kind=`, `min_localization_prob=`,
`dataset_id=`, `log_warp_offset=`, `mean_model=`, `grid=[...]`,
`extrapolate=True`, `samples=`, `covariance=True`, `shapes=True`, `seed=`,
`no_stats=True`, `ref_time=`, `stats_nsim=`, `kernel=`, `scale=`,
`noise=` (`"pooled"`, the default, or the opt-in `"per_series"`),
`fixed_hyper=(L, SF2, SN2)`, `hierarchical=True`, `num_tune=`, `num_draws=`,
`num_chains=`, `max_tree_depth=`, `keep_draws=`, `no_plot=True`. `ptmcurve
smooth --help` describes them. `progress=` takes a callable that gets
`{"stage", "done", "total", "non_converged"}` while the curves are fitted.
The options of `plot` are the command's in the same way: `min_times=`,
`conditions=[...]`, `columns=`, `length_scales=[...]`, `log_time=OFFSET`,
`linear_time=True`, `slider=False` (`--no-slider`).

Messages go to the `logging` logger `"ptmcurve"` with the command line's text;
`RUST_LOG` sets the filter as for the binary. An error raises
`ptmcurve.PtmcurveError` with the message the command line prints after
`error:`; a bad argument value raises `ValueError`. Tables are read from the
bundle's CSV files (columns: [`docs/bundle.md`](bundle.md)): empty fields are
missing, `inf` is infinite, ids and labels stay text.
