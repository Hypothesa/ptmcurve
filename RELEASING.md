# Releasing

A release is cut from a green `main`. Nothing below publishes by itself:
publishing happens only when a GitHub release is published for the tag:
`.github/workflows/publish.yml` publishes the crate to crates.io, and
`.github/workflows/release.yml` publishes the Python wheels to PyPI.

## 1. Checks

```sh
cargo fmt --all --check
cargo clippy --all-targets --all-features -- -D warnings
cargo clippy --all-targets --no-default-features -- -D warnings
cargo test --release --all-features
cargo test --release --no-default-features
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --all-features
cargo deny check
cargo +1.89 check --locked --all-targets --features xlsx,parquet,bayes   # MSRV, library
```

## 2. The statistics gate (mandatory)

Statistics are on by default, so every release must pass the gate. It is
also required for every new kernel, every change to the likelihood, noise
model, hyperparameter fit or data handling, and every new dataset adapter.

- [ ] `cargo test --release --test stats_gate` passes. It runs, for **every**
      `KernelKind` variant (enumerated automatically):
  - [ ] Student t and F distribution functions against reference values;
  - [ ] Smyth's moment estimators against the simulation targets;
  - [ ] null calibration of the log-likelihood ratio on the design patterns
        and pooled fits of the five benchmark datasets, 20 000 flat series
        per dataset and kernel, each with its own reference sample
        (B = 9999): rejection rate at α = 0.05 within [0.04, 0.06] and
        KS p > 0.01 (why independent references: `docs/statistics.md`);
  - [ ] the shared-reference table (production path, 20 seeds) is printed
        for information; it has no pass/fail criterion;
  - [ ] the gate covers every kernel (a new variant fails to compile);
  - [ ] cached null = uncached simulation with the same seed;
  - [ ] coverage of the 95 % contrast intervals: 0.95 ± 0.01;
  - [ ] power and realised FDR (reported, printed with `--nocapture`).
- [ ] `cargo test --release --features cli --test cli_stats` passes:
      `--no-stats` output is byte-identical to the previous output apart from
      the statistics flag, and the curves are unchanged with statistics on.
- [ ] The real-data summary is regenerated and read (no scientific claims):
      `benchmarks/run_stats.sh` (see the script header for the inputs), then
      check `benchmarks/reports/STATS.md`: series with q < 0.05, π₀, the
      p-value histograms and warnings, and the runtime added per dataset and
      kernel.
- [ ] If a calibration fails: stop, report it, and do not tune the test.

## 3. Version, changelog, tag

- [ ] Set the version in `Cargo.toml` and `ptmcurve-py/Cargo.toml` (the same
      version; release.yml checks it), and in `.zenodo.json` / `CITATION.cff`.
- [ ] Finish the `CHANGELOG.md` section (draft with `git cliff`).
- [ ] Tag `v<version>` on the green `main` and publish a GitHub release for
      the tag; the publish workflow checks the tag against `Cargo.toml`,
      runs the tests and publishes to crates.io.

## 4. Python package (PyPI)

`release.yml` runs on the same published release: it checks the tag against
both `Cargo.toml` files, runs `ci.yml` on the tag, builds and smoke-tests the
wheels (`.github/workflows/wheels.yml`: Linux x86_64 and aarch64, macOS
x86_64 and arm64, Windows x86_64; one abi3 wheel per platform for Python
≥ 3.11), attaches them to the GitHub release and uploads them to PyPI.

Once, before the first Python release:

- [ ] On pypi.org, Account → Publishing → add a pending trusted publisher:
      project `ptmcurve`, owner `bibymaths`, repository `ptmcurve`, workflow
      `release.yml`, environment `pypi`. No API token is stored anywhere.
- [ ] On GitHub, Settings → Environments → create `pypi` and require a
      reviewer, so every upload waits for an approval.

Before each release, run `wheels.yml` by hand (Actions → wheels → Run
workflow) on `main` and check that every wheel and smoke test is green.

No sdist is published: maturin copies the core's `Cargo.toml` into it with
the bench target `smooth`, but not `benches/smooth.rs`, which the crate's
`include` list leaves out, so no wheel can be built from it. Adding
`"/benches/smooth.rs"` to `include` in `Cargo.toml` would make an sdist
possible.
