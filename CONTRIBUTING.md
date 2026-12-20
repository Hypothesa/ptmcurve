# Contributing

Thank you for helping. Bug reports, real example files and code are all
welcome. Please follow the [Code of Conduct](CODE_OF_CONDUCT.md).

## Ground rules

* **Never guess about data.** If a value, column or design can't be read
  without assumptions, fail with an error that says what is missing. Don't
  pick a default. Observations are never dropped, imputed or altered
  without being counted and reported.
* **No unverified claims.** Every column name, version boundary and citation
  needs a source: a real file, vendor documentation, or the paper itself.
  Say in the code which one it was.
* **Small commits** with [Conventional Commit](https://www.conventionalcommits.org)
  messages (`feat:`, `fix:`, `docs:`, …). `git cliff` drafts the changelog
  from them; edit the draft into a readable release section before a
  release.

## Development

Requires Rust ≥ 1.89 (edition 2024). The dependencies set that minimum:
`calamine` ≥ 0.39 (the first release without known parser advisories) needs
1.89, `argmin` 0.11 needs 1.87, and `nuts-rs` and `proptest` need 1.88.

```sh
cargo fmt --all
cargo clippy --all-targets --all-features -- -D warnings
cargo test --all-features            # the hierarchical test takes ~30 s in debug
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --all-features
```

CI runs the same commands on Linux, macOS and Windows. It also checks that
everything builds with Rust 1.89, and runs `cargo deny`.

The repository is a workspace. Plain `cargo` commands in the root build only
the library. The two tools are separate members, so the library keeps no
plotting dependencies and its MSRV:

```sh
cargo clippy -p ptmcurve-plot --all-targets -- -D warnings      # needs Rust ≥ 1.92
cargo clippy -p ptmcurve-wasm --target wasm32-unknown-unknown -- -D warnings
cargo build -p ptmcurve-wasm --target wasm32-unknown-unknown --profile wasm
```

The pages in `docs/gallery/` are generated; `docs/gallery/README.md` lists
the commands. Regenerate them when the posterior, the plotter or the viewer
changes.

## Adding a tool or a new version of one

Support for a new tool or version is a normaliser plus a fixture. Users never
configure column names.

1. **Get a real export.** It must come from the tool itself, be small (well
   under 1 MB; a header-preserving row subset is fine), and carry a licence
   that allows redistribution (CC0, CC-BY, MIT, Apache-2.0, BSD). Put it
   under `tests/fixtures/real/<tool>/` **unchanged**. Add a row to
   `tests/fixtures/real/README.md`: source URL and commit, licence, tool
   version, whether it contains phospho, SHA-256 prefix. Do not open the
   file in Excel or re-save it with pandas or R: they rewrite headers and
   missing values.
2. **Write or extend the normaliser** in `src/ingest/<tool>.rs`. It
   implements the `ingest::Normaliser` trait:
   * `signatures()`: one `Signature` per layout variant. `required` lists
     columns that every file of that variant has; `forbidden` lists columns
     that tell it apart from neighbouring variants. `versions` says exactly
     what the variant was tested on (fixture path, tool version).
   * `normalise()`: produce `CanonicalRow`s. Use the strict helpers in
     `src/ingest/common.rs`, where unreadable cells are errors. Count every
     dropped row in `dropped` with a reason, and add a `notes` entry for
     every convention applied (log transform, which quantity column, how
     sites are keyed).
   * Document the conventions in the module docs, and say which parts were
     verified on a real file and which come only from documentation.
3. **Register it** in `registry()` in `src/ingest/mod.rs`.
4. **Test it** in `tests/real_fixtures.rs`. Check the detected tool and
   variant, a few values against the raw file, and the dropped counts. Add a
   near-miss case to `tests/ingest.rs` if the new signature sits close to an
   existing one.
5. Update the table of supported formats in `src/ingest/mod.rs` and the
   README.

If no openly licensed phospho file exists, you may test phospho parsing on a
small synthetic file that keeps the real headers. Label it synthetic in the
test and in the module docs.

## Pull requests

* Keep each PR to one change. Include tests.
* Say how you verified any new column name or version boundary.
* CI must be green.
