## What and why

<!-- One change per PR. Link the issue if there is one. -->

## How it was verified

<!-- Tests added or changed. For new column names, version boundaries or citations:
     the real file, vendor documentation or paper that confirms them. -->

## Checklist

- [ ] `cargo fmt --all` and `cargo clippy --all-targets --all-features -- -D warnings` are clean
- [ ] `cargo test --all-features` passes
- [ ] Public items are documented (`RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --all-features`)
- [ ] No observation is dropped, imputed or altered without being counted and reported
- [ ] New fixtures are unmodified real exports, with source and licence in `tests/fixtures/real/README.md`
- [ ] Commit messages follow Conventional Commits (for the changelog)
