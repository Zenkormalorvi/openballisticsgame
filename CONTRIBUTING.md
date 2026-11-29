# Contributing

Contributions are accepted under the Mozilla Public License 2.0. By submitting
a contribution you agree that it is licensed under the MPL-2.0, the same
license as the project.

## Setup

Install a stable Rust toolchain with [rustup](https://rustup.rs). The minimum
supported Rust version is declared as `rust-version` in the root `Cargo.toml`.

## Checks

Every change must pass:

```
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --all-features -- -D warnings
cargo test --workspace --all-features
cargo test --workspace --no-default-features
cargo doc --workspace --no-deps --all-features
sh scripts/check-license-headers.sh
cargo deny check
```

## Style

- Every source file starts with the MPL-2.0 notice from Exhibit A of the
  license. Do not add copyright lines naming individuals; if one is needed, use
  "The openballistics contributors".
- Library code must not panic: no `unwrap`, `expect`, `panic!`, or indexing
  that can fail. Fallible functions return `Result` with a typed error.
- Use `f64` and SI units internally. Unit conversion happens at the API
  boundary through unit types.
- Every equation cites its source by author, title, and section or equation
  number.
- Test expectations must come from closed-form solutions, published
  references, or independent derivations, never from the code under test.
- Dependencies must use permissive licenses compatible with the MPL-2.0
  (`cargo deny check` enforces this).
- Commit messages use a conventional prefix (`feat:`, `fix:`, `test:`,
  `docs:`, `refactor:`, `chore:`) and an imperative subject under 72
  characters. Add a line to `CHANGELOG.md` under "Unreleased" for every
  user-visible change.
