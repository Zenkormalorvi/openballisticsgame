# Contributing

Contributions are accepted under the Mozilla Public License 2.0. By submitting
a contribution you agree that it is licensed under the MPL-2.0, the same
license as the project.

## Setup

Install a stable Rust toolchain with [rustup](https://rustup.rs). The minimum
supported Rust version is declared as `rust-version` in the root `Cargo.toml`.

For the JavaScript and TypeScript package, also install Node 22.18 or later,
the `wasm32-unknown-unknown` target (`rustup target add
wasm32-unknown-unknown`) and [wasm-pack](https://github.com/rustwasm/wasm-pack).

## Checks

Every change must pass:

```
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --all-features -- -D warnings
cargo test --workspace --all-features
cargo test --workspace --no-default-features
cargo test -p openballistics
cargo test -p openballistics --no-default-features
cargo test -p openballistics --no-default-features --features six-dof
cargo clippy -p openballistics --all-targets -- -D warnings
cargo doc --workspace --no-deps --all-features
sh scripts/check-license-headers.sh
cargo deny check
```

(The WebAssembly crate enables the optional `six-dof` feature of the core,
so the workspace commands always build it; the `-p openballistics` commands
check the core with and without it.)

and, for the JavaScript and TypeScript package:

```
node scripts/sync-version.mjs --check
npm ci
node scripts/check-npm-licenses.mjs
npm run build --workspace openballistics
npm run typecheck --workspace openballistics
npm test --workspace openballistics
npm run typecheck --workspace openballistics-examples
node examples/typescript/quick-start.ts
npm run check-bundle --workspace openballistics-examples
```

The package's tests run the Rust example `export_reference` with `cargo`
and compare its output with the WebAssembly build, so `cargo` must be on the
path.

The version in `[workspace.package]` of the root `Cargo.toml` is the only
place the version is set. After changing it, run
`node scripts/sync-version.mjs` to copy it into the npm package.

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
- Dependencies, including npm development dependencies, must use permissive
  licenses compatible with the MPL-2.0 (`cargo deny check` and
  `scripts/check-npm-licenses.mjs` enforce this).
- The WebAssembly bindings contain no physics: only conversion of inputs,
  results and errors. Every public Rust feature is exposed through the
  bindings and the TypeScript package in the same change.
- Commit messages use a conventional prefix (`feat:`, `fix:`, `test:`,
  `docs:`, `refactor:`, `chore:`) and an imperative subject under 72
  characters. Add a line to `CHANGELOG.md` under "Unreleased" for every
  user-visible change.
