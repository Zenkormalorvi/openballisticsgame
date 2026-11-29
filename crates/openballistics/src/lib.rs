// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Exterior ballistics solver library for small arms.
//!
//! Results are approximate simulations. Verify them independently before
//! any real-world use.

#![cfg_attr(not(feature = "std"), no_std)]
#![forbid(unsafe_code)]
#![deny(missing_docs)]

extern crate alloc;

pub mod atmosphere;
pub mod drag;
pub mod effects;
mod error;
pub mod estimation;
pub mod gravity;
pub mod stability;
pub mod statistics;
pub mod trajectory;
pub mod truing;
pub mod uncertainty;
pub mod units;

pub use error::Error;

/// Compiles and runs the Rust code in the README as documentation tests.
#[cfg(doctest)]
#[doc = include_str!("../../../README.md")]
pub struct ReadmeDoctests;

/// The version of this library, as declared in its manifest.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod tests {
    #[test]
    fn version_is_not_empty() {
        assert!(!super::VERSION.is_empty());
    }
}
