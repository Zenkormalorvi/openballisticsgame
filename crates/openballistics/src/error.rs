// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The error type returned by fallible operations in this crate.

use core::fmt;

/// An error from an operation in this crate.
///
/// Every message states what was wrong and, where there is one, the valid
/// range.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// An input value is outside its valid range or is not finite.
    InvalidParameter {
        /// Name of the parameter.
        parameter: &'static str,
        /// The value that was given, in the unit stated by `expected`.
        value: f64,
        /// Description of the valid range, including its unit.
        expected: &'static str,
    },
    /// A drag table failed validation.
    InvalidDragTable {
        /// What is wrong with the table.
        reason: &'static str,
        /// Index of the first offending row, where one applies.
        row: usize,
    },
    /// A drag coefficient was requested outside the Mach range covered by a
    /// drag table.
    MachOutOfRange {
        /// The requested Mach number.
        mach: f64,
        /// Lowest Mach number covered by the table.
        min: f64,
        /// Highest Mach number covered by the table.
        max: f64,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter {
                parameter,
                value,
                expected,
            } => write!(f, "invalid {parameter}: got {value}, expected {expected}"),
            Self::InvalidDragTable { reason, row } => {
                write!(f, "invalid drag table at row {row}: {reason}")
            }
            Self::MachOutOfRange { mach, min, max } => write!(
                f,
                "Mach number {mach} is outside the drag table range [{min}, {max}]"
            ),
        }
    }
}

#[cfg(feature = "std")]
impl std::error::Error for Error {}
