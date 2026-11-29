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
    /// An atmosphere model was queried outside the altitudes where it is
    /// valid.
    AltitudeOutOfRange {
        /// The requested altitude above mean sea level, in metres.
        altitude_m: f64,
        /// Lowest valid altitude, in metres.
        min_m: f64,
        /// Highest valid altitude, in metres.
        max_m: f64,
    },
    /// The projectile stopped moving downrange (its horizontal velocity fell
    /// to zero or below) before reaching a requested range.
    NotMovingDownrange {
        /// Range reached, in metres.
        range_m: f64,
    },
    /// The adaptive integrator could not meet its error tolerance without
    /// reducing the step below the smallest allowed size.
    StepSizeTooSmall {
        /// Time of flight at which it happened, in seconds.
        time_s: f64,
    },
    /// The state of the projectile became non-finite (NaN or infinite),
    /// which indicates invalid input such as a drag model returning a
    /// non-finite value.
    NonFiniteState {
        /// Time of flight at which it happened, in seconds.
        time_s: f64,
    },
    /// Entering a ballistic-coefficient band reverses the trend of the
    /// airspeed, so the airspeed would be held on the band bound: the bands
    /// imply a discontinuous drag that traps the speed there. This library
    /// does not integrate such sliding motion.
    BandBoundaryReversal {
        /// The band bound, in metres per second.
        bound_m_s: f64,
        /// Time of flight at which it happened, in seconds.
        time_s: f64,
    },
    /// The integration took more steps than the allowed maximum.
    TooManySteps {
        /// The step limit.
        limit: u64,
    },
    /// Locating an event (a requested range or a ballistic-coefficient band
    /// boundary) within a step did not converge.
    EventNotConverged {
        /// Time of flight at the start of the step, in seconds.
        time_s: f64,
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
            Self::AltitudeOutOfRange {
                altitude_m,
                min_m,
                max_m,
            } => write!(
                f,
                "altitude {altitude_m} m is outside the atmosphere model's valid range [{min_m} m, {max_m} m]"
            ),
            Self::NotMovingDownrange { range_m } => write!(
                f,
                "the projectile stopped moving downrange at {range_m} m, before the last requested range"
            ),
            Self::StepSizeTooSmall { time_s } => write!(
                f,
                "the integrator could not meet its tolerance at t = {time_s} s without an unusably small step; loosen the tolerance"
            ),
            Self::NonFiniteState { time_s } => write!(
                f,
                "the projectile state became non-finite at t = {time_s} s; check the inputs"
            ),
            Self::BandBoundaryReversal { bound_m_s, time_s } => write!(
                f,
                "at t = {time_s} s the airspeed would be held on the ballistic-coefficient band bound {bound_m_s} m/s (entering the next band reverses its trend); such sliding motion is not supported; check the band values"
            ),
            Self::TooManySteps { limit } => {
                write!(f, "the integration exceeded the limit of {limit} steps")
            }
            Self::EventNotConverged { time_s } => write!(
                f,
                "locating a range or band boundary within the step starting at t = {time_s} s did not converge"
            ),
        }
    }
}

#[cfg(feature = "std")]
impl std::error::Error for Error {}
