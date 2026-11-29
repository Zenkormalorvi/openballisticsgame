// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Errors returned to JavaScript.

use alloc::string::{String, ToString};
use core::fmt;

use openballistics::Error;
use serde::Serialize;

/// An error from a binding call: either the input could not be read, or
/// the core library returned an error.
#[derive(Debug, Clone, PartialEq)]
pub enum BindingError {
    /// The input object does not have the expected shape (a missing or
    /// unknown field, a wrong type, or an inconsistent combination of
    /// fields).
    InvalidInput(String),
    /// An error from the core library.
    Core(Error),
}

impl From<Error> for BindingError {
    fn from(error: Error) -> Self {
        Self::Core(error)
    }
}

impl fmt::Display for BindingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidInput(message) => write!(f, "invalid input: {message}"),
            Self::Core(error) => error.fmt(f),
        }
    }
}

/// The plain object thrown to JavaScript: `name`, the stable `kind` (the
/// core error variant's name, or `InvalidInput`), the `message`, and the
/// variant's fields in SI units (metres, seconds, kelvin, m/s).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ErrorObject {
    /// Always `OpenBallisticsError`.
    pub name: &'static str,
    /// The error kind.
    pub kind: &'static str,
    /// Human-readable description, including the valid range where there
    /// is one.
    pub message: String,
    /// Name of the invalid parameter.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub parameter: Option<&'static str>,
    /// The invalid value.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub value: Option<f64>,
    /// Description of the valid range.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub expected: Option<&'static str>,
    /// What is wrong with a drag or coefficient table.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reason: Option<&'static str>,
    /// Index of the offending table row.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub row: Option<usize>,
    /// The Mach number requested.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mach: Option<f64>,
    /// The altitude requested, m.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub altitude: Option<f64>,
    /// The height requested, m: above the muzzle for a wind profile, above
    /// the WGS 84 ellipsoid for normal gravity.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub height: Option<f64>,
    /// The temperature requested, K.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub temperature: Option<f64>,
    /// Lower bound of the valid range, in the unit of the requested value.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min: Option<f64>,
    /// Upper bound of the valid range, in the unit of the requested value.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max: Option<f64>,
    /// Range along the line of sight reached, m.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub range: Option<f64>,
    /// Time of flight, s.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub time: Option<f64>,
    /// Horizontal range of a wind discontinuity, m.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub horizontal_range: Option<f64>,
    /// Ballistic-coefficient band bound, m/s.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bound: Option<f64>,
    /// Step limit.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub limit: Option<u64>,
    /// Smallest miss distance reached, m.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub residual: Option<f64>,
    /// The projectile data a calculation needs but was not given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub data: Option<&'static str>,
    /// Gyroscopic stability factor.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stability_factor: Option<f64>,
    /// The total angle of attack requested, rad.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yaw: Option<f64>,
    /// The last relative change of an iteration that did not converge.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub relative_change: Option<f64>,
    /// The function that did not converge.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub function: Option<&'static str>,
    /// Index of a fitted parameter.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub index: Option<usize>,
    /// Number of iterations taken.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub iterations: Option<usize>,
    /// χ² reached by a fit.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chi_squared: Option<f64>,
}

impl From<&BindingError> for ErrorObject {
    fn from(error: &BindingError) -> Self {
        let base = Self {
            name: "OpenBallisticsError",
            message: error.to_string(),
            ..Self::default()
        };
        let e = match error {
            BindingError::InvalidInput(_) => {
                return Self {
                    kind: "InvalidInput",
                    ..base
                };
            }
            BindingError::Core(e) => e,
        };
        match *e {
            Error::InvalidParameter {
                parameter,
                value,
                expected,
            } => Self {
                kind: "InvalidParameter",
                parameter: Some(parameter),
                value: Some(value),
                expected: Some(expected),
                ..base
            },
            Error::InvalidDragTable { reason, row } => Self {
                kind: "InvalidDragTable",
                reason: Some(reason),
                row: Some(row),
                ..base
            },
            Error::MachOutOfRange { mach, min, max } => Self {
                kind: "MachOutOfRange",
                mach: Some(mach),
                min: Some(min),
                max: Some(max),
                ..base
            },
            Error::DragCorrectionOutOfRange { mach, min, max } => Self {
                kind: "DragCorrectionOutOfRange",
                mach: Some(mach),
                min: Some(min),
                max: Some(max),
                ..base
            },
            Error::DragEstimateMachUnverified { mach, min, max } => Self {
                kind: "DragEstimateMachUnverified",
                mach: Some(mach),
                min: Some(min),
                max: Some(max),
                ..base
            },
            Error::DragTableSpansUnverifiedBand { min, max } => Self {
                kind: "DragTableSpansUnverifiedBand",
                min: Some(min),
                max: Some(max),
                ..base
            },
            Error::AltitudeOutOfRange {
                altitude_m,
                min_m,
                max_m,
            } => Self {
                kind: "AltitudeOutOfRange",
                altitude: Some(altitude_m),
                min: Some(min_m),
                max: Some(max_m),
                ..base
            },
            Error::GravityHeightOutOfRange {
                height_m,
                min_m,
                max_m,
            } => Self {
                kind: "GravityHeightOutOfRange",
                height: Some(height_m),
                min: Some(min_m),
                max: Some(max_m),
                ..base
            },
            Error::NotMovingDownrange { range_m } => Self {
                kind: "NotMovingDownrange",
                range: Some(range_m),
                ..base
            },
            Error::StepSizeTooSmall { time_s } => Self {
                kind: "StepSizeTooSmall",
                time: Some(time_s),
                ..base
            },
            Error::NonFiniteState { time_s } => Self {
                kind: "NonFiniteState",
                time: Some(time_s),
                ..base
            },
            Error::BandBoundaryReversal { bound_m_s, time_s } => Self {
                kind: "BandBoundaryReversal",
                bound: Some(bound_m_s),
                time: Some(time_s),
                ..base
            },
            Error::WindBoundarySliding {
                horizontal_range_m,
                time_s,
            } => Self {
                kind: "WindBoundarySliding",
                horizontal_range: Some(horizontal_range_m),
                time: Some(time_s),
                ..base
            },
            Error::TooManySteps { limit } => Self {
                kind: "TooManySteps",
                limit: Some(limit),
                ..base
            },
            Error::EventNotConverged { time_s } => Self {
                kind: "EventNotConverged",
                time: Some(time_s),
                ..base
            },
            Error::ZeroNotConverged { residual_m } => Self {
                kind: "ZeroNotConverged",
                residual: Some(residual_m),
                ..base
            },
            Error::LeadNotConverged { residual_m } => Self {
                kind: "LeadNotConverged",
                residual: Some(residual_m),
                ..base
            },
            Error::WindHeightOutOfRange {
                height_m,
                min_m,
                max_m,
            } => Self {
                kind: "WindHeightOutOfRange",
                height: Some(height_m),
                min: Some(min_m),
                max: Some(max_m),
                ..base
            },
            Error::TemperatureOutOfRange {
                temperature_k,
                min_k,
                max_k,
            } => Self {
                kind: "TemperatureOutOfRange",
                temperature: Some(temperature_k),
                min: Some(min_k),
                max: Some(max_k),
                ..base
            },
            Error::InvalidCoefficientTable { reason, row } => Self {
                kind: "InvalidCoefficientTable",
                reason: Some(reason),
                row: Some(row),
                ..base
            },
            Error::MissingProjectileData { data } => Self {
                kind: "MissingProjectileData",
                data: Some(data),
                ..base
            },
            Error::GyroscopicallyUnstable { stability_factor } => Self {
                kind: "GyroscopicallyUnstable",
                stability_factor: Some(stability_factor),
                ..base
            },
            Error::YawOutOfRange { yaw_rad, max_rad } => Self {
                kind: "YawOutOfRange",
                yaw: Some(yaw_rad),
                min: Some(0.0),
                max: Some(max_rad),
                ..base
            },
            Error::YawOfReposeTooLarge { yaw_rad, limit_rad } => Self {
                kind: "YawOfReposeTooLarge",
                yaw: Some(yaw_rad),
                max: Some(limit_rad),
                ..base
            },
            Error::YawOfReposeNotConverged { relative_change } => Self {
                kind: "YawOfReposeNotConverged",
                relative_change: Some(relative_change),
                ..base
            },
            Error::SpecialFunctionNotConverged { function } => Self {
                kind: "SpecialFunctionNotConverged",
                function: Some(function),
                ..base
            },
            Error::ParametersNotIdentifiable {
                parameter,
                index,
                reason,
            } => Self {
                kind: "ParametersNotIdentifiable",
                parameter: Some(parameter),
                index: Some(index),
                reason: Some(reason),
                ..base
            },
            Error::FitNotConverged {
                iterations,
                chi_squared,
            } => Self {
                kind: "FitNotConverged",
                iterations: Some(iterations),
                chi_squared: Some(chi_squared),
                ..base
            },
            // A variant added to the core after this binding was written:
            // the message still describes it.
            _ => Self {
                kind: "Other",
                ..base
            },
        }
    }
}
