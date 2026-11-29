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
    /// drag model (a drag table, or the range over which an analytic drag
    /// law is defined).
    MachOutOfRange {
        /// The requested Mach number.
        mach: f64,
        /// Lowest Mach number covered by the model.
        min: f64,
        /// Highest Mach number covered by the model.
        max: f64,
    },
    /// A drag correction ([`crate::drag::CorrectedDrag`]) was evaluated
    /// outside the Mach range spanned by its knots, which it never
    /// extrapolates.
    DragCorrectionOutOfRange {
        /// The requested Mach number.
        mach: f64,
        /// The first knot's Mach number.
        min: f64,
        /// The last knot's Mach number.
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
    /// The projectile stopped moving downrange (its velocity component along
    /// the line of sight fell to zero or below) before reaching a requested
    /// range.
    NotMovingDownrange {
        /// Range along the line of sight reached, in metres.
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
    /// The zeroing iteration (solving for the bore angles that hit a given
    /// point, or for the ranges where the path crosses the line of sight)
    /// did not converge.
    ZeroNotConverged {
        /// The smallest miss distance reached, in metres.
        residual_m: f64,
    },
    /// The iteration for the lead on a moving target did not converge.
    LeadNotConverged {
        /// The smallest miss distance reached, in metres.
        residual_m: f64,
    },
    /// A wind profile was evaluated at a height it does not cover.
    WindHeightOutOfRange {
        /// The height above the muzzle, in metres.
        height_m: f64,
        /// Lowest height of the profile, in metres.
        min_m: f64,
        /// Highest height of the profile, in metres.
        max_m: f64,
    },
    /// A tabulated relation was evaluated at a temperature outside its
    /// table.
    TemperatureOutOfRange {
        /// The requested temperature, in kelvin.
        temperature_k: f64,
        /// Lowest tabulated temperature, in kelvin.
        min_k: f64,
        /// Highest tabulated temperature, in kelvin.
        max_k: f64,
    },
    /// An aerodynamic coefficient table failed validation.
    InvalidCoefficientTable {
        /// What is wrong with the table.
        reason: &'static str,
        /// Index of the first offending row, where one applies.
        row: usize,
    },
    /// A requested calculation needs projectile data that were not given
    /// (for example a coefficient table).
    MissingProjectileData {
        /// What is missing.
        data: &'static str,
    },
    /// The projectile is gyroscopically unstable (gyroscopic stability
    /// factor at most 1 with a destabilizing overturning moment), so a
    /// result of the linearized theory of yawing motion, or the yaw of
    /// repose of the modified point-mass model, does not exist.
    GyroscopicallyUnstable {
        /// The gyroscopic stability factor S_g.
        stability_factor: f64,
    },
    /// A yaw-dependent coefficient table was evaluated at a total angle of
    /// attack beyond the angles it covers.
    YawOutOfRange {
        /// The requested total angle of attack, in radians.
        yaw_rad: f64,
        /// The largest angle covered by the table row used, in radians.
        max_rad: f64,
    },
    /// The self-consistent solution for the yaw of repose of the modified
    /// point-mass model did not converge. This happens where the model's
    /// assumptions fail (for example near the summit of a very high-angle
    /// trajectory).
    YawOfReposeNotConverged {
        /// The last relative change of the yaw of repose between
        /// iterations.
        relative_change: f64,
    },
    /// The yaw of repose of the modified point-mass model exceeds the
    /// shot's limit, beyond which the model's small-yaw assumptions do not
    /// hold.
    YawOfReposeTooLarge {
        /// The yaw of repose, in radians.
        yaw_rad: f64,
        /// The limit, in radians.
        limit_rad: f64,
    },
    /// A series, continued fraction or iteration of a special function or
    /// matrix decomposition did not converge.
    SpecialFunctionNotConverged {
        /// The function that failed.
        function: &'static str,
    },
    /// A fit was asked for parameters that the observations cannot
    /// determine: too few observations, a parameter that has no effect on
    /// any observation, or parameters whose effects the observations cannot
    /// tell apart.
    ParametersNotIdentifiable {
        /// The parameter concerned (for an ill-conditioned fit, the one that
        /// dominates the least determined combination).
        parameter: &'static str,
        /// Its index in the list of fitted parameters.
        index: usize,
        /// Why it cannot be determined.
        reason: &'static str,
    },
    /// The least-squares iteration of a fit did not converge within its
    /// iteration limit.
    FitNotConverged {
        /// The number of iterations taken.
        iterations: usize,
        /// The weighted sum of squared residuals χ² reached.
        chi_squared: f64,
    },
    /// The normal gravity model ([`crate::gravity`]) was evaluated at a
    /// height above the WGS 84 ellipsoid outside its valid range.
    GravityHeightOutOfRange {
        /// The ellipsoidal height, in metres.
        height_m: f64,
        /// Lowest valid height, in metres.
        min_m: f64,
        /// Highest valid height, in metres.
        max_m: f64,
    },
    /// The drag estimator ([`crate::estimation::estimate_drag`]) was asked
    /// for a Mach number in the band just above Mach 1 where its supersonic
    /// head drag could not be verified against the published method, so it
    /// is not estimated there.
    DragEstimateMachUnverified {
        /// The requested Mach number.
        mach: f64,
        /// Lower end of the excluded open interval.
        min: f64,
        /// Upper end of the excluded open interval.
        max: f64,
    },
    /// A drag table was requested from a drag estimate whose Mach numbers
    /// lie on both sides of the estimator's unverified band, so the table
    /// would fill the band by interpolation rather than by the method (see
    /// [`crate::estimation::DragEstimate::drag_table`]).
    DragTableSpansUnverifiedBand {
        /// Lower end of the unverified open interval of Mach numbers.
        min: f64,
        /// Upper end of the unverified open interval of Mach numbers.
        max: f64,
    },
    /// The projectile is held on a wind discontinuity (see
    /// [`crate::trajectory::WindModel`]): it is there with no horizontal
    /// speed, or with one that the wind beyond stops within the resolution
    /// of about 1e-13 m, and the wind on each side moves it back toward the
    /// other (to first order in time, or, where both sides exert no
    /// horizontal force, through the higher-order motion of a step). It
    /// would slide along the discontinuity, a motion that a wind changing
    /// abruptly with horizontal range does not define. This library does
    /// not integrate such sliding motion; make the wind change continuously
    /// over a short distance instead. In practice this needs a bore exactly
    /// vertical in horizontal range with a discontinuity at or within about
    /// 1e-13 m of the muzzle, or a turning point of the horizontal motion
    /// that close to a discontinuity.
    WindBoundarySliding {
        /// Horizontal range of the discontinuity, in metres.
        horizontal_range_m: f64,
        /// Time of flight at which it happened, in seconds.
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
                "Mach number {mach} is outside the drag model's range [{min}, {max}]"
            ),
            Self::DragCorrectionOutOfRange { mach, min, max } => write!(
                f,
                "Mach number {mach} is outside the drag correction's knots [{min}, {max}]; the knots must span every Mach number flown"
            ),
            Self::AltitudeOutOfRange {
                altitude_m,
                min_m,
                max_m,
            } => write!(
                f,
                "altitude {altitude_m} m is outside the atmosphere model's valid range [{min_m} m, {max_m} m]"
            ),
            Self::DragEstimateMachUnverified { mach, min, max } => write!(
                f,
                "Mach number {mach} lies in the band ({min}, {max}) where the drag estimator's supersonic head drag could not be verified; choose Mach numbers outside it"
            ),
            Self::DragTableSpansUnverifiedBand { min, max } => write!(
                f,
                "the drag estimate has Mach numbers on both sides of the unverified band ({min}, {max}), so a table would interpolate across it; estimate only on one side, or use drag_table_interpolating_unverified_band to accept the interpolation"
            ),
            Self::GravityHeightOutOfRange {
                height_m,
                min_m,
                max_m,
            } => write!(
                f,
                "height {height_m} m above the WGS 84 ellipsoid is outside the normal gravity model's valid range [{min_m} m, {max_m} m]"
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
            Self::ZeroNotConverged { residual_m } => write!(
                f,
                "the zeroing iteration did not converge (smallest miss {residual_m} m); check that the zero distance is reachable"
            ),
            Self::LeadNotConverged { residual_m } => write!(
                f,
                "the lead iteration did not converge (smallest miss {residual_m} m); check that the target can be reached"
            ),
            Self::WindHeightOutOfRange {
                height_m,
                min_m,
                max_m,
            } => write!(
                f,
                "height {height_m} m above the muzzle is outside the wind profile's range [{min_m} m, {max_m} m]"
            ),
            Self::TemperatureOutOfRange {
                temperature_k,
                min_k,
                max_k,
            } => write!(
                f,
                "temperature {temperature_k} K is outside the table's range [{min_k} K, {max_k} K]"
            ),
            Self::InvalidCoefficientTable { reason, row } => {
                write!(f, "invalid coefficient table at row {row}: {reason}")
            }
            Self::MissingProjectileData { data } => write!(
                f,
                "this calculation needs {data}, which the projectile description does not give"
            ),
            Self::GyroscopicallyUnstable { stability_factor } => write!(
                f,
                "the projectile is gyroscopically unstable (stability factor {stability_factor}, must exceed 1); the linearized theory and the yaw of repose do not apply"
            ),
            Self::YawOutOfRange { yaw_rad, max_rad } => write!(
                f,
                "total angle of attack {yaw_rad} rad is outside the coefficient table's range [0 rad, {max_rad} rad]"
            ),
            Self::YawOfReposeNotConverged { relative_change } => write!(
                f,
                "the yaw of repose did not converge (last relative change {relative_change}); the modified point-mass model does not apply here"
            ),
            Self::YawOfReposeTooLarge { yaw_rad, limit_rad } => write!(
                f,
                "the yaw of repose {yaw_rad} rad exceeds the limit {limit_rad} rad of the modified point-mass model's small-yaw assumptions"
            ),
            Self::SpecialFunctionNotConverged { function } => {
                write!(f, "the evaluation of the {function} did not converge")
            }
            Self::ParametersNotIdentifiable {
                parameter,
                index,
                reason,
            } => write!(
                f,
                "the fitted parameter {index} ({parameter}) cannot be determined from the observations: {reason}"
            ),
            Self::FitNotConverged {
                iterations,
                chi_squared,
            } => write!(
                f,
                "the fit did not converge in {iterations} iterations (chi-squared {chi_squared}); check the observations and the starting shot"
            ),
            Self::WindBoundarySliding {
                horizontal_range_m,
                time_s,
            } => write!(
                f,
                "at t = {time_s} s the projectile is held on the wind discontinuity at horizontal range {horizontal_range_m} m: it has no horizontal speed there (or one that the wind beyond stops within about 1e-13 m), and the wind on each side moves it back toward the other, so it would slide along the discontinuity; such motion is not supported; make the wind change continuously there"
            ),
        }
    }
}

#[cfg(feature = "std")]
impl std::error::Error for Error {}
