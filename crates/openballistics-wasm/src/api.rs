// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The binding operations as plain Rust functions over the input and
//! output types. Each builds the core types, calls one core function and
//! converts the result.

use alloc::vec::Vec;

use openballistics::atmosphere::Atmosphere;
use openballistics::drag::{DragModel, Interpolation};
use openballistics::effects::aerodynamic_jump as core_jump;
use openballistics::estimation::estimate_drag as core_estimate_drag;
use openballistics::gravity::normal_gravity as core_normal_gravity;
use openballistics::stability::{LinearStability, linear_stability as core_linear_stability};
use openballistics::trajectory::convert_ballistic_coefficient as core_convert;
use openballistics::units::{
    Angle, AngularVelocity, ArealDensity, Density, Length, Temperature, Velocity,
};

use crate::error::BindingError;
use crate::input::{
    AtmosphereInput, CoefficientsInput, DragInput, EstimatedDragTableOptions, InterpolationInput,
    MuzzleConditionsInput, MuzzleVelocityInput, ProjectileGeometryInput, ShotInput, SpinInput,
    StabilityParametersInput, ZeroOffsetInput,
};
use crate::output::{
    AerodynamicJumpOutput, AirOutput, DragEstimateOutput, DragTableOutput, LeadOutput,
    LinearStabilityOutput, TrajectoryPointOutput, ZeroSolutionOutput,
};

/// The trajectory at distances `ranges` (m) along the line of sight.
///
/// # Errors
///
/// Any error building the shot or computing the trajectory.
pub fn trajectory(
    shot: &ShotInput,
    ranges: &[f64],
) -> Result<Vec<TrajectoryPointOutput>, BindingError> {
    let ranges: Vec<Length> = ranges.iter().map(|&r| Length::from_meters(r)).collect();
    let table = shot.build()?.trajectory(&ranges)?;
    Ok(table.iter().map(TrajectoryPointOutput::from).collect())
}

/// The bore angles that hit `offset` at `distance` (m).
///
/// # Errors
///
/// Any error building the shot or zeroing.
pub fn zero(
    shot: &ShotInput,
    distance: f64,
    offset: ZeroOffsetInput,
) -> Result<ZeroSolutionOutput, BindingError> {
    let solution = shot
        .build()?
        .zero(Length::from_meters(distance), offset.build())?;
    Ok(solution.into())
}

/// The distances (m) at which the path crosses the line `height_offset`
/// (m) above the line of sight, up to `max_range` (m).
///
/// # Errors
///
/// Any error building the shot or finding the crossings.
pub fn zero_ranges(
    shot: &ShotInput,
    max_range: f64,
    height_offset: f64,
) -> Result<Vec<f64>, BindingError> {
    let ranges = shot.build()?.zero_ranges(
        Length::from_meters(max_range),
        Length::from_meters(height_offset),
    )?;
    Ok(ranges.iter().map(|r| r.meters()).collect())
}

/// The lead on a target at `distance` (m) crossing at `target_velocity`
/// (m/s).
///
/// # Errors
///
/// Any error building the shot or finding the lead.
pub fn lead(
    shot: &ShotInput,
    distance: f64,
    target_velocity: f64,
) -> Result<LeadOutput, BindingError> {
    let lead = shot.build()?.lead(
        Length::from_meters(distance),
        Velocity::from_meters_per_second(target_velocity),
    )?;
    Ok(lead.into())
}

/// A ballistic coefficient (kg/m²) converted between drag models at a Mach
/// number.
///
/// # Errors
///
/// Any error building the drag models or converting.
pub fn convert_ballistic_coefficient(
    value: f64,
    from: &DragInput,
    to: &DragInput,
    mach: f64,
) -> Result<f64, BindingError> {
    let converted = core_convert(
        ArealDensity::from_kilograms_per_square_meter(value),
        &from.build()?,
        &to.build()?,
        mach,
    )?;
    Ok(converted.kilograms_per_square_meter())
}

/// The drag coefficient of a drag model at a Mach number.
///
/// # Errors
///
/// Any error building the drag model or evaluating it.
pub fn drag_coefficient(drag: &DragInput, mach: f64) -> Result<f64, BindingError> {
    Ok(drag.build()?.drag_coefficient(mach)?)
}

/// The air at `altitude` (m) above mean sea level.
///
/// # Errors
///
/// Any error building the atmosphere or evaluating it.
pub fn air_at(atmosphere: &AtmosphereInput, altitude: f64) -> Result<AirOutput, BindingError> {
    Ok(atmosphere
        .build()?
        .air_at(Length::from_meters(altitude))?
        .into())
}

/// WGS 84 normal gravity (m/s²) at geodetic latitude `latitude` (rad) and
/// height `ellipsoidal_height` (m) above the ellipsoid.
///
/// # Errors
///
/// Any error of the core function.
pub fn normal_gravity(latitude: f64, ellipsoidal_height: f64) -> Result<f64, BindingError> {
    Ok(core_normal_gravity(
        Angle::from_radians(latitude),
        Length::from_meters(ellipsoidal_height),
    )?
    .meters_per_second_squared())
}

/// The muzzle velocity (m/s) at propellant temperature `temperature` (K).
///
/// # Errors
///
/// Any error building the relation or evaluating it.
pub fn muzzle_velocity_at(
    relation: &MuzzleVelocityInput,
    temperature: f64,
) -> Result<f64, BindingError> {
    Ok(relation
        .build()?
        .at(Temperature::from_kelvin(temperature))?
        .meters_per_second())
}

/// The linear stability theory for spin properties in a state: density
/// (kg/m³), airspeed (m/s) and spin rate (rad/s).
///
/// # Errors
///
/// Any error building the spin properties or of the core function.
pub fn linear_stability(
    spin: &SpinInput,
    coefficients: &CoefficientsInput,
    density: f64,
    airspeed: f64,
    spin_rate: f64,
) -> Result<LinearStabilityOutput, BindingError> {
    Ok(core_linear_stability(
        &spin.build()?,
        &coefficients.build(),
        Density::from_kilograms_per_cubic_meter(density),
        Velocity::from_meters_per_second(airspeed),
        AngularVelocity::from_radians_per_second(spin_rate),
    )?
    .into())
}

/// The linear stability theory for dimensionless inputs.
///
/// # Errors
///
/// Any error of the core function.
pub fn linear_stability_from_parameters(
    parameters: &StabilityParametersInput,
) -> Result<LinearStabilityOutput, BindingError> {
    Ok(LinearStability::from_parameters(&parameters.build())?.into())
}

/// The aerodynamic jump due to the wind at the muzzle, rad.
///
/// # Errors
///
/// Any error building the spin properties or of the core function.
pub fn aerodynamic_jump(
    spin: &SpinInput,
    conditions: &MuzzleConditionsInput,
) -> Result<AerodynamicJumpOutput, BindingError> {
    Ok(core_jump(&spin.build()?, &conditions.build())?.into())
}

/// The drag coefficient estimated from projectile geometry at each Mach
/// number.
///
/// # Errors
///
/// Any error building the geometry or of the core function.
pub fn estimate_drag(
    geometry: &ProjectileGeometryInput,
    mach_numbers: &[f64],
) -> Result<DragEstimateOutput, BindingError> {
    Ok((&core_estimate_drag(&geometry.build()?, mach_numbers)?).into())
}

/// The open interval of Mach numbers, `[min, max]`, that the drag
/// estimator leaves out for a geometry.
///
/// # Errors
///
/// Any error building the geometry.
pub fn unverified_mach_band(geometry: &ProjectileGeometryInput) -> Result<[f64; 2], BindingError> {
    let (min, max) = geometry.build()?.unverified_mach_band();
    Ok([min, max])
}

/// A drag table of the estimated total drag coefficients at the given Mach
/// numbers, refusing (unless `options.interpolate_unverified_band`) points
/// on both sides of the unverified band.
///
/// # Errors
///
/// Any error building the geometry, estimating, or building the table.
pub fn estimated_drag_table(
    geometry: &ProjectileGeometryInput,
    mach_numbers: &[f64],
    options: EstimatedDragTableOptions,
) -> Result<DragTableOutput, BindingError> {
    let estimate = core_estimate_drag(&geometry.build()?, mach_numbers)?;
    let (interpolation, name) = match options.interpolation {
        InterpolationInput::MonotoneCubic => (Interpolation::MonotoneCubic, "monotoneCubic"),
        InterpolationInput::Linear => (Interpolation::Linear, "linear"),
    };
    let table = if options.interpolate_unverified_band {
        estimate.drag_table_interpolating_unverified_band(interpolation)?
    } else {
        estimate.drag_table(interpolation)?
    };
    Ok(DragTableOutput {
        kind: "table",
        points: table.points().collect(),
        interpolation: name,
    })
}
