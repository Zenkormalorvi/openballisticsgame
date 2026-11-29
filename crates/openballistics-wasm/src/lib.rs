// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! WebAssembly bindings for the `openballistics` library.
//!
//! This crate contains no physics. It converts plain JavaScript objects (in
//! SI units) to the core library's types, calls the core, and converts the
//! results and errors back. The idiomatic interface for JavaScript and
//! TypeScript users is the `openballistics` npm package, which wraps these
//! functions; they are not meant to be called directly.
//!
//! The conversions are ordinary Rust functions in [`api`], so they can be
//! used and tested without a JavaScript host.
//!
//! Results are approximate simulations. Verify them independently before
//! any real-world use.

#![forbid(unsafe_code)]
#![deny(missing_docs)]

extern crate alloc;

pub mod analysis;
pub mod api;
pub mod error;
pub mod input;
pub mod models;
pub mod output;
pub mod value;

use alloc::string::ToString;

use serde::Serialize;
use serde::de::DeserializeOwned;
use wasm_bindgen::JsValue;
use wasm_bindgen::prelude::wasm_bindgen;

use crate::analysis::{AnalysisInput, ConfigurationInput, TruingInput, VelocityAtInput};
use crate::error::{BindingError, ErrorObject};
use crate::input::{
    AtmosphereInput, CoefficientsInput, DragInput, EstimatedDragTableOptions,
    MuzzleConditionsInput, MuzzleVelocityInput, ProjectileGeometryInput, ShotInput, SpinInput,
    StabilityParametersInput, ZeroOffsetInput, describe,
};
use crate::value::Value;

/// Converts a binding error to the plain object thrown to JavaScript.
fn error_to_js(error: &BindingError) -> JsValue {
    let object = ErrorObject::from(error);
    serde_wasm_bindgen::to_value(&object).unwrap_or_else(|_| JsValue::from_str(&error.to_string()))
}

/// Reads an input object. It is read first into a [`Value`] tree so that
/// every key is seen and unknown fields are rejected.
fn from_js<T: DeserializeOwned>(what: &str, value: JsValue) -> Result<T, JsValue> {
    let tree: Value =
        serde_wasm_bindgen::from_value(value).map_err(|e| error_to_js(&describe(what, &e)))?;
    T::deserialize(tree).map_err(|e| error_to_js(&describe(what, &e)))
}

/// Converts a result to JavaScript.
fn to_js<T: Serialize>(result: Result<T, BindingError>) -> Result<JsValue, JsValue> {
    let value = result.map_err(|e| error_to_js(&e))?;
    value
        .serialize(&serde_wasm_bindgen::Serializer::new().serialize_maps_as_objects(true))
        .map_err(|e| error_to_js(&describe("result", &e)))
}

/// Computes a trajectory table at the given distances (m) along the line
/// of sight. See `openballistics::trajectory::Shot::trajectory`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = trajectory)]
pub fn trajectory_js(shot: JsValue, ranges: JsValue) -> Result<JsValue, JsValue> {
    let shot: ShotInput = from_js("shot", shot)?;
    let ranges: alloc::vec::Vec<f64> = from_js("ranges", ranges)?;
    to_js(api::trajectory(&shot, &ranges))
}

/// Solves for the bore angles that hit `offset` at `distance` (m). See
/// `openballistics::trajectory::Shot::zero`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = zero)]
pub fn zero_js(shot: JsValue, distance: f64, offset: JsValue) -> Result<JsValue, JsValue> {
    let shot: ShotInput = from_js("shot", shot)?;
    let offset: Option<ZeroOffsetInput> = from_js("offset", offset)?;
    to_js(api::zero(&shot, distance, offset.unwrap_or_default()))
}

/// Finds where the path crosses the line `height_offset` (m) above the
/// line of sight, up to `max_range` (m). See
/// `openballistics::trajectory::Shot::zero_ranges`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = zeroRanges)]
pub fn zero_ranges_js(
    shot: JsValue,
    max_range: f64,
    height_offset: f64,
) -> Result<JsValue, JsValue> {
    let shot: ShotInput = from_js("shot", shot)?;
    to_js(api::zero_ranges(&shot, max_range, height_offset))
}

/// Finds the lead on a target at `distance` (m) crossing at
/// `target_velocity` (m/s). See `openballistics::trajectory::Shot::lead`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = lead)]
pub fn lead_js(shot: JsValue, distance: f64, target_velocity: f64) -> Result<JsValue, JsValue> {
    let shot: ShotInput = from_js("shot", shot)?;
    to_js(api::lead(&shot, distance, target_velocity))
}

/// Converts a ballistic coefficient (kg/m²) between drag models at a Mach
/// number. See `openballistics::trajectory::convert_ballistic_coefficient`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = convertBallisticCoefficient)]
pub fn convert_ballistic_coefficient_js(
    value: f64,
    from: JsValue,
    to: JsValue,
    mach: f64,
) -> Result<JsValue, JsValue> {
    let from: DragInput = from_js("from", from)?;
    let to: DragInput = from_js("to", to)?;
    to_js(api::convert_ballistic_coefficient(value, &from, &to, mach))
}

/// The drag coefficient of a drag model at a Mach number.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = dragCoefficient)]
pub fn drag_coefficient_js(drag: JsValue, mach: f64) -> Result<JsValue, JsValue> {
    let drag: DragInput = from_js("drag", drag)?;
    to_js(api::drag_coefficient(&drag, mach))
}

/// The air at an altitude (m) above mean sea level.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = airAt)]
pub fn air_at_js(atmosphere: JsValue, altitude: f64) -> Result<JsValue, JsValue> {
    let atmosphere: AtmosphereInput = from_js("atmosphere", atmosphere)?;
    to_js(api::air_at(&atmosphere, altitude))
}

/// WGS 84 normal gravity (m/s²) at a geodetic latitude (rad) and a height
/// (m) above the ellipsoid. See `openballistics::gravity::normal_gravity`.
///
/// # Errors
///
/// Throws an error object for any core error.
#[wasm_bindgen(js_name = normalGravity)]
pub fn normal_gravity_js(latitude: f64, ellipsoidal_height: f64) -> Result<JsValue, JsValue> {
    to_js(api::normal_gravity(latitude, ellipsoidal_height))
}

/// The drag coefficient estimated from projectile geometry at the given
/// Mach numbers. See `openballistics::estimation::estimate_drag`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = estimateDrag)]
pub fn estimate_drag_js(geometry: JsValue, mach_numbers: JsValue) -> Result<JsValue, JsValue> {
    let geometry: ProjectileGeometryInput = from_js("geometry", geometry)?;
    let mach_numbers: alloc::vec::Vec<f64> = from_js("machNumbers", mach_numbers)?;
    to_js(api::estimate_drag(&geometry, &mach_numbers))
}

/// The open interval of Mach numbers `[min, max]` the drag estimator
/// leaves out for a geometry. See
/// `openballistics::estimation::ProjectileGeometry::unverified_mach_band`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = unverifiedMachBand)]
pub fn unverified_mach_band_js(geometry: JsValue) -> Result<JsValue, JsValue> {
    let geometry: ProjectileGeometryInput = from_js("geometry", geometry)?;
    to_js(api::unverified_mach_band(&geometry))
}

/// A drag table (a `table` drag model object) of the estimated total drag
/// coefficients. See `openballistics::estimation::DragEstimate::drag_table`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = estimatedDragTable)]
pub fn estimated_drag_table_js(
    geometry: JsValue,
    mach_numbers: JsValue,
    options: JsValue,
) -> Result<JsValue, JsValue> {
    let geometry: ProjectileGeometryInput = from_js("geometry", geometry)?;
    let mach_numbers: alloc::vec::Vec<f64> = from_js("machNumbers", mach_numbers)?;
    let options: EstimatedDragTableOptions = if options.is_undefined() || options.is_null() {
        EstimatedDragTableOptions::default()
    } else {
        from_js("options", options)?
    };
    to_js(api::estimated_drag_table(&geometry, &mach_numbers, options))
}

/// The muzzle velocity (m/s) at a propellant temperature (K).
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = muzzleVelocityAt)]
pub fn muzzle_velocity_at_js(relation: JsValue, temperature: f64) -> Result<JsValue, JsValue> {
    let relation: MuzzleVelocityInput = from_js("relation", relation)?;
    to_js(api::muzzle_velocity_at(&relation, temperature))
}

/// The linear stability theory for spin properties in a state: density
/// (kg/m³), airspeed (m/s) and spin rate (rad/s). See
/// `openballistics::stability::linear_stability`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = linearStability)]
pub fn linear_stability_js(
    spin: JsValue,
    coefficients: JsValue,
    density: f64,
    airspeed: f64,
    spin_rate: f64,
) -> Result<JsValue, JsValue> {
    let spin: SpinInput = from_js("spin", spin)?;
    let coefficients: CoefficientsInput = from_js("coefficients", coefficients)?;
    to_js(api::linear_stability(
        &spin,
        &coefficients,
        density,
        airspeed,
        spin_rate,
    ))
}

/// The linear stability theory for dimensionless inputs. See
/// `openballistics::stability::LinearStability::from_parameters`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = linearStabilityFromParameters)]
pub fn linear_stability_from_parameters_js(parameters: JsValue) -> Result<JsValue, JsValue> {
    let parameters: StabilityParametersInput = from_js("parameters", parameters)?;
    to_js(api::linear_stability_from_parameters(&parameters))
}

/// The aerodynamic jump due to the wind at the muzzle. See
/// `openballistics::effects::aerodynamic_jump`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = aerodynamicJump)]
pub fn aerodynamic_jump_js(spin: JsValue, conditions: JsValue) -> Result<JsValue, JsValue> {
    let spin: SpinInput = from_js("spin", spin)?;
    let conditions: MuzzleConditionsInput = from_js("conditions", conditions)?;
    to_js(api::aerodynamic_jump(&spin, &conditions))
}

/// Fits muzzle velocity, ballistic-coefficient scale and drag corrections
/// to observations. See `openballistics::truing::Truing::fit`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = fitTruing)]
pub fn fit_truing_js(configurations: JsValue, settings: JsValue) -> Result<JsValue, JsValue> {
    let configurations: alloc::vec::Vec<ConfigurationInput> =
        from_js("configurations", configurations)?;
    let settings: TruingInput = from_js("settings", settings)?;
    to_js(analysis::fit_truing(&configurations, &settings))
}

/// Fits muzzle velocity and ballistic-coefficient scale to two measured
/// velocities. See
/// `openballistics::truing::ballistic_coefficient_from_velocities`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = ballisticCoefficientFromVelocities)]
pub fn ballistic_coefficient_from_velocities_js(
    shot: JsValue,
    near: JsValue,
    far: JsValue,
    uncertainty: f64,
) -> Result<JsValue, JsValue> {
    let shot: ShotInput = from_js("shot", shot)?;
    let near: VelocityAtInput = from_js("near", near)?;
    let far: VelocityAtInput = from_js("far", far)?;
    to_js(analysis::ballistic_coefficient_from_velocities(
        &shot,
        near,
        far,
        uncertainty,
    ))
}

/// Monte Carlo analysis with a ChaCha20 generator seeded with `seed`. See
/// `openballistics::uncertainty::UncertaintyAnalysis::monte_carlo`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = monteCarlo)]
pub fn monte_carlo_js(
    analysis: JsValue,
    samples: f64,
    seed: f64,
    percentiles: JsValue,
) -> Result<JsValue, JsValue> {
    let input: AnalysisInput = from_js("analysis", analysis)?;
    let percentiles: Option<alloc::vec::Vec<f64>> = from_js("percentiles", percentiles)?;
    to_js(analysis::monte_carlo(
        &input,
        samples,
        seed,
        &percentiles.unwrap_or_default(),
    ))
}

/// The sensitivity of the impact to each uncertain input. See
/// `openballistics::uncertainty::UncertaintyAnalysis::sensitivities`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = sensitivities)]
pub fn sensitivities_js(analysis: JsValue) -> Result<JsValue, JsValue> {
    let input: AnalysisInput = from_js("analysis", analysis)?;
    to_js(analysis::sensitivities(&input))
}

/// The linearised error budget. See
/// `openballistics::uncertainty::UncertaintyAnalysis::error_budget`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = errorBudget)]
pub fn error_budget_js(analysis: JsValue) -> Result<JsValue, JsValue> {
    let input: AnalysisInput = from_js("analysis", analysis)?;
    to_js(analysis::error_budget(&input))
}

/// The impact with every uncertain input at its mean. See
/// `openballistics::uncertainty::UncertaintyAnalysis::nominal_impact`.
///
/// # Errors
///
/// Throws an error object for invalid input or any core error.
#[wasm_bindgen(js_name = nominalImpact)]
pub fn nominal_impact_js(analysis: JsValue) -> Result<JsValue, JsValue> {
    let input: AnalysisInput = from_js("analysis", analysis)?;
    to_js(analysis::nominal_impact(&input))
}

/// The version of the core library.
#[wasm_bindgen(js_name = version)]
#[must_use]
pub fn version_js() -> alloc::string::String {
    openballistics::VERSION.to_string()
}
