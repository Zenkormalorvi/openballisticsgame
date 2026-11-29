// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Input objects, result objects and operations for truing and
//! uncertainty analysis. Every number is in SI units.
//!
//! Monte Carlo sampling uses the ChaCha20 generator of the `rand_chacha`
//! crate, seeded with `ChaCha20Rng::seed_from_u64(seed)`, so a Rust program
//! that seeds the same generator the same way and passes
//! `&mut || rng.next_u64()` to the core gets the same results.

use alloc::vec::Vec;

use openballistics::atmosphere::{Humidity, SiteConditions};
use openballistics::truing::{
    Configuration, Estimate, Observation, ObservationUncertainty, Parameter, ParameterEstimate,
    Truing, TruingResult, ballistic_coefficient_from_velocities as core_velocity_pair,
};
use openballistics::uncertainty::{
    Contribution, Distribution, ErrorBudget, Impact, Input, MonteCarloResult, Sensitivity, Target,
    TargetShape, UncertainInputs, UncertaintyAnalysis,
};
use openballistics::units::{Angle, Length, Pressure, Temperature, Time, Velocity};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};
use serde::{Deserialize, Serialize};

use crate::error::BindingError;
use crate::input::{AnyShot, IntegratorInput, ShotInput};
use crate::models::{AnyAtmosphere, AnyDrag, AnyWind};

fn invalid(message: &str) -> BindingError {
    BindingError::InvalidInput(message.into())
}

/// The kind of an observed quantity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum MeasurementKind {
    /// Height above the line of sight, m.
    Height,
    /// Windage, m.
    Windage,
    /// Speed relative to the ground, m/s.
    Velocity,
    /// Time of flight, s.
    TimeOfFlight,
}

/// An observation.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ObservationInput {
    /// Distance along the line of sight, m.
    pub distance: f64,
    /// What was measured.
    pub kind: MeasurementKind,
    /// The measured value (m, m/s or s).
    pub value: f64,
    /// Its standard uncertainty, same unit.
    pub uncertainty: f64,
}

impl ObservationInput {
    /// The core observation.
    #[must_use]
    pub fn build(&self) -> Observation {
        let distance = Length::from_meters(self.distance);
        let (v, u) = (self.value, self.uncertainty);
        match self.kind {
            MeasurementKind::Height => {
                Observation::height(distance, Length::from_meters(v), Length::from_meters(u))
            }
            MeasurementKind::Windage => {
                Observation::windage(distance, Length::from_meters(v), Length::from_meters(u))
            }
            MeasurementKind::Velocity => Observation::velocity(
                distance,
                Velocity::from_meters_per_second(v),
                Velocity::from_meters_per_second(u),
            ),
            MeasurementKind::TimeOfFlight => {
                Observation::time_of_flight(distance, Time::from_seconds(v), Time::from_seconds(u))
            }
        }
    }
}

/// A shot with its observations.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ConfigurationInput {
    /// The shot.
    pub shot: ShotInput,
    /// The observations.
    pub observations: Vec<ObservationInput>,
}

/// How observation uncertainties are interpreted.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum ObservationUncertaintyInput {
    /// True standard uncertainties.
    #[default]
    Known,
    /// Relative weights only.
    RelativeOnly,
}

/// The settings of a fit; absent fields keep the core defaults.
#[derive(Debug, Clone, PartialEq, Default, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct TruingInput {
    /// Fit the muzzle velocity.
    #[serde(default)]
    pub muzzle_velocity: bool,
    /// Fit the ballistic-coefficient scale factor.
    #[serde(default)]
    pub ballistic_coefficient_scale: bool,
    /// Mach knots of a drag correction.
    #[serde(default)]
    pub drag_correction_knots: Option<Vec<f64>>,
    /// How observation uncertainties are interpreted.
    #[serde(default)]
    pub observation_uncertainty: Option<ObservationUncertaintyInput>,
    /// Confidence level of the intervals.
    #[serde(default)]
    pub confidence_level: Option<f64>,
    /// Integrator of every trajectory of the fit.
    #[serde(default)]
    pub integrator: Option<IntegratorInput>,
    /// Iteration limit.
    #[serde(default)]
    pub max_iterations: Option<usize>,
}

impl TruingInput {
    /// The core settings.
    ///
    /// # Errors
    ///
    /// Any error building the integrator.
    pub fn build(&self) -> Result<Truing, BindingError> {
        let mut truing = Truing::new()
            .with_muzzle_velocity(self.muzzle_velocity)
            .with_ballistic_coefficient_scale(self.ballistic_coefficient_scale);
        if let Some(knots) = &self.drag_correction_knots {
            truing = truing.with_drag_correction(knots);
        }
        if let Some(u) = self.observation_uncertainty {
            truing = truing.with_observation_uncertainty(match u {
                ObservationUncertaintyInput::Known => ObservationUncertainty::Known,
                ObservationUncertaintyInput::RelativeOnly => ObservationUncertainty::RelativeOnly,
            });
        }
        if let Some(level) = self.confidence_level {
            truing = truing.with_confidence_level(level);
        }
        if let Some(i) = &self.integrator {
            truing = truing.with_integrator(i.build()?);
        }
        if let Some(n) = self.max_iterations {
            truing = truing.with_max_iterations(n);
        }
        Ok(truing)
    }
}

/// A velocity measured at a distance.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct VelocityAtInput {
    /// Distance along the line of sight, m.
    pub distance: f64,
    /// Speed, m/s.
    pub velocity: f64,
}

/// A fitted parameter.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "camelCase")]
pub enum ParameterOutput {
    /// The muzzle velocity, m/s.
    MuzzleVelocity,
    /// The ballistic-coefficient scale factor.
    BallisticCoefficientScale,
    /// A drag correction at a Mach knot.
    DragCorrection {
        /// The knot's Mach number.
        mach: f64,
    },
    /// A parameter kind added to the core after this binding was written.
    Other,
}

/// An estimate.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct EstimateOutput {
    /// The estimate.
    pub value: f64,
    /// Its standard error.
    pub standard_error: f64,
    /// Lower end of the confidence interval.
    pub lower: f64,
    /// Upper end of the confidence interval.
    pub upper: f64,
}

impl From<&Estimate<f64>> for EstimateOutput {
    fn from(e: &Estimate<f64>) -> Self {
        Self {
            value: e.value,
            standard_error: e.standard_error,
            lower: e.lower,
            upper: e.upper,
        }
    }
}

impl EstimateOutput {
    /// The estimate in SI units (m/s for the muzzle velocity). `None` for a
    /// parameter kind added to the core after this binding was written.
    fn from_parameter(e: &ParameterEstimate) -> Option<Self> {
        Some(match *e {
            ParameterEstimate::MuzzleVelocity(v) => Self {
                value: v.value.meters_per_second(),
                standard_error: v.standard_error.meters_per_second(),
                lower: v.lower.meters_per_second(),
                upper: v.upper.meters_per_second(),
            },
            ParameterEstimate::BallisticCoefficientScale(k) => (&k).into(),
            ParameterEstimate::DragCorrection { estimate, .. } => (&estimate).into(),
            _ => return None,
        })
    }
}

/// The result of a fit.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct TruingOutput {
    /// The fitted parameters.
    pub parameters: Vec<ParameterOutput>,
    /// Their estimates, SI units.
    pub estimates: Vec<EstimateOutput>,
    /// The correlation matrix.
    pub correlation: Vec<Vec<f64>>,
    /// χ² at the solution.
    pub chi_squared: f64,
    /// Degrees of freedom.
    pub degrees_of_freedom: usize,
    /// Factor applied to the observation uncertainties.
    pub uncertainty_scale: f64,
    /// Confidence level of the intervals.
    pub confidence_level: f64,
    /// Condition number of the column-scaled Jacobian.
    pub condition_number: f64,
    /// Normalized residuals by configuration.
    pub residuals: Vec<Vec<f64>>,
    /// Number of iterations.
    pub iterations: usize,
}

impl From<TruingResult> for TruingOutput {
    fn from(r: TruingResult) -> Self {
        Self {
            parameters: r
                .parameters
                .iter()
                .map(|p| match *p {
                    Parameter::MuzzleVelocity => ParameterOutput::MuzzleVelocity,
                    Parameter::BallisticCoefficientScale => {
                        ParameterOutput::BallisticCoefficientScale
                    }
                    Parameter::DragCorrection { mach } => ParameterOutput::DragCorrection { mach },
                    _ => ParameterOutput::Other,
                })
                .collect(),
            estimates: r
                .estimates()
                .iter()
                .filter_map(EstimateOutput::from_parameter)
                .collect(),
            correlation: r.correlation,
            chi_squared: r.chi_squared,
            degrees_of_freedom: r.degrees_of_freedom,
            uncertainty_scale: r.uncertainty_scale,
            confidence_level: r.confidence_level,
            condition_number: r.condition_number,
            residuals: r.residuals,
            iterations: r.iterations,
        }
    }
}

/// Fits the settings' parameters to the configurations' observations.
///
/// # Errors
///
/// Any error building the inputs or of the fit.
pub fn fit_truing(
    configurations: &[ConfigurationInput],
    settings: &TruingInput,
) -> Result<TruingOutput, BindingError> {
    let shots: Vec<AnyShot> = configurations
        .iter()
        .map(|c| c.shot.build())
        .collect::<Result<_, _>>()?;
    let observations: Vec<Vec<Observation>> = configurations
        .iter()
        .map(|c| c.observations.iter().map(ObservationInput::build).collect())
        .collect();
    let core: Vec<Configuration<'_, _, _, _>> = shots
        .iter()
        .zip(&observations)
        .map(|(s, o)| Configuration::new(s, o))
        .collect();
    Ok(settings.build()?.fit(&core)?.into())
}

/// Fits muzzle velocity and ballistic-coefficient scale to two velocities.
///
/// # Errors
///
/// Any error building the shot or of the fit.
pub fn ballistic_coefficient_from_velocities(
    shot: &ShotInput,
    near: VelocityAtInput,
    far: VelocityAtInput,
    uncertainty: f64,
) -> Result<TruingOutput, BindingError> {
    let pair = |v: VelocityAtInput| {
        (
            Length::from_meters(v.distance),
            Velocity::from_meters_per_second(v.velocity),
        )
    };
    Ok(core_velocity_pair(
        &shot.build()?,
        pair(near),
        pair(far),
        Velocity::from_meters_per_second(uncertainty),
    )?
    .into())
}

/// A distribution of an input, SI units.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum DistributionInput {
    /// Normal.
    Normal {
        /// Mean.
        mean: f64,
        /// Standard deviation.
        standard_deviation: f64,
    },
    /// Uniform on [low, high].
    Uniform {
        /// Lower bound.
        low: f64,
        /// Upper bound.
        high: f64,
    },
}

impl DistributionInput {
    fn build<T>(&self, make: impl Fn(f64) -> T) -> Distribution<T>
    where
        T: openballistics::uncertainty::Quantity,
    {
        match *self {
            Self::Normal {
                mean,
                standard_deviation,
            } => Distribution::normal(make(mean), make(standard_deviation)),
            Self::Uniform { low, high } => Distribution::uniform(make(low), make(high)),
        }
    }
}

/// The uncertain inputs (absent: not uncertain).
#[derive(Debug, Clone, Copy, PartialEq, Default, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct UncertainInputsInput {
    /// Muzzle velocity, m/s.
    #[serde(default)]
    pub muzzle_velocity: Option<DistributionInput>,
    /// Ballistic-coefficient scale factor.
    #[serde(default)]
    pub ballistic_coefficient_scale: Option<DistributionInput>,
    /// Added downrange wind, m/s.
    #[serde(default)]
    pub wind_downrange: Option<DistributionInput>,
    /// Added vertical wind, m/s.
    #[serde(default)]
    pub wind_vertical: Option<DistributionInput>,
    /// Added crossrange wind, m/s.
    #[serde(default)]
    pub wind_crossrange: Option<DistributionInput>,
    /// Site temperature, K.
    #[serde(default)]
    pub temperature: Option<DistributionInput>,
    /// Site station pressure, Pa.
    #[serde(default)]
    pub pressure: Option<DistributionInput>,
    /// Site relative humidity, fraction.
    #[serde(default)]
    pub relative_humidity: Option<DistributionInput>,
    /// Elevation error, rad.
    #[serde(default)]
    pub elevation: Option<DistributionInput>,
    /// Windage error, rad.
    #[serde(default)]
    pub windage: Option<DistributionInput>,
    /// Cant error, rad.
    #[serde(default)]
    pub cant: Option<DistributionInput>,
    /// Target distance, m.
    #[serde(default)]
    pub range: Option<DistributionInput>,
}

impl UncertainInputsInput {
    /// The core inputs.
    #[must_use]
    pub fn build(&self) -> UncertainInputs {
        let v = Velocity::from_meters_per_second;
        let a = Angle::from_radians;
        let mut u = UncertainInputs::new();
        if let Some(d) = &self.muzzle_velocity {
            u = u.with_muzzle_velocity(d.build(v));
        }
        if let Some(d) = &self.ballistic_coefficient_scale {
            u = u.with_ballistic_coefficient_scale(d.build(|x| x));
        }
        if let Some(d) = &self.wind_downrange {
            u = u.with_wind_downrange(d.build(v));
        }
        if let Some(d) = &self.wind_vertical {
            u = u.with_wind_vertical(d.build(v));
        }
        if let Some(d) = &self.wind_crossrange {
            u = u.with_wind_crossrange(d.build(v));
        }
        if let Some(d) = &self.temperature {
            u = u.with_temperature(d.build(Temperature::from_kelvin));
        }
        if let Some(d) = &self.pressure {
            u = u.with_pressure(d.build(Pressure::from_pascals));
        }
        if let Some(d) = &self.relative_humidity {
            u = u.with_relative_humidity(d.build(|x| x));
        }
        if let Some(d) = &self.elevation {
            u = u.with_elevation(d.build(a));
        }
        if let Some(d) = &self.windage {
            u = u.with_windage(d.build(a));
        }
        if let Some(d) = &self.cant {
            u = u.with_cant(d.build(a));
        }
        if let Some(d) = &self.range {
            u = u.with_range(d.build(Length::from_meters));
        }
        u
    }
}

/// The shape of a target.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum TargetShapeInput {
    /// A circle.
    Circle {
        /// Radius, m.
        radius: f64,
    },
    /// A rectangle.
    Rectangle {
        /// Width, m.
        width: f64,
        /// Height, m.
        height: f64,
    },
}

/// A target.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct TargetInput {
    /// Distance along the line of sight, m.
    pub distance: f64,
    /// Shape.
    pub shape: TargetShapeInput,
    /// Centre height above the line of sight, m (default 0).
    #[serde(default)]
    pub center_height: f64,
    /// Centre windage, m (default 0).
    #[serde(default)]
    pub center_windage: f64,
}

impl TargetInput {
    /// The core target.
    #[must_use]
    pub fn build(&self) -> Target {
        let shape = match self.shape {
            TargetShapeInput::Circle { radius } => TargetShape::Circle {
                radius: Length::from_meters(radius),
            },
            TargetShapeInput::Rectangle { width, height } => TargetShape::Rectangle {
                width: Length::from_meters(width),
                height: Length::from_meters(height),
            },
        };
        Target::new(Length::from_meters(self.distance), shape).with_center(
            Length::from_meters(self.center_height),
            Length::from_meters(self.center_windage),
        )
    }
}

/// Site conditions for the atmospheric inputs.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct SiteConditionsInput {
    /// Altitude, m.
    pub altitude: f64,
    /// Station pressure, Pa.
    pub pressure: f64,
    /// Temperature, K.
    pub temperature: f64,
    /// Relative humidity, fraction.
    #[serde(default)]
    pub relative_humidity: Option<f64>,
    /// Dew point, K.
    #[serde(default)]
    pub dew_point: Option<f64>,
    /// CO₂ mole fraction.
    #[serde(default)]
    pub carbon_dioxide_fraction: Option<f64>,
}

impl SiteConditionsInput {
    /// The core site conditions.
    ///
    /// # Errors
    ///
    /// [`BindingError::InvalidInput`] unless exactly one humidity is given.
    pub fn build(&self) -> Result<SiteConditions, BindingError> {
        let humidity = match (self.relative_humidity, self.dew_point) {
            (Some(h), None) => Humidity::Relative(h),
            (None, Some(t)) => Humidity::DewPoint(Temperature::from_kelvin(t)),
            _ => {
                return Err(invalid(
                    "site conditions need exactly one of `relativeHumidity` or `dewPoint`",
                ));
            }
        };
        let mut c = SiteConditions::new(
            Length::from_meters(self.altitude),
            Pressure::from_pascals(self.pressure),
            Temperature::from_kelvin(self.temperature),
            humidity,
        );
        if let Some(x) = self.carbon_dioxide_fraction {
            c = c.with_carbon_dioxide_fraction(x);
        }
        Ok(c)
    }
}

/// An uncertainty analysis.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct AnalysisInput {
    /// The shot.
    pub shot: ShotInput,
    /// The target.
    pub target: TargetInput,
    /// The uncertain inputs.
    #[serde(default)]
    pub inputs: UncertainInputsInput,
    /// Site conditions for atmospheric inputs.
    #[serde(default)]
    pub site_conditions: Option<SiteConditionsInput>,
    /// Confidence level of the hit-probability intervals.
    #[serde(default)]
    pub confidence_level: Option<f64>,
}

impl AnalysisInput {
    fn run<T>(
        &self,
        f: impl FnOnce(
            &UncertaintyAnalysis<'_, AnyDrag, AnyAtmosphere, AnyWind>,
        ) -> Result<T, BindingError>,
    ) -> Result<T, BindingError> {
        let shot = self.shot.build()?;
        let mut analysis =
            UncertaintyAnalysis::new(&shot, self.target.build(), self.inputs.build());
        if let Some(site) = &self.site_conditions {
            analysis = analysis.with_site_conditions(site.build()?);
        }
        if let Some(level) = self.confidence_level {
            analysis = analysis.with_confidence_level(level);
        }
        f(&analysis)
    }
}

/// A point of impact, m.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ImpactOutput {
    /// Height above the line of sight, m.
    pub height: f64,
    /// Windage, m.
    pub windage: f64,
}

impl From<&Impact> for ImpactOutput {
    fn from(i: &Impact) -> Self {
        Self {
            height: i.height.meters(),
            windage: i.windage.meters(),
        }
    }
}

/// A percentile of the impacts.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct PercentileOutput {
    /// The quantile, 0 to 1.
    pub quantile: f64,
    /// Height quantile, m.
    pub height: f64,
    /// Windage quantile, m.
    pub windage: f64,
}

/// The hit probability.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct HitProbabilityOutput {
    /// Hits.
    pub hits: u64,
    /// Samples.
    pub samples: u64,
    /// k/N.
    pub estimate: f64,
    /// Clopper–Pearson interval.
    pub clopper_pearson: [f64; 2],
    /// Wilson interval.
    pub wilson: [f64; 2],
    /// Confidence level.
    pub confidence_level: f64,
}

/// The result of a Monte Carlo analysis.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct MonteCarloOutput {
    /// Impacts in sampling order.
    pub impacts: Vec<ImpactOutput>,
    /// Mean impact.
    pub mean: ImpactOutput,
    /// Covariance of (height, windage), m².
    pub covariance: [[f64; 2]; 2],
    /// The hit probability.
    pub hit_probability: HitProbabilityOutput,
    /// Requested percentiles.
    pub percentiles: Vec<PercentileOutput>,
}

fn monte_carlo_output(
    r: &MonteCarloResult,
    percentiles: &[f64],
) -> Result<MonteCarloOutput, BindingError> {
    let p = r.hit_probability;
    Ok(MonteCarloOutput {
        impacts: r.impacts.iter().map(ImpactOutput::from).collect(),
        mean: (&r.mean).into(),
        covariance: r.covariance.map(|row| row.map(|c| c.square_meters())),
        hit_probability: HitProbabilityOutput {
            hits: p.hits,
            samples: p.samples,
            estimate: p.estimate,
            clopper_pearson: [p.clopper_pearson.0, p.clopper_pearson.1],
            wilson: [p.wilson.0, p.wilson.1],
            confidence_level: p.confidence_level,
        },
        percentiles: percentiles
            .iter()
            .map(|&q| {
                let i = r.percentile(q)?;
                Ok(PercentileOutput {
                    quantile: q,
                    height: i.height.meters(),
                    windage: i.windage.meters(),
                })
            })
            .collect::<Result<_, BindingError>>()?,
    })
}

/// Whether a finite number is an integer (exact comparison intended).
#[allow(clippy::float_cmp)]
fn is_integer(x: f64) -> bool {
    x.trunc() == x
}

/// Largest seed accepted: integers above 2⁵³ are not exact in JavaScript.
const MAX_SEED: f64 = 9_007_199_254_740_991.0;

/// Runs a Monte Carlo analysis with `samples` samples from ChaCha20 seeded
/// with `seed`, reporting the `percentiles`.
///
/// # Errors
///
/// [`BindingError::InvalidInput`] for a seed that is not an integer from 0
/// to 2⁵³ − 1 or a sample count that is not a non-negative integer, and any
/// error building the inputs or of the analysis.
pub fn monte_carlo(
    analysis: &AnalysisInput,
    samples: f64,
    seed: f64,
    percentiles: &[f64],
) -> Result<MonteCarloOutput, BindingError> {
    if !(seed.is_finite() && (0.0..=MAX_SEED).contains(&seed) && is_integer(seed)) {
        return Err(invalid("seed must be an integer from 0 to 2^53 − 1"));
    }
    if !(samples.is_finite() && samples >= 0.0 && is_integer(samples)) {
        return Err(invalid("samples must be a non-negative integer"));
    }
    analysis.run(|a| {
        let mut rng = ChaCha20Rng::seed_from_u64(seed as u64);
        let result = a.monte_carlo(samples as usize, &mut || rng.next_u64())?;
        monte_carlo_output(&result, percentiles)
    })
}

/// The name of an input.
fn input_name(input: Input) -> &'static str {
    match input {
        Input::MuzzleVelocity => "muzzleVelocity",
        Input::BallisticCoefficientScale => "ballisticCoefficientScale",
        Input::WindDownrange => "windDownrange",
        Input::WindVertical => "windVertical",
        Input::WindCrossrange => "windCrossrange",
        Input::Temperature => "temperature",
        Input::Pressure => "pressure",
        Input::RelativeHumidity => "relativeHumidity",
        Input::Elevation => "elevation",
        Input::Windage => "windage",
        Input::Cant => "cant",
        Input::Range => "range",
        _ => "other",
    }
}

/// The sensitivity to one input.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct SensitivityOutput {
    /// The input's name.
    pub input: &'static str,
    /// Its mean, SI.
    pub mean: f64,
    /// Its standard deviation, SI.
    pub standard_deviation: f64,
    /// (∂height/∂input) σ, m.
    pub height_per_standard_deviation: f64,
    /// (∂windage/∂input) σ, m.
    pub windage_per_standard_deviation: f64,
    /// Height elasticity, when defined.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub height_elasticity: Option<f64>,
    /// Windage elasticity, when defined.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub windage_elasticity: Option<f64>,
}

impl From<&Sensitivity> for SensitivityOutput {
    fn from(s: &Sensitivity) -> Self {
        Self {
            input: input_name(s.input),
            mean: s.mean.si_value(),
            standard_deviation: s.standard_deviation.si_value(),
            height_per_standard_deviation: s.height_per_standard_deviation.meters(),
            windage_per_standard_deviation: s.windage_per_standard_deviation.meters(),
            height_elasticity: s.height_elasticity,
            windage_elasticity: s.windage_elasticity,
        }
    }
}

/// One input's contribution to the variance.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ContributionOutput {
    /// The input's name.
    pub input: &'static str,
    /// Height variance, m².
    pub height_variance: f64,
    /// Windage variance, m².
    pub windage_variance: f64,
    /// Sum, m².
    pub total: f64,
    /// Fraction of the sum over inputs.
    pub fraction: f64,
}

impl From<&Contribution> for ContributionOutput {
    fn from(c: &Contribution) -> Self {
        Self {
            input: input_name(c.input),
            height_variance: c.height_variance.square_meters(),
            windage_variance: c.windage_variance.square_meters(),
            total: c.total.square_meters(),
            fraction: c.fraction,
        }
    }
}

/// The error budget.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ErrorBudgetOutput {
    /// Contributions, largest first.
    pub contributions: Vec<ContributionOutput>,
    /// Linearised height variance, m².
    pub height_variance: f64,
    /// Linearised windage variance, m².
    pub windage_variance: f64,
}

impl From<&ErrorBudget> for ErrorBudgetOutput {
    fn from(b: &ErrorBudget) -> Self {
        Self {
            contributions: b.contributions.iter().map(Into::into).collect(),
            height_variance: b.height_variance.square_meters(),
            windage_variance: b.windage_variance.square_meters(),
        }
    }
}

/// The sensitivities.
///
/// # Errors
///
/// Any error building the inputs or of the analysis.
pub fn sensitivities(analysis: &AnalysisInput) -> Result<Vec<SensitivityOutput>, BindingError> {
    analysis.run(|a| Ok(a.sensitivities()?.iter().map(Into::into).collect()))
}

/// The error budget.
///
/// # Errors
///
/// Any error building the inputs or of the analysis.
pub fn error_budget(analysis: &AnalysisInput) -> Result<ErrorBudgetOutput, BindingError> {
    analysis.run(|a| Ok((&a.error_budget()?).into()))
}

/// The impact with every input at its mean.
///
/// # Errors
///
/// Any error building the inputs or of the analysis.
pub fn nominal_impact(analysis: &AnalysisInput) -> Result<ImpactOutput, BindingError> {
    analysis.run(|a| Ok((&a.nominal_impact()?).into()))
}
