// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Uncertainty analysis: Monte Carlo dispersion and hit probability,
//! sensitivities and a linearised error budget.
//!
//! This module is **experimental**: its API may change in a minor release.
//!
//! # Inputs
//!
//! [`UncertainInputs`] gives a [`Distribution`] (normal or uniform) to any
//! of the inputs listed in [`Input`]. For the muzzle velocity, the
//! ballistic-coefficient scale factor, the site temperature, pressure and
//! relative humidity, and the target distance, the distribution is that of
//! the input's value, which replaces the shot's. For the wind components and
//! the elevation, windage and cant angles, it is that of an amount added to
//! the shot's own value (a uniform wind added to the shot's wind model, an
//! aiming or cant error added to the shot's angles), so its mean is usually
//! zero. Inputs without a distribution keep the shot's values. The
//! atmospheric inputs need the site conditions they modify
//! ([`UncertaintyAnalysis::with_site_conditions`]); the shot's atmosphere
//! is then replaced by a [`crate::atmosphere::SiteAtmosphere`] built from them.
//!
//! A sampled value outside an input's valid range (for example a negative
//! relative humidity from a wide normal distribution) makes the
//! trajectory, and so the analysis, fail with that input's error. Values are
//! never clamped or redrawn: choose distributions that stay in range, such
//! as a uniform one.
//!
//! Every run is a full trajectory of the shot's own model (point mass,
//! modified point mass or six degrees of freedom) with the shot's
//! integrator, to the target distance. The impact is the point where the
//! path crosses the target plane, the plane normal to the line of sight at
//! the target distance: its height above the line of sight and its windage
//! ([`crate::trajectory::TrajectoryPoint`]).
//!
//! # Monte Carlo
//!
//! [`UncertaintyAnalysis::monte_carlo`] draws N samples from a caller's
//! [`RandomSource`]. For each sample, the inputs with a distribution are
//! drawn in the order of [`Input`] (muzzle velocity first, range last): a
//! uniform value uses one integer from the source, a normal value two (see
//! [`crate::statistics`] for the Box–Muller transform). The same source
//! state therefore gives bit-for-bit the same results on a given target. The
//! result gives the impacts, their mean and sample covariance (divisor
//! N − 1, computed in two passes), percentiles and the hit probability.
//!
//! The hit probability is the fraction k/N of impacts inside the target
//! (boundary included), with the Clopper–Pearson exact interval (the
//! default) and the Wilson score interval at the analysis's confidence
//! level (see [`crate::statistics`] for their derivations). The intervals
//! express the Monte Carlo sampling uncertainty only: the model and the
//! input distributions are taken as exact.
//!
//! # Sensitivities and error budget
//!
//! [`UncertaintyAnalysis::sensitivities`] gives the derivative of the
//! impact height and windage with respect to each uncertain input, scaled
//! by the input's standard deviation (the first-order change of the impact
//! per standard deviation, a length), at the
//! point where every input is at its mean, by central differences with the
//! step h = 10⁻³ σ (σ the input's standard deviation; (b − a)/√12 for a
//! uniform distribution on [a, b]). The truncation error is of relative
//! order (h/σ)² = 10⁻⁶ of the second-order variation over one σ. Where the
//! input is a value (not an added amount), the elasticity
//! (∂y/∂x)(x/y) is also given.
//!
//! [`UncertaintyAnalysis::error_budget`] ranks the inputs by their
//! linearised contribution (∂y/∂x_i)² σ_i² to the variance of the height
//! and windage, which for independent inputs sum to the linearised
//! variance. [`ErrorBudget::variance_ratio`] compares that with a Monte
//! Carlo estimate: a ratio far from 1 shows that the impact is not linear in
//! the inputs over their spread.

use alloc::vec::Vec;

use crate::atmosphere::{Atmosphere, Humidity, SiteConditions};
use crate::drag::DragModel;
use crate::error::Error;
pub use crate::statistics::RandomSource;
use crate::statistics::{
    check_level, clopper_pearson_interval, normal_deviate, uniform_deviate, wilson_interval,
};
use crate::trajectory::{Shot, Variation, Wind, WindModel};
use crate::units::{Angle, Area, Length, Pressure, Temperature, Velocity};

/// Relative size of the central-difference steps of the sensitivities.
const SENSITIVITY_STEP: f64 = 1e-3;

mod sealed {
    pub trait Sealed {}
}

/// A quantity a [`Distribution`] can describe: a dimensionless number or
/// one of the unit types used by [`UncertainInputs`].
pub trait Quantity: Copy + sealed::Sealed {
    /// The value in SI units.
    fn to_si(self) -> f64;
    /// The quantity from a value in SI units.
    fn from_si(value: f64) -> Self;
}

macro_rules! quantity {
    ($t:ty, $get:ident, $make:path) => {
        impl sealed::Sealed for $t {}
        impl Quantity for $t {
            fn to_si(self) -> f64 {
                self.$get()
            }
            fn from_si(value: f64) -> Self {
                $make(value)
            }
        }
    };
}

impl sealed::Sealed for f64 {}
impl Quantity for f64 {
    fn to_si(self) -> f64 {
        self
    }
    fn from_si(value: f64) -> Self {
        value
    }
}
quantity!(Length, meters, Length::from_meters);
quantity!(
    Velocity,
    meters_per_second,
    Velocity::from_meters_per_second
);
quantity!(Angle, radians, Angle::from_radians);
quantity!(Temperature, kelvin, Temperature::from_kelvin);
quantity!(Pressure, pascals, Pressure::from_pascals);

/// A probability distribution of an uncertain input.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Distribution<T> {
    /// The normal distribution with this mean and standard deviation
    /// (finite, positive).
    Normal {
        /// The mean.
        mean: T,
        /// The standard deviation.
        standard_deviation: T,
    },
    /// The uniform distribution on [low, high] (finite, low < high).
    Uniform {
        /// The lower bound.
        low: T,
        /// The upper bound.
        high: T,
    },
}

impl<T: Quantity> Distribution<T> {
    /// A normal distribution.
    #[must_use]
    pub fn normal(mean: T, standard_deviation: T) -> Self {
        Self::Normal {
            mean,
            standard_deviation,
        }
    }

    /// A uniform distribution on [low, high].
    #[must_use]
    pub fn uniform(low: T, high: T) -> Self {
        Self::Uniform { low, high }
    }

    fn si(&self) -> SiDistribution {
        match *self {
            Self::Normal {
                mean,
                standard_deviation,
            } => SiDistribution::Normal(mean.to_si(), standard_deviation.to_si()),
            Self::Uniform { low, high } => SiDistribution::Uniform(low.to_si(), high.to_si()),
        }
    }
}

/// A distribution in SI units.
#[derive(Debug, Clone, Copy, PartialEq)]
enum SiDistribution {
    Normal(f64, f64),
    Uniform(f64, f64),
}

impl SiDistribution {
    fn check(&self, input: Input) -> Result<(), Error> {
        let ok = match *self {
            Self::Normal(mean, sd) => mean.is_finite() && sd.is_finite() && sd > 0.0,
            Self::Uniform(low, high) => low.is_finite() && high.is_finite() && low < high,
        };
        if ok {
            Ok(())
        } else {
            Err(Error::InvalidParameter {
                parameter: input.name(),
                value: match *self {
                    Self::Normal(_, sd) => sd,
                    Self::Uniform(low, _) => low,
                },
                expected: "a normal distribution with finite mean and finite, positive standard \
                           deviation, or a uniform distribution with finite bounds, low < high",
            })
        }
    }

    fn mean(&self) -> f64 {
        match *self {
            Self::Normal(mean, _) => mean,
            Self::Uniform(low, high) => 0.5 * (low + high),
        }
    }

    fn standard_deviation(&self) -> f64 {
        match *self {
            Self::Normal(_, sd) => sd,
            // Variance of the uniform distribution: (b − a)²/12.
            Self::Uniform(low, high) => (high - low) / libm::sqrt(12.0),
        }
    }

    fn sample<R: RandomSource + ?Sized>(&self, source: &mut R) -> f64 {
        match *self {
            Self::Normal(mean, sd) => mean + sd * normal_deviate(source),
            Self::Uniform(low, high) => low + (high - low) * uniform_deviate(source),
        }
    }
}

/// An uncertain input, in the order in which Monte Carlo samples are drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Input {
    /// Muzzle velocity (value), m/s.
    MuzzleVelocity,
    /// Ballistic-coefficient scale factor (value, dimensionless; 1 is the
    /// shot's own ballistic coefficient).
    BallisticCoefficientScale,
    /// Downrange wind added to the shot's wind, m/s.
    WindDownrange,
    /// Vertical (upward) wind added to the shot's wind, m/s.
    WindVertical,
    /// Crossrange wind (toward the right) added to the shot's wind, m/s.
    WindCrossrange,
    /// Site temperature (value), K.
    Temperature,
    /// Site station pressure (value), Pa.
    Pressure,
    /// Site relative humidity (value, fraction from 0 to 1).
    RelativeHumidity,
    /// Error added to the bore elevation, rad.
    Elevation,
    /// Error added to the bore windage angle, rad.
    Windage,
    /// Error added to the cant, rad.
    Cant,
    /// Target distance along the line of sight (value), m.
    Range,
}

/// Every input, in drawing order.
const INPUTS: [Input; 12] = [
    Input::MuzzleVelocity,
    Input::BallisticCoefficientScale,
    Input::WindDownrange,
    Input::WindVertical,
    Input::WindCrossrange,
    Input::Temperature,
    Input::Pressure,
    Input::RelativeHumidity,
    Input::Elevation,
    Input::Windage,
    Input::Cant,
    Input::Range,
];

impl Input {
    fn index(self) -> usize {
        self as usize
    }

    fn name(self) -> &'static str {
        match self {
            Self::MuzzleVelocity => "muzzle velocity distribution",
            Self::BallisticCoefficientScale => "ballistic coefficient scale distribution",
            Self::WindDownrange => "downrange wind distribution",
            Self::WindVertical => "vertical wind distribution",
            Self::WindCrossrange => "crossrange wind distribution",
            Self::Temperature => "temperature distribution",
            Self::Pressure => "pressure distribution",
            Self::RelativeHumidity => "relative humidity distribution",
            Self::Elevation => "elevation error distribution",
            Self::Windage => "windage error distribution",
            Self::Cant => "cant error distribution",
            Self::Range => "range distribution",
        }
    }

    /// Whether the distribution is of the input's value (not of an amount
    /// added to the shot's).
    fn is_value(self) -> bool {
        matches!(
            self,
            Self::MuzzleVelocity
                | Self::BallisticCoefficientScale
                | Self::Temperature
                | Self::Pressure
                | Self::RelativeHumidity
                | Self::Range
        )
    }

    fn is_atmospheric(self) -> bool {
        matches!(
            self,
            Self::Temperature | Self::Pressure | Self::RelativeHumidity
        )
    }
}

/// The distributions of the uncertain inputs (see the module
/// documentation for what each describes).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct UncertainInputs {
    distributions: [Option<SiDistribution>; 12],
}

impl UncertainInputs {
    /// No uncertain inputs.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    fn set(mut self, input: Input, distribution: SiDistribution) -> Self {
        if let Some(slot) = self.distributions.get_mut(input.index()) {
            *slot = Some(distribution);
        }
        self
    }

    /// The muzzle velocity.
    #[must_use]
    pub fn with_muzzle_velocity(self, d: Distribution<Velocity>) -> Self {
        self.set(Input::MuzzleVelocity, d.si())
    }

    /// The ballistic-coefficient scale factor (mean usually 1).
    #[must_use]
    pub fn with_ballistic_coefficient_scale(self, d: Distribution<f64>) -> Self {
        self.set(Input::BallisticCoefficientScale, d.si())
    }

    /// A downrange wind added to the shot's wind.
    #[must_use]
    pub fn with_wind_downrange(self, d: Distribution<Velocity>) -> Self {
        self.set(Input::WindDownrange, d.si())
    }

    /// A vertical wind added to the shot's wind.
    #[must_use]
    pub fn with_wind_vertical(self, d: Distribution<Velocity>) -> Self {
        self.set(Input::WindVertical, d.si())
    }

    /// A crossrange wind added to the shot's wind.
    #[must_use]
    pub fn with_wind_crossrange(self, d: Distribution<Velocity>) -> Self {
        self.set(Input::WindCrossrange, d.si())
    }

    /// The site temperature.
    #[must_use]
    pub fn with_temperature(self, d: Distribution<Temperature>) -> Self {
        self.set(Input::Temperature, d.si())
    }

    /// The site station pressure.
    #[must_use]
    pub fn with_pressure(self, d: Distribution<Pressure>) -> Self {
        self.set(Input::Pressure, d.si())
    }

    /// The site relative humidity (fraction from 0 to 1).
    #[must_use]
    pub fn with_relative_humidity(self, d: Distribution<f64>) -> Self {
        self.set(Input::RelativeHumidity, d.si())
    }

    /// An error added to the bore elevation.
    #[must_use]
    pub fn with_elevation(self, d: Distribution<Angle>) -> Self {
        self.set(Input::Elevation, d.si())
    }

    /// An error added to the bore windage angle.
    #[must_use]
    pub fn with_windage(self, d: Distribution<Angle>) -> Self {
        self.set(Input::Windage, d.si())
    }

    /// An error added to the cant.
    #[must_use]
    pub fn with_cant(self, d: Distribution<Angle>) -> Self {
        self.set(Input::Cant, d.si())
    }

    /// The target distance along the line of sight.
    #[must_use]
    pub fn with_range(self, d: Distribution<Length>) -> Self {
        self.set(Input::Range, d.si())
    }

    /// The inputs that have a distribution, in drawing order.
    pub fn inputs(&self) -> impl Iterator<Item = Input> + '_ {
        INPUTS
            .iter()
            .copied()
            .filter(|i| matches!(self.distributions.get(i.index()), Some(Some(_))))
    }

    fn present(&self) -> impl Iterator<Item = (Input, SiDistribution)> + '_ {
        INPUTS.iter().filter_map(|&i| {
            self.distributions
                .get(i.index())
                .copied()
                .flatten()
                .map(|d| (i, d))
        })
    }
}

/// The shape of a target, centred on its aim point.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum TargetShape {
    /// A circle of this radius.
    Circle {
        /// The radius.
        radius: Length,
    },
    /// A rectangle of this width (horizontal) and height.
    Rectangle {
        /// The full width.
        width: Length,
        /// The full height.
        height: Length,
    },
}

/// A target in the plane normal to the line of sight.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Target {
    /// Distance along the line of sight (the nominal value if the range is
    /// uncertain).
    pub distance: Length,
    /// The target's shape.
    pub shape: TargetShape,
    /// Height of the target's centre above the line of sight.
    pub center_height: Length,
    /// Windage (to the right) of the target's centre.
    pub center_windage: Length,
}

impl Target {
    /// A target at `distance`, centred on the line of sight.
    #[must_use]
    pub fn new(distance: Length, shape: TargetShape) -> Self {
        Self {
            distance,
            shape,
            center_height: Length::from_meters(0.0),
            center_windage: Length::from_meters(0.0),
        }
    }

    /// Moves the centre to `height` above and `windage` to the right of the
    /// line of sight.
    #[must_use]
    pub fn with_center(mut self, height: Length, windage: Length) -> Self {
        self.center_height = height;
        self.center_windage = windage;
        self
    }

    fn check(&self) -> Result<(), Error> {
        let positive = |parameter: &'static str, v: Length| {
            let x = v.meters();
            if x.is_finite() && x > 0.0 {
                Ok(())
            } else {
                Err(Error::InvalidParameter {
                    parameter,
                    value: x,
                    expected: "a finite, positive length (m)",
                })
            }
        };
        positive("target distance", self.distance)?;
        match self.shape {
            TargetShape::Circle { radius } => positive("target radius", radius)?,
            TargetShape::Rectangle { width, height } => {
                positive("target width", width)?;
                positive("target height", height)?;
            }
        }
        for (parameter, v) in [
            ("target centre height", self.center_height),
            ("target centre windage", self.center_windage),
        ] {
            if !v.is_finite() {
                return Err(Error::InvalidParameter {
                    parameter,
                    value: v.meters(),
                    expected: "a finite length (m)",
                });
            }
        }
        Ok(())
    }

    /// Whether an impact is inside the target (boundary included).
    #[must_use]
    pub fn contains(&self, impact: &Impact) -> bool {
        let dh = impact.height.meters() - self.center_height.meters();
        let dw = impact.windage.meters() - self.center_windage.meters();
        match self.shape {
            TargetShape::Circle { radius } => {
                let r = radius.meters();
                dh * dh + dw * dw <= r * r
            }
            TargetShape::Rectangle { width, height } => {
                libm::fabs(dw) <= 0.5 * width.meters() && libm::fabs(dh) <= 0.5 * height.meters()
            }
        }
    }
}

/// A point of impact in the target plane.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Impact {
    /// Height above the line of sight.
    pub height: Length,
    /// Windage, to the right of the line of sight.
    pub windage: Length,
}

/// The hit probability estimated by Monte Carlo.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct HitProbability {
    /// The number of hits k.
    pub hits: u64,
    /// The number of samples N.
    pub samples: u64,
    /// The estimate k/N.
    pub estimate: f64,
    /// The Clopper–Pearson exact interval (the default interval).
    pub clopper_pearson: (f64, f64),
    /// The Wilson score interval.
    pub wilson: (f64, f64),
    /// The confidence level of the intervals.
    pub confidence_level: f64,
}

impl HitProbability {
    /// The default interval (Clopper–Pearson).
    #[must_use]
    pub fn interval(&self) -> (f64, f64) {
        self.clopper_pearson
    }
}

/// The result of a Monte Carlo analysis.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct MonteCarloResult {
    /// Every impact, in sampling order.
    pub impacts: Vec<Impact>,
    /// The mean impact.
    pub mean: Impact,
    /// The sample covariance matrix of (height, windage), with divisor
    /// N − 1.
    pub covariance: [[Area; 2]; 2],
    /// The hit probability.
    pub hit_probability: HitProbability,
}

impl MonteCarloResult {
    /// The standard deviation of the impact height.
    #[must_use]
    pub fn height_standard_deviation(&self) -> Length {
        let [[hh, _], _] = self.covariance;
        Length::from_meters(libm::sqrt(hh.square_meters()))
    }

    /// The standard deviation of the impact windage.
    #[must_use]
    pub fn windage_standard_deviation(&self) -> Length {
        let [_, [_, ww]] = self.covariance;
        Length::from_meters(libm::sqrt(ww.square_meters()))
    }

    /// The q-quantile (0 ≤ q ≤ 1) of the height and of the windage, each
    /// taken separately: linear interpolation between order statistics,
    /// x_(⌊h⌋) + (h − ⌊h⌋)(x_(⌊h⌋+1) − x_(⌊h⌋)) with h = (N − 1)q
    /// (definition 7 of R. J. Hyndman and Y. Fan, "Sample quantiles in
    /// statistical packages", *Am. Stat.* 50 (1996) 361–365).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless 0 ≤ q ≤ 1.
    pub fn percentile(&self, q: f64) -> Result<Impact, Error> {
        if !(0.0..=1.0).contains(&q) {
            return Err(Error::InvalidParameter {
                parameter: "quantile",
                value: q,
                expected: "a number from 0 to 1",
            });
        }
        let quantile = |mut values: Vec<f64>| {
            values.sort_by(f64::total_cmp);
            let h = (values.len().saturating_sub(1)) as f64 * q;
            let lower = libm::floor(h);
            let i = lower as usize;
            let a = values.get(i).copied().unwrap_or(0.0);
            let b = values.get(i + 1).copied().unwrap_or(a);
            a + (h - lower) * (b - a)
        };
        Ok(Impact {
            height: Length::from_meters(quantile(
                self.impacts.iter().map(|i| i.height.meters()).collect(),
            )),
            windage: Length::from_meters(quantile(
                self.impacts.iter().map(|i| i.windage.meters()).collect(),
            )),
        })
    }
}

/// The value of an uncertain input, in the unit of its kind (see
/// [`Input`]). A temperature standard deviation is a temperature
/// difference in kelvin.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum InputValue {
    /// A speed (muzzle velocity, wind components).
    Velocity(Velocity),
    /// A temperature.
    Temperature(Temperature),
    /// A pressure.
    Pressure(Pressure),
    /// An angle (elevation, windage and cant errors).
    Angle(Angle),
    /// A length (target distance).
    Length(Length),
    /// A dimensionless number (ballistic-coefficient scale, relative
    /// humidity).
    Dimensionless(f64),
}

impl InputValue {
    fn of(input: Input, si: f64) -> Self {
        match input {
            Input::MuzzleVelocity
            | Input::WindDownrange
            | Input::WindVertical
            | Input::WindCrossrange => Self::Velocity(Velocity::from_meters_per_second(si)),
            Input::Temperature => Self::Temperature(Temperature::from_kelvin(si)),
            Input::Pressure => Self::Pressure(Pressure::from_pascals(si)),
            Input::Elevation | Input::Windage | Input::Cant => Self::Angle(Angle::from_radians(si)),
            Input::Range => Self::Length(Length::from_meters(si)),
            Input::BallisticCoefficientScale | Input::RelativeHumidity => Self::Dimensionless(si),
        }
    }

    /// The value in the SI unit of its variant: m/s, K, Pa, rad, m, or the
    /// number itself.
    #[must_use]
    pub fn si_value(&self) -> f64 {
        match *self {
            Self::Velocity(v) => v.meters_per_second(),
            Self::Temperature(t) => t.kelvin(),
            Self::Pressure(p) => p.pascals(),
            Self::Angle(a) => a.radians(),
            Self::Length(l) => l.meters(),
            Self::Dimensionless(x) => x,
        }
    }
}

/// The sensitivity of the impact to one input.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Sensitivity {
    /// The input.
    pub input: Input,
    /// The input's mean.
    pub mean: InputValue,
    /// The input's standard deviation.
    pub standard_deviation: InputValue,
    /// (∂(impact height)/∂(input)) σ: the change of the impact height per
    /// standard deviation of the input, to first order.
    pub height_per_standard_deviation: Length,
    /// (∂(impact windage)/∂(input)) σ, as for the height.
    pub windage_per_standard_deviation: Length,
    /// (∂h/∂x)(x/h) at the mean, for inputs that are values; `None` for
    /// added amounts, or where x or h is zero.
    pub height_elasticity: Option<f64>,
    /// (∂w/∂x)(x/w) at the mean, as for the height.
    pub windage_elasticity: Option<f64>,
}

/// One input's share of the linearised impact variance.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Contribution {
    /// The input.
    pub input: Input,
    /// (∂h/∂x)² σ²: its share of the variance of the impact height.
    pub height_variance: Area,
    /// (∂w/∂x)² σ²: its share of the variance of the impact windage.
    pub windage_variance: Area,
    /// The sum of both: the contribution to the mean square miss distance
    /// from the mean impact.
    pub total: Area,
    /// `total` as a fraction of the sum over all inputs.
    pub fraction: f64,
}

/// The linearised error budget.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct ErrorBudget {
    /// The contributions, largest first.
    pub contributions: Vec<Contribution>,
    /// The linearised variance of the impact height.
    pub height_variance: Area,
    /// The linearised variance of the impact windage.
    pub windage_variance: Area,
}

impl ErrorBudget {
    /// The ratios of the linearised variances of height and windage to the
    /// sample variances of a Monte Carlo result. Ratios near 1 show that the
    /// impact is close to linear in the inputs over their spread. A ratio is
    /// `None` where the sample variance is zero (for example the windage
    /// when no input moves the impact sideways).
    #[must_use]
    pub fn variance_ratio(&self, monte_carlo: &MonteCarloResult) -> (Option<f64>, Option<f64>) {
        let ratio = |linear: Area, sample: Area| {
            let s = sample.square_meters();
            (s > 0.0).then(|| linear.square_meters() / s)
        };
        let [[hh, _], [_, ww]] = monte_carlo.covariance;
        (
            ratio(self.height_variance, hh),
            ratio(self.windage_variance, ww),
        )
    }
}

/// An uncertainty analysis of a shot at a target.
#[derive(Debug, Clone)]
pub struct UncertaintyAnalysis<'s, D, A, W> {
    shot: &'s Shot<D, A, W>,
    target: Target,
    inputs: UncertainInputs,
    site: Option<SiteConditions>,
    confidence_level: f64,
}

impl<'s, D: DragModel, A: Atmosphere, W: WindModel> UncertaintyAnalysis<'s, D, A, W> {
    /// An analysis of `shot` at `target` with the uncertain `inputs` and a
    /// confidence level of 0.95.
    #[must_use]
    pub fn new(shot: &'s Shot<D, A, W>, target: Target, inputs: UncertainInputs) -> Self {
        Self {
            shot,
            target,
            inputs,
            site: None,
            confidence_level: 0.95,
        }
    }

    /// The site conditions for the atmospheric inputs: the shot's
    /// atmosphere is replaced by a site atmosphere built from them (with any
    /// uncertain temperature, pressure or relative humidity replaced by its
    /// sampled value).
    #[must_use]
    pub fn with_site_conditions(mut self, conditions: SiteConditions) -> Self {
        self.site = Some(conditions);
        self
    }

    /// The confidence level of the hit-probability intervals, strictly
    /// between 0 and 1 (default 0.95).
    #[must_use]
    pub fn with_confidence_level(mut self, level: f64) -> Self {
        self.confidence_level = level;
        self
    }

    fn check(&self) -> Result<(), Error> {
        self.target.check()?;
        check_level(self.confidence_level)?;
        for (input, d) in self.inputs.present() {
            d.check(input)?;
            if input.is_atmospheric() && self.site.is_none() {
                return Err(Error::InvalidParameter {
                    parameter: input.name(),
                    value: d.mean(),
                    expected: "site conditions (with_site_conditions) to modify when the \
                               temperature, pressure or humidity is uncertain",
                });
            }
        }
        Ok(())
    }

    /// The impact with every input in `values` (SI, indexed by input; `None`
    /// keeps the shot's value).
    fn impact(&self, values: &[Option<f64>; 12]) -> Result<Impact, Error> {
        let value = |input: Input| values.get(input.index()).copied().flatten();
        let mut variation = Variation::nominal(self.shot);
        if let Some(v) = value(Input::MuzzleVelocity) {
            variation.muzzle_velocity = Velocity::from_meters_per_second(v);
        }
        if let Some(k) = value(Input::BallisticCoefficientScale) {
            variation.ballistic_coefficient_scale = k;
        }
        let wind = |input| Velocity::from_meters_per_second(value(input).unwrap_or(0.0));
        variation.added_wind = Wind::new(
            wind(Input::WindDownrange),
            wind(Input::WindVertical),
            wind(Input::WindCrossrange),
        );
        if let Some(mut site) = self.site {
            if let Some(t) = value(Input::Temperature) {
                site.temperature = Temperature::from_kelvin(t);
            }
            if let Some(p) = value(Input::Pressure) {
                site.pressure = Pressure::from_pascals(p);
            }
            if let Some(h) = value(Input::RelativeHumidity) {
                site.humidity = Humidity::Relative(h);
            }
            variation.site = Some(site);
        }
        let angle = |input| Angle::from_radians(value(input).unwrap_or(0.0));
        variation.elevation = self.shot.elevation() + angle(Input::Elevation);
        variation.windage = self.shot.windage() + angle(Input::Windage);
        variation.cant = self.shot.cant() + angle(Input::Cant);
        let distance = value(Input::Range).map_or(self.target.distance, Length::from_meters);
        let table = self.shot.varied(&variation)?.trajectory(&[distance])?;
        let point = table.first().ok_or(Error::InvalidParameter {
            parameter: "target distance",
            value: distance.meters(),
            expected: "a distance reached by the trajectory",
        })?;
        Ok(Impact {
            height: point.height_above_line_of_sight,
            windage: point.windage,
        })
    }

    /// The values with every uncertain input at its mean.
    fn means(&self) -> [Option<f64>; 12] {
        let mut values = [None; 12];
        for (input, d) in self.inputs.present() {
            if let Some(slot) = values.get_mut(input.index()) {
                *slot = Some(d.mean());
            }
        }
        values
    }

    /// The impact with every uncertain input at its mean.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] for an invalid target,
    /// distribution or confidence level, or atmospheric inputs without site
    /// conditions, and any error of the trajectory.
    pub fn nominal_impact(&self) -> Result<Impact, Error> {
        self.check()?;
        self.impact(&self.means())
    }

    /// Runs `samples` Monte Carlo samples (at least 2) drawn from `source`.
    ///
    /// # Errors
    ///
    /// As for [`UncertaintyAnalysis::nominal_impact`], and
    /// [`Error::InvalidParameter`] for fewer than 2 samples. Any sample whose
    /// trajectory fails ends the analysis with that error.
    pub fn monte_carlo<R: RandomSource + ?Sized>(
        &self,
        samples: usize,
        source: &mut R,
    ) -> Result<MonteCarloResult, Error> {
        self.check()?;
        if samples < 2 {
            return Err(Error::InvalidParameter {
                parameter: "number of samples",
                value: samples as f64,
                expected: "at least 2 samples",
            });
        }
        let present: Vec<(Input, SiDistribution)> = self.inputs.present().collect();
        // Reserve no more than a modest amount up front: a huge sample
        // count grows the vector as it fills instead of failing at once.
        let mut impacts = Vec::with_capacity(samples.min(1 << 16));
        let mut hits = 0_u64;
        for _ in 0..samples {
            let mut values = [None; 12];
            for (input, d) in &present {
                if let Some(slot) = values.get_mut(input.index()) {
                    *slot = Some(d.sample(source));
                }
            }
            let impact = self.impact(&values)?;
            if self.target.contains(&impact) {
                hits += 1;
            }
            impacts.push(impact);
        }
        let n = samples as f64;
        let mean_h = impacts.iter().map(|i| i.height.meters()).sum::<f64>() / n;
        let mean_w = impacts.iter().map(|i| i.windage.meters()).sum::<f64>() / n;
        let (mut shh, mut sww, mut shw) = (0.0, 0.0, 0.0);
        for i in &impacts {
            let dh = i.height.meters() - mean_h;
            let dw = i.windage.meters() - mean_w;
            shh += dh * dh;
            sww += dw * dw;
            shw += dh * dw;
        }
        let d = n - 1.0;
        let trials = samples as u64;
        let hit_probability = HitProbability {
            hits,
            samples: trials,
            estimate: hits as f64 / n,
            clopper_pearson: clopper_pearson_interval(hits, trials, self.confidence_level)?,
            wilson: wilson_interval(hits, trials, self.confidence_level)?,
            confidence_level: self.confidence_level,
        };
        Ok(MonteCarloResult {
            impacts,
            mean: Impact {
                height: Length::from_meters(mean_h),
                windage: Length::from_meters(mean_w),
            },
            covariance: [
                [
                    Area::from_square_meters(shh / d),
                    Area::from_square_meters(shw / d),
                ],
                [
                    Area::from_square_meters(shw / d),
                    Area::from_square_meters(sww / d),
                ],
            ],
            hit_probability,
        })
    }

    /// The sensitivity of the impact to each uncertain input, in drawing
    /// order.
    ///
    /// # Errors
    ///
    /// As for [`UncertaintyAnalysis::nominal_impact`].
    pub fn sensitivities(&self) -> Result<Vec<Sensitivity>, Error> {
        self.check()?;
        let means = self.means();
        let nominal = self.impact(&means)?;
        let mut result = Vec::new();
        for (input, d) in self.inputs.present() {
            let (mean, sd) = (d.mean(), d.standard_deviation());
            let h = SENSITIVITY_STEP * sd;
            let mut plus = means;
            let mut minus = means;
            let (up, down) = (mean + h, mean - h);
            if let (Some(p), Some(m)) = (plus.get_mut(input.index()), minus.get_mut(input.index()))
            {
                *p = Some(up);
                *m = Some(down);
            }
            let width = up - down;
            let a = self.impact(&plus)?;
            let b = self.impact(&minus)?;
            let dh = (a.height.meters() - b.height.meters()) / width;
            let dw = (a.windage.meters() - b.windage.meters()) / width;
            let elasticity = |derivative: f64, y: f64| {
                (input.is_value() && mean != 0.0 && y != 0.0).then(|| derivative * mean / y)
            };
            result.push(Sensitivity {
                input,
                mean: InputValue::of(input, mean),
                standard_deviation: InputValue::of(input, sd),
                height_per_standard_deviation: Length::from_meters(dh * sd),
                windage_per_standard_deviation: Length::from_meters(dw * sd),
                height_elasticity: elasticity(dh, nominal.height.meters()),
                windage_elasticity: elasticity(dw, nominal.windage.meters()),
            });
        }
        Ok(result)
    }

    /// The linearised error budget, largest contribution first.
    ///
    /// # Errors
    ///
    /// As for [`UncertaintyAnalysis::nominal_impact`].
    pub fn error_budget(&self) -> Result<ErrorBudget, Error> {
        let sensitivities = self.sensitivities()?;
        let mut contributions: Vec<Contribution> = sensitivities
            .iter()
            .map(|s| {
                let h = s.height_per_standard_deviation.meters();
                let w = s.windage_per_standard_deviation.meters();
                Contribution {
                    input: s.input,
                    height_variance: Area::from_square_meters(h * h),
                    windage_variance: Area::from_square_meters(w * w),
                    total: Area::from_square_meters(h * h + w * w),
                    fraction: 0.0,
                }
            })
            .collect();
        let height_variance: f64 = contributions
            .iter()
            .map(|c| c.height_variance.square_meters())
            .sum();
        let windage_variance: f64 = contributions
            .iter()
            .map(|c| c.windage_variance.square_meters())
            .sum();
        let total = height_variance + windage_variance;
        for c in &mut contributions {
            c.fraction = if total > 0.0 {
                c.total.square_meters() / total
            } else {
                0.0
            };
        }
        contributions.sort_by(|a, b| b.total.square_meters().total_cmp(&a.total.square_meters()));
        Ok(ErrorBudget {
            contributions,
            height_variance: Area::from_square_meters(height_variance),
            windage_variance: Area::from_square_meters(windage_variance),
        })
    }
}
