// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Truing: calibrating a shot's muzzle velocity, ballistic coefficient and
//! drag curve against observed data.
//!
//! This module is **experimental**: its API may change in a minor release.
//!
//! # Observations and parameters
//!
//! An [`Observation`] is a measurement at a distance along the line of
//! sight: the height of the point of impact above the line of sight, its
//! windage, the projectile's velocity (speed relative to the ground) or its
//! time of flight, each with its standard uncertainty. Observations belong
//! to a [`Configuration`]: the shot (projectile, conditions, aim) they were
//! made with. Several configurations, for example shots at different
//! temperatures or aims, can be fitted together.
//!
//! [`Truing`] selects the parameters θ to fit, shared by all
//! configurations:
//!
//! - the muzzle velocity V₀: the fitted value is the muzzle velocity of the
//!   first configuration, and every other configuration's muzzle velocity
//!   moves by the same amount, so differences between configurations (for
//!   example from powder temperature) are kept;
//! - a ballistic-coefficient scale factor k_C: every band of every
//!   configuration's ballistic coefficient is multiplied by it;
//! - a drag-curve correction: the drag model's coefficient is multiplied by
//!   1 + δ(M), with δ linear between corrections δ_j at chosen Mach knots
//!   ([`CorrectedDrag`]). The knots must span every Mach number flown up to
//!   the last observation: a flight outside them is an error
//!   ([`Error::DragCorrectionOutOfRange`]), never an extrapolation.
//!
//! Every trajectory in the fit is a full trajectory of the shot's own model
//! (point mass, modified point mass or six degrees of freedom), computed
//! with the fit's integrator ([`Truing::with_integrator`]), by default the
//! adaptive Runge–Kutta method at relative tolerance 10⁻¹² so that the
//! integration error is far below any measurement uncertainty and does not
//! disturb the numerical derivatives.
//!
//! # Method
//!
//! Weighted nonlinear least squares: θ minimises
//! χ²(θ) = Σ_i ((y_i − f_i(θ))/σ_i)², with y_i the observations, σ_i their
//! uncertainties and f_i the model predictions. The minimisation is the
//! Levenberg–Marquardt method (K. Levenberg, *Q. Appl. Math.* 2 (1944)
//! 164–168; D. W. Marquardt, *J. SIAM* 11 (1963) 431–441). With the
//! weighted residuals r_i = (y_i − f_i)/σ_i and the weighted Jacobian
//! J_ij = (∂f_i/∂θ_j)/σ_i, each step Δ minimises
//! |r − JΔ|² + λ |DΔ|², D = diag(|J_j|) the column norms (Marquardt's
//! scaling). With z = DΔ and the column-scaled Jacobian J_s = J D⁻¹ = UΣVᵀ
//! (one-sided Jacobi singular value decomposition), the minimiser is
//! z = Σ_k v_k σ_k (u_k · r)/(σ_k² + λ). A step that lowers χ² is accepted
//! and λ divided by 10; otherwise (or if a trajectory fails) λ is multiplied
//! by 10 and the step recomputed. λ starts at 10⁻³.
//!
//! The Jacobian is formed by central differences,
//! ∂f/∂θ_j ≈ (f(θ + h_j e_j) − f(θ − h_j e_j))/(2h_j), with h_j = 10⁻⁵ s_j
//! and the parameter scale s_j = |V₀| for the muzzle velocity, |k_C| for
//! the scale factor and |1 + δ_j| for a drag correction. The truncation
//! error is of relative order (h_j/s_j)² = 10⁻¹⁰. The integration error of
//! a prediction f, about the relative tolerance τ times |f|, enters the
//! difference quotient as about τ|f|/h_j, that is a relative error of
//! (τ/10⁻⁵) |f|/(s_j |∂f/∂θ_j|): about 10⁻⁷ divided by the elasticity of the
//! prediction with respect to the parameter at the default τ = 10⁻¹². The
//! integrator's tolerances must therefore be far below the 10⁻⁵ relative
//! difference step; a looser integrator ([`Truing::with_integrator`])
//! degrades the derivatives, the identifiability test and the reported
//! uncertainties accordingly.
//!
//! The iteration has converged when the undamped Gauss–Newton step
//! (λ = 0, Σ_k v_k (u_k · r)/σ_k in scaled form) changes no parameter θ_j by
//! more than the larger of 10⁻¹⁰ s_j and 10⁻³ SE_j (SE_j its standard
//! error with the given uncertainties, scaled by the current
//! s = √(χ²/(n − p)) under [`ObservationUncertainty::RelativeOnly`]): the point is then stationary to
//! within a thousandth of the statistical uncertainty, which is also about
//! the resolution that the differenced Jacobian allows (its relative noise
//! of about 10⁻⁷ moves the Gauss–Newton step by about 10⁻⁷ √n SE_j, more
//! for correlated parameters); with exact data the 10⁻¹⁰ s_j bound applies.
//! That last Gauss–Newton step is then taken if it does not raise χ², so
//! the remaining error is of second order in it. (A test on the damped step
//! would stop early whenever λ is large.) It fails with [`Error::FitNotConverged`]
//! after the iteration limit (default 100 Jacobians), or if 50 successive
//! increases of λ give no step that does not raise χ²; if some trial
//! step failed then with an error other than a model leaving its domain
//! (which only shortens the step), that error is returned instead.
//!
//! # Uncertainty of the fitted parameters
//!
//! At the solution the covariance of θ is (JᵀJ)⁻¹ = D⁻¹ V Σ⁻² Vᵀ D⁻¹, the
//! linearised propagation of the observation uncertainties (W = diag(1/σ²)
//! is folded into J). With [`ObservationUncertainty::Known`] the σ_i are
//! taken as the true standard uncertainties, and two-sided confidence
//! intervals at level 1 − α are θ_j ± z SE_j with z = Φ⁻¹(1 − α/2). With
//! [`ObservationUncertainty::RelativeOnly`] the σ_i are only relative
//! weights: the covariance is scaled by s² = χ²/(n − p) (n observations, p
//! parameters) and the intervals use the Student-t quantile with n − p
//! degrees of freedom. The intervals are those of the linearised model;
//! they are accurate when the uncertainties are small enough that the
//! predictions are close to linear in θ over a few standard errors.
//!
//! # Identifiability
//!
//! The fit refuses, with [`Error::ParametersNotIdentifiable`], parameters the
//! data cannot determine:
//!
//! - fewer observations than parameters (n < p), or n = p when the
//!   uncertainty scale is to be estimated;
//! - a parameter with no effect on any observation (a zero Jacobian column),
//!   for example a drag knot whose neighbouring intervals the flight never
//!   reaches;
//! - parameters whose effects the observations cannot tell apart: the
//!   condition number σ_max/σ_min of the column-scaled Jacobian J_s exceeds
//!   10⁶, for example muzzle velocity and ballistic coefficient fitted to
//!   drops at a single distance. The parameter named is the one with the
//!   largest component in the singular vector of σ_min.
//!
//! These checks are made at the start and at every iteration. The limit of
//! 10⁶ follows from the precision of the differenced Jacobian (about 10⁻⁷
//! relative at the default integrator): a combination of parameters whose
//! singular value is below 10⁻⁶ of the largest is within about ten times
//! that noise and cannot be resolved.
//!
//! With [`ObservationUncertainty::RelativeOnly`] and residuals that are all
//! exactly zero (χ² = 0, possible only for exact data), the estimated
//! uncertainty scale is zero and no interval exists: the fit returns
//! [`Error::InvalidParameter`]. Use known uncertainties for exact data.
//!
//! # Example
//!
//! ```
//! use openballistics::atmosphere::StandardAtmosphere;
//! use openballistics::drag::ConstantDrag;
//! use openballistics::trajectory::{BallisticCoefficient, Projectile, Shot};
//! use openballistics::truing::{Configuration, Observation, Truing};
//! use openballistics::units::{ArealDensity, Length, Velocity};
//!
//! let projectile = Projectile::new(
//!     ConstantDrag::new(0.3)?,
//!     BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(300.0))?,
//! );
//! let shot = Shot::new(projectile, StandardAtmosphere::new(), Velocity::from_meters_per_second(800.0));
//! // Chronograph readings at 50 m and 250 m, ±1 m/s.
//! let observations = [
//!     Observation::velocity(Length::from_meters(50.0), Velocity::from_meters_per_second(781.0), Velocity::from_meters_per_second(1.0)),
//!     Observation::velocity(Length::from_meters(250.0), Velocity::from_meters_per_second(712.0), Velocity::from_meters_per_second(1.0)),
//! ];
//! let fit = Truing::new()
//!     .with_muzzle_velocity(true)
//!     .with_ballistic_coefficient_scale(true)
//!     .fit(&[Configuration::new(&shot, &observations)])?;
//! let v0 = fit.muzzle_velocity().unwrap();
//! let k = fit.ballistic_coefficient_scale().unwrap();
//! assert!((v0.value.meters_per_second() - 800.0).abs() < 20.0);
//! assert!(k.lower < k.value && k.value < k.upper);
//! # Ok::<(), openballistics::Error>(())
//! ```

use alloc::vec;
use alloc::vec::Vec;

use crate::atmosphere::Atmosphere;
use crate::drag::{CorrectedDrag, DragModel, check_knots};
use crate::error::Error;
use crate::statistics::{
    SingularValueDecomposition, check_level, dot, normal_quantile, student_t_quantile,
};
use crate::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Shot, TrajectoryPoint, Variation,
    WindModel, is_domain_error,
};
use crate::units::{AngularVelocity, Length, Time, Velocity};

/// Relative size of the central-difference steps.
const DIFFERENCE_STEP: f64 = 1e-5;
/// Convergence: largest parameter change, relative to the parameter scale.
const STEP_TOLERANCE: f64 = 1e-10;
/// Convergence: largest Gauss–Newton step relative to the parameter's
/// standard error.
const STATISTICAL_TOLERANCE: f64 = 1e-3;
/// Largest condition number of the column-scaled Jacobian.
const CONDITION_LIMIT: f64 = 1e6;
/// Initial Levenberg–Marquardt damping.
const INITIAL_DAMPING: f64 = 1e-3;
/// Largest number of successive damping increases.
const DAMPING_INCREASES: usize = 50;

/// A measured quantity with its standard uncertainty.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Measurement {
    /// Height of the projectile above the line of sight
    /// ([`TrajectoryPoint::height_above_line_of_sight`]).
    Height {
        /// The measured height.
        value: Length,
        /// Its standard uncertainty.
        uncertainty: Length,
    },
    /// Windage: displacement to the right of the line of sight
    /// ([`TrajectoryPoint::windage`]).
    Windage {
        /// The measured windage.
        value: Length,
        /// Its standard uncertainty.
        uncertainty: Length,
    },
    /// Speed relative to the ground ([`TrajectoryPoint::velocity`]).
    Velocity {
        /// The measured speed.
        value: Velocity,
        /// Its standard uncertainty.
        uncertainty: Velocity,
    },
    /// Time of flight from the muzzle ([`TrajectoryPoint::time`]).
    TimeOfFlight {
        /// The measured time.
        value: Time,
        /// Its standard uncertainty.
        uncertainty: Time,
    },
}

impl Measurement {
    /// (value, uncertainty) in SI units.
    fn si(&self) -> (f64, f64) {
        match *self {
            Self::Height { value, uncertainty } | Self::Windage { value, uncertainty } => {
                (value.meters(), uncertainty.meters())
            }
            Self::Velocity { value, uncertainty } => {
                (value.meters_per_second(), uncertainty.meters_per_second())
            }
            Self::TimeOfFlight { value, uncertainty } => (value.seconds(), uncertainty.seconds()),
        }
    }

    /// The predicted value at a trajectory point, SI units.
    fn predicted(&self, point: &TrajectoryPoint) -> f64 {
        match self {
            Self::Height { .. } => point.height_above_line_of_sight.meters(),
            Self::Windage { .. } => point.windage.meters(),
            Self::Velocity { .. } => point.velocity.meters_per_second(),
            Self::TimeOfFlight { .. } => point.time.seconds(),
        }
    }
}

/// A measurement at a distance along the line of sight.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Observation {
    /// Distance along the line of sight (as in [`Shot::trajectory`]).
    pub distance: Length,
    /// What was measured there.
    pub measurement: Measurement,
}

impl Observation {
    /// An observation of `measurement` at `distance`.
    #[must_use]
    pub fn new(distance: Length, measurement: Measurement) -> Self {
        Self {
            distance,
            measurement,
        }
    }

    /// A height above the line of sight with its uncertainty.
    #[must_use]
    pub fn height(distance: Length, value: Length, uncertainty: Length) -> Self {
        Self::new(distance, Measurement::Height { value, uncertainty })
    }

    /// A windage with its uncertainty.
    #[must_use]
    pub fn windage(distance: Length, value: Length, uncertainty: Length) -> Self {
        Self::new(distance, Measurement::Windage { value, uncertainty })
    }

    /// A velocity with its uncertainty.
    #[must_use]
    pub fn velocity(distance: Length, value: Velocity, uncertainty: Velocity) -> Self {
        Self::new(distance, Measurement::Velocity { value, uncertainty })
    }

    /// A time of flight with its uncertainty.
    #[must_use]
    pub fn time_of_flight(distance: Length, value: Time, uncertainty: Time) -> Self {
        Self::new(distance, Measurement::TimeOfFlight { value, uncertainty })
    }
}

/// A shot and the observations made with it.
#[derive(Debug)]
pub struct Configuration<'a, D, A, W> {
    /// The shot, with its nominal muzzle velocity and ballistic coefficient
    /// (the starting point of the fit).
    pub shot: &'a Shot<D, A, W>,
    /// The observations.
    pub observations: &'a [Observation],
}

impl<D, A, W> Clone for Configuration<'_, D, A, W> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<D, A, W> Copy for Configuration<'_, D, A, W> {}

impl<'a, D, A, W> Configuration<'a, D, A, W> {
    /// A configuration of `shot` with `observations`.
    #[must_use]
    pub fn new(shot: &'a Shot<D, A, W>, observations: &'a [Observation]) -> Self {
        Self { shot, observations }
    }
}

/// How the observation uncertainties are to be interpreted.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum ObservationUncertainty {
    /// The uncertainties are the true standard uncertainties (the default).
    #[default]
    Known,
    /// The uncertainties are relative weights only; their common scale is
    /// estimated from the scatter of the residuals, s² = χ²/(n − p).
    RelativeOnly,
}

/// A fitted parameter.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Parameter {
    /// The muzzle velocity of the first configuration, m/s.
    MuzzleVelocity,
    /// The ballistic-coefficient scale factor k_C (dimensionless).
    BallisticCoefficientScale,
    /// The drag correction δ (dimensionless) at a Mach knot.
    DragCorrection {
        /// The knot's Mach number.
        mach: f64,
    },
}

impl Parameter {
    fn name(&self) -> &'static str {
        match self {
            Self::MuzzleVelocity => "muzzle velocity",
            Self::BallisticCoefficientScale => "ballistic coefficient scale",
            Self::DragCorrection { .. } => "drag correction",
        }
    }
}

/// An estimate with its standard error and confidence interval.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Estimate<T> {
    /// The estimate.
    pub value: T,
    /// Its standard error.
    pub standard_error: T,
    /// The lower end of the two-sided confidence interval.
    pub lower: T,
    /// The upper end of the two-sided confidence interval.
    pub upper: T,
}

impl Estimate<f64> {
    fn map<T>(self, f: impl Fn(f64) -> T) -> Estimate<T> {
        Estimate {
            value: f(self.value),
            standard_error: f(self.standard_error),
            lower: f(self.lower),
            upper: f(self.upper),
        }
    }
}

/// The result of a fit.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct TruingResult {
    /// The fitted parameters, in the order of [`TruingResult::estimates`]
    /// and of the rows and columns of [`TruingResult::correlation`]: muzzle
    /// velocity, scale factor, then drag corrections by knot, each if
    /// fitted.
    pub parameters: Vec<Parameter>,
    /// Estimates in SI units, in the order of `parameters`.
    values: Vec<Estimate<f64>>,
    /// The correlation matrix ρ of the parameters (dimensionless). The
    /// covariance of parameters i and j is ρ_ij SE_i SE_j with the standard
    /// errors of [`TruingResult::estimates`].
    pub correlation: Vec<Vec<f64>>,
    /// χ² at the solution (with the observations' own uncertainties).
    pub chi_squared: f64,
    /// Degrees of freedom n − p.
    pub degrees_of_freedom: usize,
    /// The factor s applied to the observation uncertainties: 1 for
    /// [`ObservationUncertainty::Known`], √(χ²/(n − p)) for
    /// [`ObservationUncertainty::RelativeOnly`].
    pub uncertainty_scale: f64,
    /// The confidence level of the intervals.
    pub confidence_level: f64,
    /// Condition number of the column-scaled Jacobian at the solution.
    pub condition_number: f64,
    /// Normalized residuals (y − f)/σ of each observation, by configuration.
    pub residuals: Vec<Vec<f64>>,
    /// The number of Levenberg–Marquardt iterations.
    pub iterations: usize,
}

/// The estimate of one fitted parameter, in its own unit.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum ParameterEstimate {
    /// The muzzle velocity of the first configuration.
    MuzzleVelocity(Estimate<Velocity>),
    /// The ballistic-coefficient scale factor k_C (dimensionless).
    BallisticCoefficientScale(Estimate<f64>),
    /// The drag correction δ (dimensionless) at a Mach knot.
    DragCorrection {
        /// The knot's Mach number.
        mach: f64,
        /// The estimate of δ.
        estimate: Estimate<f64>,
    },
}

impl TruingResult {
    /// The estimate of every fitted parameter, in the order of
    /// [`TruingResult::parameters`].
    #[must_use]
    pub fn estimates(&self) -> Vec<ParameterEstimate> {
        self.parameters
            .iter()
            .zip(&self.values)
            .map(|(p, e)| match *p {
                Parameter::MuzzleVelocity => {
                    ParameterEstimate::MuzzleVelocity(e.map(Velocity::from_meters_per_second))
                }
                Parameter::BallisticCoefficientScale => {
                    ParameterEstimate::BallisticCoefficientScale(*e)
                }
                Parameter::DragCorrection { mach } => {
                    ParameterEstimate::DragCorrection { mach, estimate: *e }
                }
            })
            .collect()
    }

    fn find(&self, wanted: impl Fn(&Parameter) -> bool) -> Option<Estimate<f64>> {
        self.parameters
            .iter()
            .zip(&self.values)
            .find(|(p, _)| wanted(p))
            .map(|(_, e)| *e)
    }

    /// The fitted muzzle velocity of the first configuration, if fitted.
    #[must_use]
    pub fn muzzle_velocity(&self) -> Option<Estimate<Velocity>> {
        self.find(|p| matches!(p, Parameter::MuzzleVelocity))
            .map(|e| e.map(Velocity::from_meters_per_second))
    }

    /// The fitted ballistic-coefficient scale factor, if fitted.
    #[must_use]
    pub fn ballistic_coefficient_scale(&self) -> Option<Estimate<f64>> {
        self.find(|p| matches!(p, Parameter::BallisticCoefficientScale))
    }

    /// The fitted drag corrections as `(Mach number, δ)`.
    #[must_use]
    pub fn drag_corrections(&self) -> Vec<(f64, Estimate<f64>)> {
        self.parameters
            .iter()
            .zip(&self.values)
            .filter_map(|(p, e)| match p {
                Parameter::DragCorrection { mach } => Some((*mach, *e)),
                _ => None,
            })
            .collect()
    }

    /// `ballistic_coefficient` scaled by the fitted factor (unchanged if
    /// the factor was not fitted).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the scaled value is invalid.
    pub fn ballistic_coefficient(
        &self,
        ballistic_coefficient: &BallisticCoefficient,
    ) -> Result<BallisticCoefficient, Error> {
        match self.ballistic_coefficient_scale() {
            Some(k) => ballistic_coefficient.scaled(k.value),
            None => Ok(ballistic_coefficient.clone()),
        }
    }

    /// `drag` corrected by the fitted drag corrections.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if no drag correction was fitted.
    pub fn corrected_drag<D: DragModel>(&self, drag: D) -> Result<CorrectedDrag<D>, Error> {
        let corrections: Vec<(f64, f64)> = self
            .drag_corrections()
            .iter()
            .map(|(m, e)| (*m, e.value))
            .collect();
        CorrectedDrag::new(drag, &corrections)
    }
}

/// The settings of a fit: which parameters, how the uncertainties are
/// interpreted, the confidence level and the integrator.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Truing {
    muzzle_velocity: bool,
    ballistic_coefficient_scale: bool,
    drag_knots: Vec<f64>,
    uncertainty: ObservationUncertainty,
    confidence_level: f64,
    integrator: Integrator,
    max_iterations: usize,
}

impl Default for Truing {
    fn default() -> Self {
        Self::new()
    }
}

/// The default integrator of a fit: adaptive Runge–Kutta at relative
/// tolerance 10⁻¹² and absolute tolerances 10⁻¹² in SI units.
fn tight_integrator() -> Integrator {
    let tolerances = AdaptiveTolerances::default()
        .with_relative(1e-12)
        .with_position(Length::from_meters(1e-12))
        .with_velocity(Velocity::from_meters_per_second(1e-12))
        .with_spin(AngularVelocity::from_radians_per_second(1e-12));
    #[cfg(feature = "six-dof")]
    let tolerances = tolerances
        .with_axis(1e-12)
        .with_angular_momentum(AngularVelocity::from_radians_per_second(1e-12));
    Integrator::AdaptiveRungeKutta4(tolerances)
}

impl Truing {
    /// A fit of no parameters yet, with known uncertainties, 95 %
    /// confidence intervals, the tight default integrator and at most 100
    /// iterations. Select parameters with the `with_*` methods.
    #[must_use]
    pub fn new() -> Self {
        Self {
            muzzle_velocity: false,
            ballistic_coefficient_scale: false,
            drag_knots: Vec::new(),
            uncertainty: ObservationUncertainty::Known,
            confidence_level: 0.95,
            integrator: tight_integrator(),
            max_iterations: 100,
        }
    }

    /// Whether to fit the muzzle velocity.
    #[must_use]
    pub fn with_muzzle_velocity(mut self, fit: bool) -> Self {
        self.muzzle_velocity = fit;
        self
    }

    /// Whether to fit the ballistic-coefficient scale factor.
    #[must_use]
    pub fn with_ballistic_coefficient_scale(mut self, fit: bool) -> Self {
        self.ballistic_coefficient_scale = fit;
        self
    }

    /// Fits a drag correction δ_j at each of these Mach knots (at least two,
    /// strictly increasing, spanning every Mach number flown). An empty
    /// list fits none.
    #[must_use]
    pub fn with_drag_correction(mut self, knots: &[f64]) -> Self {
        self.drag_knots = knots.to_vec();
        self
    }

    /// How the observation uncertainties are interpreted (default
    /// [`ObservationUncertainty::Known`]).
    #[must_use]
    pub fn with_observation_uncertainty(mut self, uncertainty: ObservationUncertainty) -> Self {
        self.uncertainty = uncertainty;
        self
    }

    /// The confidence level of the reported intervals, strictly between 0
    /// and 1 (default 0.95).
    #[must_use]
    pub fn with_confidence_level(mut self, level: f64) -> Self {
        self.confidence_level = level;
        self
    }

    /// The integrator used for every trajectory of the fit, replacing each
    /// shot's own (default: adaptive, relative tolerance 10⁻¹²).
    #[must_use]
    pub fn with_integrator(mut self, integrator: Integrator) -> Self {
        self.integrator = integrator;
        self
    }

    /// The largest number of iterations (default 100).
    #[must_use]
    pub fn with_max_iterations(mut self, iterations: usize) -> Self {
        self.max_iterations = iterations;
        self
    }

    fn parameters(&self) -> Vec<Parameter> {
        let mut parameters = Vec::new();
        if self.muzzle_velocity {
            parameters.push(Parameter::MuzzleVelocity);
        }
        if self.ballistic_coefficient_scale {
            parameters.push(Parameter::BallisticCoefficientScale);
        }
        for &mach in &self.drag_knots {
            parameters.push(Parameter::DragCorrection { mach });
        }
        parameters
    }

    /// Fits the selected parameters to the observations of every
    /// configuration.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] for invalid settings or
    /// observations (no parameter selected, no configuration, a distance
    /// that is not finite and non-negative, a value that is not finite, an
    /// uncertainty that is not finite and positive, fewer than two drag
    /// knots), [`Error::ParametersNotIdentifiable`] if the data cannot
    /// determine the parameters (see the module documentation),
    /// [`Error::FitNotConverged`] if the iteration does not converge, and any
    /// error of the trajectories at the starting point.
    pub fn fit<D: DragModel, A: Atmosphere, W: WindModel>(
        &self,
        configurations: &[Configuration<'_, D, A, W>],
    ) -> Result<TruingResult, Error> {
        let parameters = self.parameters();
        let problem = Problem::new(self, &parameters, configurations)?;
        problem.solve()
    }
}

/// Fits the muzzle velocity and the ballistic-coefficient scale factor to
/// two velocities measured on the same flight: `near` and `far`, each
/// `(distance along the line of sight, speed)`, both with standard
/// uncertainty `uncertainty`. A `near` distance of zero is the muzzle
/// velocity itself. With two observations and two parameters the fit is
/// exact (χ² = 0) and the confidence intervals come from `uncertainty`.
///
/// The shot supplies everything else (drag model, nominal ballistic
/// coefficient, atmosphere, aim); the fitted ballistic coefficient is
/// [`TruingResult::ballistic_coefficient`] of the shot's own.
///
/// # Errors
///
/// As for [`Truing::fit`].
pub fn ballistic_coefficient_from_velocities<D: DragModel, A: Atmosphere, W: WindModel>(
    shot: &Shot<D, A, W>,
    near: (Length, Velocity),
    far: (Length, Velocity),
    uncertainty: Velocity,
) -> Result<TruingResult, Error> {
    let observations = [
        Observation::velocity(near.0, near.1, uncertainty),
        Observation::velocity(far.0, far.1, uncertainty),
    ];
    Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&[Configuration::new(shot, &observations)])
}

/// A configuration prepared for repeated evaluation.
struct Prepared<'c, 'a, D, A, W> {
    configuration: &'c Configuration<'a, D, A, W>,
    /// Sorted distinct distances.
    distances: Vec<Length>,
    /// For each observation, the index of its distance.
    index: Vec<usize>,
}

struct Problem<'t, 'c, 'a, D, A, W> {
    truing: &'t Truing,
    parameters: &'t [Parameter],
    prepared: Vec<Prepared<'c, 'a, D, A, W>>,
    /// Observed values, SI.
    observed: Vec<f64>,
    /// Their uncertainties, SI.
    sigma: Vec<f64>,
    /// The muzzle velocity of the first configuration.
    reference_velocity: f64,
}

/// The result of a Jacobian and its decomposition.
struct Linearization {
    /// Column norms of the weighted Jacobian.
    norms: Vec<f64>,
    svd: SingularValueDecomposition,
}

impl<'t, 'c, 'a, D: DragModel, A: Atmosphere, W: WindModel> Problem<'t, 'c, 'a, D, A, W> {
    fn new(
        truing: &'t Truing,
        parameters: &'t [Parameter],
        configurations: &'c [Configuration<'a, D, A, W>],
    ) -> Result<Self, Error> {
        if parameters.is_empty() {
            return Err(Error::InvalidParameter {
                parameter: "fitted parameters",
                value: 0.0,
                expected: "at least one parameter to fit",
            });
        }
        check_level(truing.confidence_level)?;
        if !truing.drag_knots.is_empty() {
            if truing.drag_knots.len() < 2 {
                return Err(Error::InvalidParameter {
                    parameter: "drag correction knots",
                    value: truing.drag_knots.len() as f64,
                    expected: "at least two knots",
                });
            }
            check_knots(truing.drag_knots.iter().copied())?;
        }
        let Some(first) = configurations.first() else {
            return Err(Error::InvalidParameter {
                parameter: "configurations",
                value: 0.0,
                expected: "at least one configuration",
            });
        };
        let mut observed = Vec::new();
        let mut sigma = Vec::new();
        let mut prepared = Vec::with_capacity(configurations.len());
        for configuration in configurations {
            let mut distances: Vec<Length> = Vec::new();
            for o in configuration.observations {
                let d = o.distance.meters();
                if !(d.is_finite() && d >= 0.0) {
                    return Err(Error::InvalidParameter {
                        parameter: "observation distance",
                        value: d,
                        expected: "a finite, non-negative distance (m)",
                    });
                }
                let (value, uncertainty) = o.measurement.si();
                if !value.is_finite() {
                    return Err(Error::InvalidParameter {
                        parameter: "observed value",
                        value,
                        expected: "a finite value",
                    });
                }
                if !(uncertainty.is_finite() && uncertainty > 0.0) {
                    return Err(Error::InvalidParameter {
                        parameter: "observation uncertainty",
                        value: uncertainty,
                        expected: "a finite, positive uncertainty",
                    });
                }
                observed.push(value);
                sigma.push(uncertainty);
                distances.push(o.distance);
            }
            distances.sort_by(|a, b| a.meters().total_cmp(&b.meters()));
            distances.dedup();
            let index = configuration
                .observations
                .iter()
                .map(|o| distances.partition_point(|d| d.meters() < o.distance.meters()))
                .collect();
            prepared.push(Prepared {
                configuration,
                distances,
                index,
            });
        }
        let (n, p) = (observed.len(), parameters.len());
        let needed = match truing.uncertainty {
            ObservationUncertainty::Known => p,
            ObservationUncertainty::RelativeOnly => p + 1,
        };
        if n < needed {
            let index = p.saturating_sub(1);
            return Err(Error::ParametersNotIdentifiable {
                parameter: parameters
                    .get(index)
                    .map_or("fitted parameters", Parameter::name),
                index,
                reason: "there are fewer observations than fitted parameters (or, with \
                         uncertainties to be estimated, not more)",
            });
        }
        Ok(Self {
            truing,
            parameters,
            prepared,
            observed,
            sigma,
            reference_velocity: first.shot.muzzle_velocity().meters_per_second(),
        })
    }

    /// The starting parameters: the first shot's muzzle velocity, scale 1,
    /// no drag correction.
    fn start(&self) -> Vec<f64> {
        self.parameters
            .iter()
            .map(|p| match p {
                Parameter::MuzzleVelocity => self.reference_velocity,
                Parameter::BallisticCoefficientScale => 1.0,
                Parameter::DragCorrection { .. } => 0.0,
            })
            .collect()
    }

    /// The scale s_j of each parameter.
    fn scales(&self, theta: &[f64]) -> Vec<f64> {
        self.parameters
            .iter()
            .zip(theta)
            .map(|(p, &t)| match p {
                Parameter::MuzzleVelocity | Parameter::BallisticCoefficientScale => libm::fabs(t),
                Parameter::DragCorrection { .. } => libm::fabs(1.0 + t),
            })
            .collect()
    }

    /// Model predictions for every observation, SI units, in order.
    fn predict(&self, theta: &[f64]) -> Result<Vec<f64>, Error> {
        let mut velocity = None;
        let mut scale = 1.0;
        let mut corrections = Vec::new();
        for (p, &t) in self.parameters.iter().zip(theta) {
            match p {
                Parameter::MuzzleVelocity => velocity = Some(t),
                Parameter::BallisticCoefficientScale => scale = t,
                Parameter::DragCorrection { mach } => corrections.push((*mach, t)),
            }
        }
        let mut predictions = Vec::with_capacity(self.observed.len());
        for (c, prepared) in self.prepared.iter().enumerate() {
            let shot = prepared.configuration.shot;
            let mut variation = Variation::nominal(shot);
            if let Some(v) = velocity {
                let mv = if c == 0 {
                    v
                } else {
                    shot.muzzle_velocity().meters_per_second() + (v - self.reference_velocity)
                };
                variation.muzzle_velocity = Velocity::from_meters_per_second(mv);
            }
            variation.ballistic_coefficient_scale = scale;
            variation.drag_corrections.clone_from(&corrections);
            variation.integrator = Some(self.truing.integrator);
            let table = shot.varied(&variation)?.trajectory(&prepared.distances)?;
            for (o, &i) in prepared
                .configuration
                .observations
                .iter()
                .zip(&prepared.index)
            {
                let point = table.get(i).ok_or(Error::InvalidParameter {
                    parameter: "observation distance",
                    value: o.distance.meters(),
                    expected: "a distance reached by the trajectory",
                })?;
                predictions.push(o.measurement.predicted(point));
            }
        }
        Ok(predictions)
    }

    /// Weighted residuals and χ².
    fn residuals(&self, predictions: &[f64]) -> (Vec<f64>, f64) {
        let r: Vec<f64> = self
            .observed
            .iter()
            .zip(predictions)
            .zip(&self.sigma)
            .map(|((y, f), s)| (y - f) / s)
            .collect();
        let chi2 = dot(&r, &r);
        (r, chi2)
    }

    /// The weighted Jacobian by central differences with relative step
    /// `step`, by columns.
    fn jacobian(&self, theta: &[f64], step: f64) -> Result<Vec<Vec<f64>>, Error> {
        let scales = self.scales(theta);
        let mut columns = Vec::with_capacity(theta.len());
        for (j, &s) in scales.iter().enumerate() {
            let h = step * s;
            let mut plus = theta.to_vec();
            let mut minus = theta.to_vec();
            let (Some(tp), Some(tm), Some(&t)) = (plus.get_mut(j), minus.get_mut(j), theta.get(j))
            else {
                continue;
            };
            *tp = t + h;
            *tm = t - h;
            let width = *tp - *tm;
            let fp = self.predict(&plus)?;
            let fm = self.predict(&minus)?;
            columns.push(
                fp.iter()
                    .zip(&fm)
                    .zip(&self.sigma)
                    .map(|((a, b), sigma)| (a - b) / width / sigma)
                    .collect(),
            );
        }
        Ok(columns)
    }

    /// Checks identifiability and decomposes the column-scaled Jacobian.
    fn linearize(&self, columns: Vec<Vec<f64>>) -> Result<Linearization, Error> {
        let mut norms = Vec::with_capacity(columns.len());
        let mut scaled = Vec::with_capacity(columns.len());
        for (j, column) in columns.into_iter().enumerate() {
            let norm = libm::sqrt(dot(&column, &column));
            if !(norm.is_finite() && norm > 0.0) {
                return Err(Error::ParametersNotIdentifiable {
                    parameter: self
                        .parameters
                        .get(j)
                        .map_or("fitted parameter", Parameter::name),
                    index: j,
                    reason: "it has no effect on any observation at the current estimate (for a \
                             drag correction, the flight never reaches the Mach numbers on either \
                             side of its knot)",
                });
            }
            norms.push(norm);
            scaled.push(column.iter().map(|x| x / norm).collect());
        }
        let svd = SingularValueDecomposition::new(scaled)?;
        if svd.condition_number() > CONDITION_LIMIT {
            let weakest = svd.right.get(svd.smallest()).cloned().unwrap_or_default();
            let mut index = 0;
            let mut largest = -1.0;
            for (j, &v) in weakest.iter().enumerate() {
                if libm::fabs(v) > largest {
                    largest = libm::fabs(v);
                    index = j;
                }
            }
            return Err(Error::ParametersNotIdentifiable {
                parameter: self
                    .parameters
                    .get(index)
                    .map_or("fitted parameter", Parameter::name),
                index,
                reason: "the observations cannot separate its effect from that of the other \
                         fitted parameters (the condition number of the column-scaled Jacobian \
                         exceeds 1e6)",
            });
        }
        Ok(Linearization { norms, svd })
    }

    /// The standard errors √(diag (JᵀJ)⁻¹) = √(diag D⁻¹ V Σ⁻² Vᵀ D⁻¹) with the
    /// given observation uncertainties.
    fn standard_errors(linearization: &Linearization) -> Vec<f64> {
        let svd = &linearization.svd;
        linearization
            .norms
            .iter()
            .enumerate()
            .map(|(i, d)| {
                let sum: f64 = svd
                    .right
                    .iter()
                    .zip(&svd.values)
                    .map(|(v, sigma)| {
                        let vi = v.get(i).copied().unwrap_or(0.0);
                        vi * vi / (sigma * sigma)
                    })
                    .sum();
                libm::sqrt(sum) / d
            })
            .collect()
    }

    /// The damped step Δ for damping λ.
    fn step(linearization: &Linearization, residuals: &[f64], damping: f64) -> Vec<f64> {
        let p = linearization.norms.len();
        let mut z = vec![0.0; p];
        let svd = &linearization.svd;
        for ((b, v), &sigma) in svd.scaled_left.iter().zip(&svd.right).zip(&svd.values) {
            let denominator = sigma * sigma + damping;
            if denominator > 0.0 {
                let coefficient = dot(b, residuals) / denominator;
                for (zi, vi) in z.iter_mut().zip(v) {
                    *zi += coefficient * vi;
                }
            }
        }
        z.iter()
            .zip(&linearization.norms)
            .map(|(zi, d)| zi / d)
            .collect()
    }

    fn solve(&self) -> Result<TruingResult, Error> {
        let mut theta = self.start();
        let (mut residuals, mut chi2) = self.residuals(&self.predict(&theta)?);
        let mut damping = INITIAL_DAMPING;
        let mut iterations = 0;
        let mut converged = false;
        while iterations < self.truing.max_iterations {
            iterations += 1;
            let linearization = self.linearize(self.jacobian(&theta, DIFFERENCE_STEP)?)?;
            let scales = self.scales(&theta);
            // Convergence: the undamped Gauss–Newton step is negligible. It
            // is then taken (if it does not raise χ²) as the last step.
            let gauss_newton = Self::step(&linearization, &residuals, 0.0);
            // Under RelativeOnly the σ are relative weights of arbitrary
            // scale: the standard errors are those scaled by the current
            // s = √(χ²/(n − p)) (zero for an exact fit, when the 10⁻¹⁰ s_j
            // bound applies alone).
            let scale = match self.truing.uncertainty {
                ObservationUncertainty::RelativeOnly => {
                    let dof = self.observed.len().saturating_sub(theta.len()).max(1);
                    libm::sqrt(chi2 / dof as f64)
                }
                _ => 1.0,
            };
            let errors: Vec<f64> = Self::standard_errors(&linearization)
                .iter()
                .map(|e| e * scale)
                .collect();
            if gauss_newton
                .iter()
                .zip(&scales)
                .zip(&errors)
                .all(|((d, s), e)| {
                    libm::fabs(*d) <= libm::fmax(STEP_TOLERANCE * s, STATISTICAL_TOLERANCE * e)
                })
            {
                let trial: Vec<f64> = theta
                    .iter()
                    .zip(&gauss_newton)
                    .map(|(t, d)| t + d)
                    .collect();
                if let Ok((trial_residuals, trial_chi2)) =
                    self.predict(&trial).map(|f| self.residuals(&f))
                {
                    if trial_chi2 <= chi2 {
                        theta = trial;
                        residuals = trial_residuals;
                        chi2 = trial_chi2;
                    }
                }
                converged = true;
                break;
            }
            let mut accepted = false;
            let mut last_error = None;
            for _ in 0..DAMPING_INCREASES {
                let delta = Self::step(&linearization, &residuals, damping);
                let trial: Vec<f64> = theta.iter().zip(&delta).map(|(t, d)| t + d).collect();
                match self.predict(&trial).map(|f| self.residuals(&f)) {
                    Ok((trial_residuals, trial_chi2)) if trial_chi2 <= chi2 => {
                        theta = trial;
                        residuals = trial_residuals;
                        chi2 = trial_chi2;
                        damping /= 10.0;
                        accepted = true;
                        break;
                    }
                    Ok(_) => damping *= 10.0,
                    Err(e) => {
                        // A model evaluated outside its domain is the trial
                        // step's fault: shorten it. Other errors are kept to
                        // be reported if no step succeeds.
                        if !is_domain_error(&e) {
                            last_error = Some(e);
                        }
                        damping *= 10.0;
                    }
                }
            }
            if !accepted {
                if let Some(e) = last_error {
                    return Err(e);
                }
                return Err(Error::FitNotConverged {
                    iterations,
                    chi_squared: chi2,
                });
            }
        }
        if !converged {
            return Err(Error::FitNotConverged {
                iterations,
                chi_squared: chi2,
            });
        }
        self.report(&theta, &residuals, chi2, iterations)
    }

    fn report(
        &self,
        theta: &[f64],
        residuals: &[f64],
        chi2: f64,
        iterations: usize,
    ) -> Result<TruingResult, Error> {
        if self.truing.uncertainty == ObservationUncertainty::RelativeOnly && chi2 <= 0.0 {
            return Err(Error::InvalidParameter {
                parameter: "estimated uncertainty scale",
                value: 0.0,
                expected: "a positive scale: with relative uncertainties only, the \
                           residuals must not all be zero (use known uncertainties for \
                           exact data)",
            });
        }
        let linearization = self.linearize(self.jacobian(theta, DIFFERENCE_STEP)?)?;
        let p = theta.len();
        let n = self.observed.len();
        let dof = n - p;
        let (scale2, quantile) = match self.truing.uncertainty {
            ObservationUncertainty::Known => (
                1.0,
                normal_quantile(0.5 + 0.5 * self.truing.confidence_level)?,
            ),
            ObservationUncertainty::RelativeOnly => (
                chi2 / dof as f64,
                student_t_quantile(0.5 + 0.5 * self.truing.confidence_level, dof as f64)?,
            ),
        };
        // (JᵀJ)⁻¹ = D⁻¹ V Σ⁻² Vᵀ D⁻¹.
        let mut covariance = vec![vec![0.0; p]; p];
        let svd = &linearization.svd;
        for (v, &sigma) in svd.right.iter().zip(&svd.values) {
            let w = scale2 / (sigma * sigma);
            for (i, row) in covariance.iter_mut().enumerate() {
                let vi = v.get(i).copied().unwrap_or(0.0);
                for (j, c) in row.iter_mut().enumerate() {
                    *c += w * vi * v.get(j).copied().unwrap_or(0.0);
                }
            }
        }
        for (i, row) in covariance.iter_mut().enumerate() {
            let di = linearization.norms.get(i).copied().unwrap_or(1.0);
            for (j, c) in row.iter_mut().enumerate() {
                *c /= di * linearization.norms.get(j).copied().unwrap_or(1.0);
            }
        }
        let standard_errors: Vec<f64> = (0..p)
            .map(|i| {
                libm::sqrt(
                    covariance
                        .get(i)
                        .and_then(|r| r.get(i))
                        .copied()
                        .unwrap_or(0.0),
                )
            })
            .collect();
        let correlation = covariance
            .iter()
            .enumerate()
            .map(|(i, row)| {
                row.iter()
                    .enumerate()
                    .map(|(j, c)| {
                        let si = standard_errors.get(i).copied().unwrap_or(1.0);
                        let sj = standard_errors.get(j).copied().unwrap_or(1.0);
                        c / (si * sj)
                    })
                    .collect()
            })
            .collect();
        let values = theta
            .iter()
            .zip(&standard_errors)
            .map(|(&value, &se)| Estimate {
                value,
                standard_error: se,
                lower: value - quantile * se,
                upper: value + quantile * se,
            })
            .collect();
        let mut by_configuration = Vec::with_capacity(self.prepared.len());
        let mut rest = residuals;
        for prepared in &self.prepared {
            let (head, tail) = rest
                .split_at_checked(prepared.configuration.observations.len())
                .unwrap_or((rest, &[]));
            by_configuration.push(head.to_vec());
            rest = tail;
        }
        Ok(TruingResult {
            parameters: self.parameters.to_vec(),
            values,
            correlation,
            chi_squared: chi2,
            degrees_of_freedom: dof,
            uncertainty_scale: libm::sqrt(scale2),
            confidence_level: self.truing.confidence_level,
            condition_number: svd.condition_number(),
            residuals: by_configuration,
            iterations,
        })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use crate::atmosphere::StandardAtmosphere;
    use crate::drag::DragTable;
    use crate::trajectory::Projectile;
    use crate::units::{Angle, ArealDensity};

    /// The numerical derivatives do not depend on the difference step:
    /// steps of 10⁻⁵ and 10⁻⁴ relative give the same Jacobian to well
    /// within the truncation error of the larger step, (10⁻⁴)² relative,
    /// plus the integration noise of the tight integrator, of order
    /// 10⁻¹²/10⁻⁵ relative.
    #[test]
    fn jacobian_does_not_depend_on_the_difference_step() {
        let drag = DragTable::new(&[(0.0, 0.2), (1.0, 0.4), (2.0, 0.3), (3.0, 0.27)]).unwrap();
        let projectile = Projectile::new(
            drag,
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(320.0))
                .unwrap(),
        );
        let shot = Shot::new(
            projectile,
            StandardAtmosphere::new(),
            Velocity::from_meters_per_second(820.0),
        )
        .with_elevation(Angle::from_milliradians(3.0));
        let observations = [
            Observation::height(
                Length::from_meters(100.0),
                Length::from_meters(0.0),
                Length::from_meters(0.01),
            ),
            Observation::windage(
                Length::from_meters(200.0),
                Length::from_meters(0.0),
                Length::from_meters(0.01),
            ),
            Observation::velocity(
                Length::from_meters(0.0),
                Velocity::from_meters_per_second(820.0),
                Velocity::from_meters_per_second(1.0),
            ),
            Observation::height(
                Length::from_meters(300.0),
                Length::from_meters(0.0),
                Length::from_meters(0.01),
            ),
            Observation::velocity(
                Length::from_meters(500.0),
                Velocity::from_meters_per_second(600.0),
                Velocity::from_meters_per_second(1.0),
            ),
            Observation::time_of_flight(
                Length::from_meters(600.0),
                Time::from_seconds(1.0),
                Time::from_seconds(0.001),
            ),
        ];
        let truing = Truing::new()
            .with_muzzle_velocity(true)
            .with_ballistic_coefficient_scale(true)
            .with_drag_correction(&[0.5, 1.5, 3.0]);
        let parameters = truing.parameters();
        let configurations = [Configuration::new(&shot, &observations)];
        let problem = Problem::new(&truing, &parameters, &configurations).unwrap();
        let theta = problem.start();
        // With relative uncertainties only, residuals that are all zero
        // give a zero scale estimate: refused instead of NaN correlations.
        let relative = truing
            .clone()
            .with_observation_uncertainty(ObservationUncertainty::RelativeOnly);
        let exact = Problem::new(&relative, &parameters, &configurations).unwrap();
        let zeros = vec![0.0; observations.len()];
        assert!(matches!(
            exact.report(&theta[..], &zeros, 0.0, 1),
            Err(Error::InvalidParameter { .. })
        ));
        let fine = problem.jacobian(&theta, 1e-5).unwrap();
        let coarse = problem.jacobian(&theta, 1e-4).unwrap();
        for (a, b) in fine.iter().zip(&coarse) {
            let norm = dot(a, a).sqrt();
            for (x, y) in a.iter().zip(b) {
                assert!(
                    (x - y).abs() <= 1e-6 * norm,
                    "derivative {x} with step 1e-5, {y} with 1e-4"
                );
            }
        }
    }
}
