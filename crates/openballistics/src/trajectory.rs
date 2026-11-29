// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Point-mass trajectories.
//!
//! # Model
//!
//! The projectile is a point mass acted on by aerodynamic drag and gravity,
//! moving through air that may itself be moving (wind). The equations of
//! motion are those of R. L. McCoy, *Modern Exterior Ballistics*, Ch. 8,
//! §8.2, equations (8.1)–(8.6):
//!
//! dV⃗/dt = −Ĉ (Ṽ) (V⃗ − W⃗) + g⃗,  Ṽ = |V⃗ − W⃗|,  Ĉ = ρ π C_D,ref(M) / (8 C)
//!
//! where V⃗ is the velocity relative to the ground, W⃗ the wind velocity, g⃗
//! gravity, ρ the air density at the projectile's altitude, M = Ṽ/a the Mach
//! number with a the local speed of sound, C_D,ref the drag coefficient of the
//! drag model and C the ballistic coefficient (McCoy (5.7), (6.5)). Density
//! and speed of sound are taken from the atmosphere model at every
//! evaluation, so they vary along the path. Nothing in these equations is
//! linearised or approximated; time is the independent variable, so any
//! elevation angle is allowed.
//!
//! # Frame
//!
//! Right-handed, earth-fixed, origin at the muzzle: x downrange (horizontal,
//! along the azimuth of fire), y up, z to the right looking downrange.
//! Gravity acts along −y with constant magnitude. This is the flat-earth
//! frame of McCoy's point-mass model: the curvature of the earth, the change
//! in the direction of gravity along the path and the rotation of the earth
//! are not included in this model.
//!
//! # Shot geometry
//!
//! The line of sight is a straight line from the sight toward the target at
//! the angle A above the horizontal (McCoy's angle of site, Ch. 3, §3.4;
//! positive uphill), in the vertical x–y plane. Its unit vectors are
//! ℓ = (cos A, sin A, 0) along it, u = (−sin A, cos A, 0) normal to it and
//! upward, and r = (0, 0, 1) to the right. The cant κ rotates the rifle about
//! the line of sight (positive: top of the rifle to the right), giving the
//! rifle's "up" u' = cos κ u + sin κ r and "right" r' = cos κ r − sin κ u.
//! The sight sits at S = H u' + L r' from the muzzle (sight height H, lateral
//! offset L). The bore points along
//! b = cos θv cos θh ℓ + sin θv u' + cos θv sin θh r' for the elevation θv
//! and windage angle θh, and the projectile leaves the muzzle with velocity
//! V0 b. These relations are exact vector geometry; nothing is linearised.
//!
//! Outputs relative to the line of sight use d = P − S for the projectile
//! position P: range ρ = d·ℓ, height above the line of sight d·u, windage
//! d·r. Requested ranges are distances ρ along the line of sight, and the
//! integration is always carried out in the earth frame with true gravity
//! and the atmosphere at the true altitude; there is no inclined-fire
//! approximation such as the rifleman's rule. With a level line of sight,
//! no cant and no lateral offset, ρ is the horizontal range and the height
//! above the line of sight is y − H.
//!
//! # Wind
//!
//! The wind may vary with horizontal range and height ([`WindModel`]). At
//! every evaluation of the equations of motion the wind is taken at the
//! projectile's position. Where a wind model is discontinuous in range (for
//! example [`RangeSegmentedWind`]) the discontinuity is landed on exactly
//! like an output range, so no step straddles it.
//!
//! # Numerical method
//!
//! The classical fourth-order Runge–Kutta method (McCoy (9.35)), either with
//! a fixed time step or, by default, with adaptive step-size control by step
//! doubling: each step of size h is compared with two steps of h/2, the
//! difference divided by 15 estimates the local error of the two-half-step
//! result (which is the result kept), and the step is accepted only when
//! that estimate is within the tolerance in every component. Requested
//! ranges, ballistic-coefficient band boundaries and wind discontinuities
//! are landed on exactly:
//! the step that crosses one is repeated with a length found by root
//! finding, never by interpolating between steps.

use alloc::vec::Vec;
use core::f64::consts::PI;

use crate::atmosphere::{Air, Atmosphere};
use crate::drag::DragModel;
use crate::error::Error;
use crate::units::{Acceleration, Angle, ArealDensity, Energy, Length, Mass, Time, Velocity};

mod aim;
mod muzzle_velocity;
mod wind;

pub use aim::{Lead, ZeroOffset, ZeroSolution};
pub use muzzle_velocity::MuzzleVelocity;
pub use wind::{HeightProfileWind, RangeSegmentedWind, Wind, WindModel, WindRate};

/// A ballistic coefficient, optionally varying with speed.
///
/// The ballistic coefficient C = m / (i d²) is the projectile's mass
/// divided by its form factor and the square of its diameter, relative to
/// the drag model it is used with (McCoy, Ch. 6, (6.43); the form factor i
/// is defined by (6.44)). It has the
/// dimension of an areal density; published values are usually in lb/in².
///
/// With bands, each band applies from its lower speed bound up to the next
/// band's bound. The speed compared against the bounds is the projectile's
/// speed relative to the air.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(
        try_from = "BallisticCoefficientData",
        into = "BallisticCoefficientData"
    )
)]
pub struct BallisticCoefficient {
    /// (lower speed bound, value), sorted by bound, first bound zero.
    bands: Vec<(Velocity, ArealDensity)>,
}

impl BallisticCoefficient {
    /// A single ballistic coefficient used at every speed.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the value is finite and
    /// positive.
    pub fn new(value: ArealDensity) -> Result<Self, Error> {
        check_bc(value)?;
        Ok(Self {
            bands: alloc::vec![(Velocity::from_meters_per_second(0.0), value)],
        })
    }

    /// Ballistic coefficients that change with speed.
    ///
    /// `bands` lists `(lower speed bound, value)` pairs. The bounds must be
    /// finite and strictly increasing and the first must be zero, so that
    /// every speed is covered.
    ///
    /// Each band's value should be chosen so that crossing a bound does not
    /// reverse the trend of the speed (for example, a slower band with a
    /// much larger ballistic coefficient near a speed minimum). If it does,
    /// the airspeed would be held on the bound, which this library does not
    /// model, and [`Shot::trajectory`] returns
    /// [`Error::BandBoundaryReversal`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the list is empty, the first
    /// bound is not zero, the bounds are not strictly increasing and finite,
    /// or any value is not finite and positive.
    pub fn banded(bands: &[(Velocity, ArealDensity)]) -> Result<Self, Error> {
        let Some(&(first, _)) = bands.first() else {
            return Err(Error::InvalidParameter {
                parameter: "ballistic coefficient bands",
                value: 0.0,
                expected: "at least one band",
            });
        };
        if first.meters_per_second() != 0.0 {
            return Err(Error::InvalidParameter {
                parameter: "lowest band bound",
                value: first.meters_per_second(),
                expected: "zero, so that every speed is covered (m/s)",
            });
        }
        for &(bound, value) in bands {
            check_bc(value)?;
            if !bound.is_finite() {
                return Err(Error::InvalidParameter {
                    parameter: "band bound",
                    value: bound.meters_per_second(),
                    expected: "a finite speed in m/s",
                });
            }
        }
        for pair in bands.windows(2) {
            if let [(a, _), (b, _)] = pair {
                if b <= a {
                    return Err(Error::InvalidParameter {
                        parameter: "band bound",
                        value: b.meters_per_second(),
                        expected: "bounds in strictly increasing order (m/s)",
                    });
                }
            }
        }
        Ok(Self {
            bands: bands.to_vec(),
        })
    }

    /// Index of the band that contains `airspeed`.
    fn band_of(&self, airspeed: f64) -> usize {
        self.bands
            .partition_point(|(bound, _)| bound.meters_per_second() <= airspeed)
            .saturating_sub(1)
    }

    fn is_banded(&self) -> bool {
        self.bands.len() > 1
    }

    fn value(&self, band: usize) -> Result<f64, Error> {
        self.bands
            .get(band)
            .map(|(_, c)| c.kilograms_per_square_meter())
            .ok_or(Error::InvalidParameter {
                parameter: "ballistic coefficient band",
                value: band as f64,
                expected: "an existing band",
            })
    }

    fn lower_bound(&self, band: usize) -> Result<f64, Error> {
        self.bands
            .get(band)
            .map(|(bound, _)| bound.meters_per_second())
            .ok_or(Error::InvalidParameter {
                parameter: "ballistic coefficient band",
                value: band as f64,
                expected: "an existing band",
            })
    }
}

/// Serialized form of a [`BallisticCoefficient`]; validated on
/// deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct BallisticCoefficientData {
    bands: Vec<(Velocity, ArealDensity)>,
}

#[cfg(feature = "serde")]
impl TryFrom<BallisticCoefficientData> for BallisticCoefficient {
    type Error = Error;
    fn try_from(data: BallisticCoefficientData) -> Result<Self, Error> {
        Self::banded(&data.bands)
    }
}

#[cfg(feature = "serde")]
impl From<BallisticCoefficient> for BallisticCoefficientData {
    fn from(value: BallisticCoefficient) -> Self {
        Self { bands: value.bands }
    }
}

fn check_bc(value: ArealDensity) -> Result<(), Error> {
    if value.is_finite() && value.kilograms_per_square_meter() > 0.0 {
        Ok(())
    } else {
        Err(Error::InvalidParameter {
            parameter: "ballistic coefficient",
            value: value.kilograms_per_square_meter(),
            expected: "a finite, positive areal density (kg/m²)",
        })
    }
}

/// A projectile for the point-mass model: a drag model and a ballistic
/// coefficient referenced to it, and optionally its mass.
#[derive(Debug, Clone, PartialEq)]
pub struct Projectile<D> {
    drag: D,
    ballistic_coefficient: BallisticCoefficient,
    mass: Option<Mass>,
}

impl<D: DragModel> Projectile<D> {
    /// A projectile described by a drag model and a ballistic coefficient
    /// referenced to that model.
    #[must_use]
    pub fn new(drag: D, ballistic_coefficient: BallisticCoefficient) -> Self {
        Self {
            drag,
            ballistic_coefficient,
            mass: None,
        }
    }

    /// A projectile described by its mass, reference diameter and form
    /// factor relative to the drag model. The ballistic coefficient is
    /// C = m / (i d²) (McCoy, Ch. 6, (6.43) and (6.44)). Use a form factor of
    /// 1 when the drag model is the projectile's own measured drag curve.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the mass, diameter and form
    /// factor are finite and positive.
    pub fn from_mass_and_diameter(
        drag: D,
        mass: Mass,
        diameter: Length,
        form_factor: f64,
    ) -> Result<Self, Error> {
        check_positive("mass", mass.kilograms(), "a finite, positive mass (kg)")?;
        check_positive(
            "diameter",
            diameter.meters(),
            "a finite, positive diameter (m)",
        )?;
        check_positive("form factor", form_factor, "a finite, positive number")?;
        let c = mass.kilograms() / (form_factor * diameter.meters() * diameter.meters());
        Ok(Self {
            drag,
            ballistic_coefficient: BallisticCoefficient::new(
                ArealDensity::from_kilograms_per_square_meter(c),
            )?,
            mass: Some(mass),
        })
    }

    /// Sets the projectile mass, used only to report kinetic energy.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the mass is finite and
    /// positive.
    pub fn with_mass(mut self, mass: Mass) -> Result<Self, Error> {
        check_positive("mass", mass.kilograms(), "a finite, positive mass (kg)")?;
        self.mass = Some(mass);
        Ok(self)
    }

    /// The drag model.
    pub fn drag(&self) -> &D {
        &self.drag
    }

    /// The ballistic coefficient.
    pub fn ballistic_coefficient(&self) -> &BallisticCoefficient {
        &self.ballistic_coefficient
    }

    /// The mass, if known.
    pub fn mass(&self) -> Option<Mass> {
        self.mass
    }
}

fn check_positive(
    parameter: &'static str,
    value: f64,
    expected: &'static str,
) -> Result<(), Error> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(Error::InvalidParameter {
            parameter,
            value,
            expected,
        })
    }
}

/// Converts a ballistic coefficient from one drag reference to another at a
/// given Mach number.
///
/// Equal deceleration at Mach M requires C_D,from(M) / C_from =
/// C_D,to(M) / C_to (from Ĉ = ρ π C_D / (8 C), McCoy (6.5)), so
/// C_to = C_from · C_D,to(M) / C_D,from(M). The result is exact at that Mach
/// number only; ballistic coefficients referenced to different drag models
/// generally differ by a Mach-dependent ratio (McCoy, Ch. 8, §8.7, where
/// Figs. 8.12 and 8.13 show the G1 and G7 ballistic coefficients of one
/// bullet varying with Mach number).
///
/// # Errors
///
/// Returns an error if either drag model is not defined at `mach` or the
/// source model's drag coefficient there is zero.
pub fn convert_ballistic_coefficient(
    value: ArealDensity,
    from: &impl DragModel,
    to: &impl DragModel,
    mach: f64,
) -> Result<ArealDensity, Error> {
    check_bc(value)?;
    let cd_from = from.drag_coefficient(mach)?;
    let cd_to = to.drag_coefficient(mach)?;
    if cd_from <= 0.0 {
        return Err(Error::InvalidParameter {
            parameter: "source drag coefficient",
            value: cd_from,
            expected: "a positive drag coefficient at the conversion Mach number",
        });
    }
    let converted = value * (cd_to / cd_from);
    check_bc(converted)?;
    Ok(converted)
}

/// The numerical integration method.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Integrator {
    /// Classical fourth-order Runge–Kutta with step-doubling error control
    /// (the default).
    ///
    /// A step is accepted when, for every state component, the estimated
    /// local error is at most `absolute + relative × max(|old|, |new|)`,
    /// where old and new are that component's values at the start and end
    /// of the step. A trial step that evaluates the drag model, atmosphere
    /// or wind outside its valid range at one of its stages is rejected and
    /// retried with a fifth of its length; the error is reported only if the
    /// step reaches the minimum length.
    AdaptiveRungeKutta4 {
        /// Relative tolerance (dimensionless). Default 1e-10.
        relative_tolerance: f64,
        /// Absolute tolerance for position components. Default 1e-9 m.
        position_tolerance: Length,
        /// Absolute tolerance for velocity components. Default 1e-9 m/s.
        velocity_tolerance: Velocity,
    },
    /// Classical fourth-order Runge–Kutta with a fixed time step and no
    /// error control; the caller is responsible for choosing a small enough
    /// step. The global error falls as the fourth power of the step when
    /// the right-hand side is smooth; a drag table interpolated with
    /// continuous slope only, or a ballistic-coefficient band change, lowers
    /// the order for steps that span a table point or band boundary.
    ///
    /// A model evaluated outside its valid range at any stage of a step is
    /// reported as an error: the step length is not changed.
    FixedRungeKutta4 {
        /// The time step.
        step: Time,
    },
}

impl Default for Integrator {
    fn default() -> Self {
        Self::AdaptiveRungeKutta4 {
            relative_tolerance: 1e-10,
            position_tolerance: Length::from_meters(1e-9),
            velocity_tolerance: Velocity::from_meters_per_second(1e-9),
        }
    }
}
/// One row of a trajectory table.
///
/// Distances and heights relative to the line of sight are measured in the
/// line-of-sight frame described in the [module documentation](self):
/// `range` along the line of sight, `height_above_line_of_sight` normal to
/// it in the vertical plane, `windage` horizontal and normal to it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct TrajectoryPoint {
    /// Distance along the line of sight: the component of the vector from
    /// the sight to the projectile along the line of sight. With a level
    /// line of sight this is the horizontal distance downrange.
    pub range: Length,
    /// Horizontal distance from the muzzle along the azimuth of fire.
    pub horizontal_range: Length,
    /// Time of flight.
    pub time: Time,
    /// Height above the muzzle (vertical).
    pub height: Length,
    /// Height above the line of sight, measured normal to it in the vertical
    /// plane that contains it (positive upward). With a level line of sight
    /// this is the height above a horizontal line through the sight.
    pub height_above_line_of_sight: Length,
    /// Horizontal deflection from the line of sight; positive to the right
    /// looking downrange.
    pub windage: Length,
    /// Speed relative to the ground.
    pub velocity: Velocity,
    /// Speed relative to the air.
    pub airspeed: Velocity,
    /// Mach number (airspeed divided by the local speed of sound).
    pub mach: f64,
    /// Kinetic energy relative to the ground, if the projectile mass is
    /// known.
    pub energy: Option<Energy>,
}

/// A shot: a projectile fired at a muzzle velocity, with a given sight and
/// bore geometry, into an atmosphere and a wind.
///
/// Build it with [`Shot::new`] and the `with_*` methods, then compute a
/// trajectory table with [`Shot::trajectory`], solve for the bore angles
/// that hit a point with [`Shot::zero`], find where the path crosses the
/// line of sight with [`Shot::zero_ranges`], or find the lead on a moving
/// target with [`Shot::lead`].
///
/// The wind is any [`WindModel`]; it is a constant [`Wind`] unless set with
/// [`Shot::with_wind`].
#[derive(Debug, Clone, PartialEq)]
pub struct Shot<D, A, W = Wind> {
    projectile: Projectile<D>,
    atmosphere: A,
    muzzle_velocity: Velocity,
    elevation: Angle,
    windage: Angle,
    line_of_sight_angle: Angle,
    cant: Angle,
    sight_height: Length,
    lateral_sight_offset: Length,
    muzzle_altitude: Length,
    wind: W,
    gravity: Acceleration,
    integrator: Integrator,
    max_steps: u64,
}

impl<D: DragModel, A: Atmosphere> Shot<D, A, Wind> {
    /// A shot fired from sea level along a level line of sight, with the
    /// bore parallel to it, no cant, zero sight height and offset, no wind,
    /// standard gravity g_n = 9.806 65 m/s² and the default integrator.
    #[must_use]
    pub fn new(projectile: Projectile<D>, atmosphere: A, muzzle_velocity: Velocity) -> Self {
        Self {
            projectile,
            atmosphere,
            muzzle_velocity,
            elevation: Angle::from_radians(0.0),
            windage: Angle::from_radians(0.0),
            line_of_sight_angle: Angle::from_radians(0.0),
            cant: Angle::from_radians(0.0),
            sight_height: Length::from_meters(0.0),
            lateral_sight_offset: Length::from_meters(0.0),
            muzzle_altitude: Length::from_meters(0.0),
            wind: Wind::default(),
            gravity: Acceleration::STANDARD_GRAVITY,
            integrator: Integrator::default(),
            max_steps: 10_000_000,
        }
    }
}

impl<D: DragModel, A: Atmosphere, W: WindModel> Shot<D, A, W> {
    /// Sets the elevation of the bore relative to the line of sight,
    /// measured in the rifle's own frame toward the top of the rifle (the
    /// direction of the sight). Valid range strictly between −90° and +90°.
    /// With a level line of sight and no cant this is the elevation of the
    /// bore above the horizontal.
    #[must_use]
    pub fn with_elevation(mut self, elevation: Angle) -> Self {
        self.elevation = elevation;
        self
    }

    /// Sets the windage angle of the bore relative to the line of sight,
    /// measured in the rifle's own frame toward the rifle's right (default
    /// zero). Valid range strictly between −90° and +90°.
    #[must_use]
    pub fn with_windage(mut self, windage: Angle) -> Self {
        self.windage = windage;
        self
    }

    /// Sets the angle of the line of sight above the horizontal (McCoy's
    /// angle of site A, Ch. 3, §3.4; positive uphill). Valid range strictly
    /// between −90° and +90°. The trajectory is still integrated in the earth
    /// frame with true gravity and the atmosphere at the true altitude; no
    /// inclined-fire approximation is made.
    #[must_use]
    pub fn with_line_of_sight_angle(mut self, angle: Angle) -> Self {
        self.line_of_sight_angle = angle;
        self
    }

    /// Sets the cant: the rotation of the rifle about the line of sight,
    /// positive when the top of the rifle turns to the right as seen by the
    /// shooter. The sight offsets and the bore angles turn with the rifle.
    #[must_use]
    pub fn with_cant(mut self, cant: Angle) -> Self {
        self.cant = cant;
        self
    }

    /// Sets the height of the sight above the bore axis at the muzzle,
    /// measured toward the top of the rifle.
    #[must_use]
    pub fn with_sight_height(mut self, sight_height: Length) -> Self {
        self.sight_height = sight_height;
        self
    }

    /// Sets the lateral offset of the sight from the bore axis at the
    /// muzzle, positive when the sight is to the right of the bore (in the
    /// rifle's own frame).
    #[must_use]
    pub fn with_lateral_sight_offset(mut self, offset: Length) -> Self {
        self.lateral_sight_offset = offset;
        self
    }

    /// Sets the altitude of the muzzle above mean sea level (default zero).
    /// The atmosphere is evaluated at this altitude plus the projectile's
    /// height above the muzzle. With a site-anchored atmosphere such as
    /// [`ArmyStandardMetro::at_site`](crate::atmosphere::ArmyStandardMetro::at_site),
    /// set this to the site altitude.
    #[must_use]
    pub fn with_muzzle_altitude(mut self, altitude: Length) -> Self {
        self.muzzle_altitude = altitude;
        self
    }

    /// Sets the wind: a constant [`Wind`] or any other [`WindModel`], such
    /// as [`RangeSegmentedWind`] or [`HeightProfileWind`].
    #[must_use]
    pub fn with_wind<V: WindModel>(self, wind: V) -> Shot<D, A, V> {
        Shot {
            projectile: self.projectile,
            atmosphere: self.atmosphere,
            muzzle_velocity: self.muzzle_velocity,
            elevation: self.elevation,
            windage: self.windage,
            line_of_sight_angle: self.line_of_sight_angle,
            cant: self.cant,
            sight_height: self.sight_height,
            lateral_sight_offset: self.lateral_sight_offset,
            muzzle_altitude: self.muzzle_altitude,
            wind,
            gravity: self.gravity,
            integrator: self.integrator,
            max_steps: self.max_steps,
        }
    }

    /// Sets the magnitude of the acceleration of gravity (constant along
    /// the path in this model).
    #[must_use]
    pub fn with_gravity(mut self, gravity: Acceleration) -> Self {
        self.gravity = gravity;
        self
    }

    /// Sets the integration method and its tolerances.
    #[must_use]
    pub fn with_integrator(mut self, integrator: Integrator) -> Self {
        self.integrator = integrator;
        self
    }

    /// Sets the maximum number of integration steps (default ten million).
    #[must_use]
    pub fn with_max_steps(mut self, max_steps: u64) -> Self {
        self.max_steps = max_steps;
        self
    }

    /// The projectile.
    pub fn projectile(&self) -> &Projectile<D> {
        &self.projectile
    }

    /// The elevation of the bore relative to the line of sight.
    pub fn elevation(&self) -> Angle {
        self.elevation
    }

    /// The windage angle of the bore relative to the line of sight.
    pub fn windage(&self) -> Angle {
        self.windage
    }

    /// The wind model.
    pub fn wind(&self) -> &W {
        &self.wind
    }

    /// Computes the trajectory and reports it at the given distances along
    /// the line of sight.
    ///
    /// There is no ground in this model: a range that the projectile can
    /// never reach (for example in an atmosphere that does not end, after it
    /// has fallen far below the muzzle) ends with
    /// [`Error::TooManySteps`] or [`Error::NotMovingDownrange`].
    ///
    /// The ranges must be finite, not negative, and strictly increasing. A
    /// range of zero reports the muzzle.
    ///
    /// # Errors
    ///
    /// Returns an error if an input is invalid, if the drag model, the
    /// atmosphere or the wind model is evaluated outside its valid range, if
    /// the projectile stops moving along the line of sight before the last
    /// range, or if the integrator cannot meet its tolerance.
    pub fn trajectory(&self, ranges: &[Length]) -> Result<Vec<TrajectoryPoint>, Error> {
        self.trajectory_with(ranges, self.elevation, self.windage)
    }

    /// The trajectory with the bore angles replaced by `elevation` and
    /// `windage`.
    fn trajectory_with(
        &self,
        ranges: &[Length],
        elevation: Angle,
        windage: Angle,
    ) -> Result<Vec<TrajectoryPoint>, Error> {
        self.validate(ranges, elevation, windage)?;
        let mut solver = Solver::new(self, elevation, windage);
        solver.run(ranges)
    }

    fn validate(&self, ranges: &[Length], elevation: Angle, windage: Angle) -> Result<(), Error> {
        check_positive(
            "muzzle velocity",
            self.muzzle_velocity.meters_per_second(),
            "a finite, positive speed (m/s)",
        )?;
        for (name, angle) in [
            ("elevation", elevation),
            ("windage angle", windage),
            ("line-of-sight angle", self.line_of_sight_angle),
        ] {
            let a = angle.radians();
            if !(a.is_finite() && a > -PI / 2.0 && a < PI / 2.0) {
                return Err(Error::InvalidParameter {
                    parameter: name,
                    value: a,
                    expected: "an angle strictly between −90° and +90°, in radians",
                });
            }
        }
        for (name, v) in [
            ("cant", self.cant.radians()),
            ("sight height", self.sight_height.meters()),
            ("lateral sight offset", self.lateral_sight_offset.meters()),
            ("muzzle altitude", self.muzzle_altitude.meters()),
        ] {
            if !v.is_finite() {
                return Err(Error::InvalidParameter {
                    parameter: name,
                    value: v,
                    expected: "a finite value",
                });
            }
        }
        let w = self
            .wind
            .wind_at(Length::from_meters(0.0), Length::from_meters(0.0))?;
        for (name, v) in [
            ("wind (downrange)", w.downrange.meters_per_second()),
            ("wind (vertical)", w.vertical.meters_per_second()),
            ("wind (crossrange)", w.crossrange.meters_per_second()),
        ] {
            if !v.is_finite() {
                return Err(Error::InvalidParameter {
                    parameter: name,
                    value: v,
                    expected: "a finite value",
                });
            }
        }
        let g = self.gravity.meters_per_second_squared();
        if !(g.is_finite() && g >= 0.0) {
            return Err(Error::InvalidParameter {
                parameter: "gravity",
                value: g,
                expected: "a finite, non-negative acceleration (m/s²)",
            });
        }
        match self.integrator {
            Integrator::AdaptiveRungeKutta4 {
                relative_tolerance,
                position_tolerance,
                velocity_tolerance,
            } => {
                check_positive(
                    "relative tolerance",
                    relative_tolerance,
                    "a finite, positive number",
                )?;
                check_positive(
                    "position tolerance",
                    position_tolerance.meters(),
                    "a finite, positive length (m)",
                )?;
                check_positive(
                    "velocity tolerance",
                    velocity_tolerance.meters_per_second(),
                    "a finite, positive speed (m/s)",
                )?;
            }
            Integrator::FixedRungeKutta4 { step } => {
                check_positive("time step", step.seconds(), "a finite, positive time (s)")?;
            }
        }
        let mut previous: Option<f64> = None;
        for r in ranges {
            let x = r.meters();
            if !(x.is_finite() && x >= 0.0) {
                return Err(Error::InvalidParameter {
                    parameter: "range",
                    value: x,
                    expected: "a finite, non-negative distance (m)",
                });
            }
            if let Some(p) = previous {
                if x <= p {
                    return Err(Error::InvalidParameter {
                        parameter: "range",
                        value: x,
                        expected: "ranges in strictly increasing order (m)",
                    });
                }
            }
            previous = Some(x);
        }
        Ok(())
    }
}

/// The line-of-sight frame and the sight position, in earth-frame
/// components (x, y, z).
#[derive(Debug, Clone, Copy)]
struct Frame {
    /// ℓ = (cos A, sin A, 0): along the line of sight.
    along: [f64; 3],
    /// u = (−sin A, cos A, 0): normal to the line of sight, in the vertical
    /// plane, upward.
    up: [f64; 3],
    /// r = (0, 0, 1): horizontal, to the right.
    right: [f64; 3],
    /// S = H u' + L r': the sight relative to the muzzle.
    sight: [f64; 3],
}

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl Frame {
    /// The vector from the sight to the projectile.
    fn sight_to(&self, s: &State) -> [f64; 3] {
        [
            s.x - self.sight[0],
            s.y - self.sight[1],
            s.z - self.sight[2],
        ]
    }

    /// Distance along the line of sight, ρ = (P − S)·ℓ.
    fn range(&self, s: &State) -> f64 {
        dot(&self.sight_to(s), &self.along)
    }

    /// Velocity component along the line of sight, V·ℓ.
    fn closing_speed(&self, s: &State) -> f64 {
        dot(&[s.vx, s.vy, s.vz], &self.along)
    }
}

/// Position and velocity, SI units.
#[derive(Debug, Clone, Copy, PartialEq)]
struct State {
    x: f64,
    y: f64,
    z: f64,
    vx: f64,
    vy: f64,
    vz: f64,
}

impl State {
    /// self + h · rate
    fn advanced(&self, rate: &State, h: f64) -> State {
        State {
            x: self.x + h * rate.x,
            y: self.y + h * rate.y,
            z: self.z + h * rate.z,
            vx: self.vx + h * rate.vx,
            vy: self.vy + h * rate.vy,
            vz: self.vz + h * rate.vz,
        }
    }

    fn components(&self) -> [f64; 6] {
        [self.x, self.y, self.z, self.vx, self.vy, self.vz]
    }
}

/// The piecewise-defined parts of the right-hand side that are held fixed
/// over a step: the ballistic-coefficient band and the interval of
/// horizontal range between two wind discontinuities.
#[derive(Debug, Clone, Copy)]
struct Regime {
    band: usize,
    /// Start of the current wind interval (−∞ before the first
    /// discontinuity).
    wind_from: f64,
    /// Next wind discontinuity (+∞ if none).
    wind_to: f64,
}

/// Whether an error says that a model was evaluated outside its domain (as
/// a trial step can do near the edge of that domain).
fn is_domain_error(e: &Error) -> bool {
    matches!(
        e,
        Error::MachOutOfRange { .. }
            | Error::AltitudeOutOfRange { .. }
            | Error::WindHeightOutOfRange { .. }
    )
}

/// The largest `f64` below `x` (x finite).
fn next_below(x: f64) -> f64 {
    if x > 0.0 {
        f64::from_bits(x.to_bits() - 1)
    } else if x < 0.0 {
        f64::from_bits(x.to_bits() + 1)
    } else {
        -f64::from_bits(1)
    }
}

struct Solver<'s, D, A, W> {
    shot: &'s Shot<D, A, W>,
    frame: Frame,
    /// Unit vector along the bore, b, in earth-frame components.
    bore: [f64; 3],
    steps: u64,
}

/// Which event ended a step early.
enum Event {
    Range(f64),
    Band { next_band: usize },
    Wind(f64),
}

impl<'s, D: DragModel, A: Atmosphere, W: WindModel> Solver<'s, D, A, W> {
    /// Sets up the frames of the shot. Line of sight ℓ at angle A above the
    /// horizontal; u its upward normal and r = ẑ. The cant κ turns the rifle
    /// frame about ℓ: u' = cos κ u + sin κ r, r' = cos κ r − sin κ u
    /// ((u', r', ℓ) stays orthonormal and right-handed). Sight
    /// S = H u' + L r'. Bore b = cos θv cos θh ℓ + sin θv u' + cos θv sin θh r'
    /// for elevation θv and windage θh (|b| = 1).
    fn new(shot: &'s Shot<D, A, W>, elevation: Angle, windage: Angle) -> Self {
        let (sa, ca) = (
            shot.line_of_sight_angle.sin(),
            shot.line_of_sight_angle.cos(),
        );
        let (sk, ck) = (shot.cant.sin(), shot.cant.cos());
        let along = [ca, sa, 0.0];
        let up = [-sa, ca, 0.0];
        let right = [0.0, 0.0, 1.0];
        let rifle_up = [
            ck * up[0] + sk * right[0],
            ck * up[1] + sk * right[1],
            ck * up[2] + sk * right[2],
        ];
        let rifle_right = [
            ck * right[0] - sk * up[0],
            ck * right[1] - sk * up[1],
            ck * right[2] - sk * up[2],
        ];
        let h = shot.sight_height.meters();
        let l = shot.lateral_sight_offset.meters();
        let sight = [
            h * rifle_up[0] + l * rifle_right[0],
            h * rifle_up[1] + l * rifle_right[1],
            h * rifle_up[2] + l * rifle_right[2],
        ];
        let (sv, cv) = (elevation.sin(), elevation.cos());
        let (sh, ch) = (windage.sin(), windage.cos());
        let bore = [
            cv * ch * along[0] + sv * rifle_up[0] + cv * sh * rifle_right[0],
            cv * ch * along[1] + sv * rifle_up[1] + cv * sh * rifle_right[1],
            cv * ch * along[2] + sv * rifle_up[2] + cv * sh * rifle_right[2],
        ];
        Self {
            shot,
            frame: Frame {
                along,
                up,
                right,
                sight,
            },
            bore,
            steps: 0,
        }
    }

    fn air(&self, s: &State) -> Result<Air, Error> {
        self.shot
            .atmosphere
            .air_at(self.shot.muzzle_altitude + Length::from_meters(s.y))
    }

    /// The horizontal range at which the wind is evaluated: the state's,
    /// held within the current wind interval so that every evaluation in a
    /// step uses the wind of that interval.
    fn wind_range(s: &State, regime: &Regime) -> Length {
        let upper = if regime.wind_to.is_finite() {
            next_below(regime.wind_to)
        } else {
            regime.wind_to
        };
        Length::from_meters(libm::fmin(libm::fmax(s.x, regime.wind_from), upper))
    }

    fn relative_velocity(&self, s: &State, regime: &Regime) -> Result<(f64, f64, f64), Error> {
        let w = self
            .shot
            .wind
            .wind_at(Self::wind_range(s, regime), Length::from_meters(s.y))?;
        Ok((
            s.vx - w.downrange.meters_per_second(),
            s.vy - w.vertical.meters_per_second(),
            s.vz - w.crossrange.meters_per_second(),
        ))
    }

    fn airspeed(&self, s: &State, regime: &Regime) -> Result<f64, Error> {
        let (ux, uy, uz) = self.relative_velocity(s, regime)?;
        Ok(libm::sqrt(ux * ux + uy * uy + uz * uz))
    }

    /// Right-hand side of McCoy (8.1)–(8.6) with the ballistic coefficient
    /// and wind interval of `regime`; the wind is evaluated at the state's
    /// position.
    fn derivative(&self, s: &State, regime: &Regime) -> Result<State, Error> {
        let air = self.air(s)?;
        let (ux, uy, uz) = self.relative_velocity(s, regime)?;
        let airspeed = libm::sqrt(ux * ux + uy * uy + uz * uz);
        let mach = airspeed / air.speed_of_sound.meters_per_second();
        let cd = self.shot.projectile.drag.drag_coefficient(mach)?;
        let c = self
            .shot
            .projectile
            .ballistic_coefficient
            .value(regime.band)?;
        // Ĉ = ρ π C_D / (8 C), McCoy (6.5).
        let drag_factor = air.density.kilograms_per_cubic_meter() * PI * cd / (8.0 * c);
        let k = drag_factor * airspeed;
        Ok(State {
            x: s.vx,
            y: s.vy,
            z: s.vz,
            vx: -k * ux,
            vy: -k * uy - self.shot.gravity.meters_per_second_squared(),
            vz: -k * uz,
        })
    }

    /// One classical RK4 step, McCoy (9.35).
    fn rk4(&self, s: &State, h: f64, regime: &Regime) -> Result<State, Error> {
        let k1 = self.derivative(s, regime)?;
        let k2 = self.derivative(&s.advanced(&k1, h / 2.0), regime)?;
        let k3 = self.derivative(&s.advanced(&k2, h / 2.0), regime)?;
        let k4 = self.derivative(&s.advanced(&k3, h), regime)?;
        let weighted = State {
            x: (k1.x + 2.0 * k2.x + 2.0 * k3.x + k4.x) / 6.0,
            y: (k1.y + 2.0 * k2.y + 2.0 * k3.y + k4.y) / 6.0,
            z: (k1.z + 2.0 * k2.z + 2.0 * k3.z + k4.z) / 6.0,
            vx: (k1.vx + 2.0 * k2.vx + 2.0 * k3.vx + k4.vx) / 6.0,
            vy: (k1.vy + 2.0 * k2.vy + 2.0 * k3.vy + k4.vy) / 6.0,
            vz: (k1.vz + 2.0 * k2.vz + 2.0 * k3.vz + k4.vz) / 6.0,
        };
        Ok(s.advanced(&weighted, h))
    }

    fn point(
        &self,
        s: &State,
        t: f64,
        range: f64,
        regime: &Regime,
    ) -> Result<TrajectoryPoint, Error> {
        let air = self.air(s)?;
        let airspeed = self.airspeed(s, regime)?;
        let speed = libm::sqrt(s.vx * s.vx + s.vy * s.vy + s.vz * s.vz);
        let energy = self
            .shot
            .projectile
            .mass
            .map(|m| Energy::from_joules(0.5 * m.kilograms() * speed * speed));
        let d = self.frame.sight_to(s);
        Ok(TrajectoryPoint {
            range: Length::from_meters(range),
            horizontal_range: Length::from_meters(s.x),
            time: Time::from_seconds(t),
            height: Length::from_meters(s.y),
            height_above_line_of_sight: Length::from_meters(dot(&d, &self.frame.up)),
            windage: Length::from_meters(dot(&d, &self.frame.right)),
            velocity: Velocity::from_meters_per_second(speed),
            airspeed: Velocity::from_meters_per_second(airspeed),
            mach: airspeed / air.speed_of_sound.meters_per_second(),
            energy,
        })
    }

    fn count_step(&mut self) -> Result<(), Error> {
        self.steps += 1;
        if self.steps > self.shot.max_steps {
            Err(Error::TooManySteps {
                limit: self.shot.max_steps,
            })
        } else {
            Ok(())
        }
    }

    /// Moves `s` along the line of sight so that its range is exactly
    /// `range` (a correction of the order of the event tolerance).
    fn set_range(&self, s: &mut State, range: f64) {
        let delta = range - self.frame.range(s);
        s.x += delta * self.frame.along[0];
        s.y += delta * self.frame.along[1];
        s.z += delta * self.frame.along[2];
    }

    fn previous_wind_discontinuity(&self, before: f64) -> f64 {
        self.shot
            .wind
            .previous_discontinuity(Length::from_meters(before))
            .map_or(f64::NEG_INFINITY, Length::meters)
    }

    fn next_wind_discontinuity(&self, after: f64) -> f64 {
        self.shot
            .wind
            .next_discontinuity(Length::from_meters(after))
            .map_or(f64::INFINITY, Length::meters)
    }

    fn run(&mut self, ranges: &[Length]) -> Result<Vec<TrajectoryPoint>, Error> {
        let v0 = self.shot.muzzle_velocity.meters_per_second();
        let mut s = State {
            x: 0.0,
            y: 0.0,
            z: 0.0,
            vx: v0 * self.bore[0],
            vy: v0 * self.bore[1],
            vz: v0 * self.bore[2],
        };
        let mut t = 0.0_f64;
        let bc = &self.shot.projectile.ballistic_coefficient;
        // The wind interval [wind_from, wind_to) containing the muzzle.
        let mut regime = Regime {
            band: 0,
            wind_from: self.previous_wind_discontinuity(f64::from_bits(1)),
            wind_to: self.next_wind_discontinuity(s.x),
        };
        regime.band = bc.band_of(self.airspeed(&s, &regime)?);
        let mut h = match self.shot.integrator {
            Integrator::FixedRungeKutta4 { step } => step.seconds(),
            Integrator::AdaptiveRungeKutta4 { .. } => 1e-4,
        };

        let mut out = Vec::with_capacity(ranges.len());
        let mut targets = ranges.iter().map(|r| r.meters()).peekable();
        // A requested range of zero is the muzzle (the sight lies on the
        // normal to the line of sight through the muzzle).
        if targets.peek().is_some_and(|&x| x <= 0.0) {
            out.push(self.point(&s, t, 0.0, &regime)?);
            targets.next();
        }

        while let Some(&target) = targets.peek() {
            // At or past a wind discontinuity in the direction of motion:
            // enter the next interval (the band is found afresh because the
            // air-relative velocity jumps with the wind).
            if s.x >= regime.wind_to && (s.x > regime.wind_to || s.vx > 0.0) {
                regime.wind_from = regime.wind_to;
                regime.wind_to = self.next_wind_discontinuity(regime.wind_to);
                regime.band = bc.band_of(self.airspeed(&s, &regime)?);
                continue;
            }
            if s.x <= regime.wind_from && (s.x < regime.wind_from || s.vx < 0.0) {
                regime.wind_to = regime.wind_from;
                regime.wind_from = self.previous_wind_discontinuity(regime.wind_from);
                regime.band = bc.band_of(self.airspeed(&s, &regime)?);
                continue;
            }
            // Already at the requested range (two events at one point).
            if self.frame.range(&s) >= target {
                self.set_range(&mut s, target);
                out.push(self.point(&s, t, target, &regime)?);
                targets.next();
                continue;
            }
            self.count_step()?;
            if self.advance_rate(&s) <= 0.0 {
                return Err(Error::NotMovingDownrange {
                    range_m: self.frame.range(&s),
                });
            }
            let (mut candidate, mut h_taken, h_next) = self.step(&s, t, h, &regime)?;
            // With wind discontinuities the horizontal range must be
            // monotone over the step, so that every boundary crossing is
            // seen: cut the step where V_x changes sign.
            let has_boundaries = regime.wind_from.is_finite() || regime.wind_to.is_finite();
            if has_boundaries && s.vx != 0.0 && candidate.vx * s.vx <= 0.0 {
                let sign = if s.vx > 0.0 { 1.0 } else { -1.0 };
                let h_cut = self.locate(&s, t, 0.0, h_taken, &regime, |st| Ok(-sign * st.vx))?;
                candidate = self.propagate(&s, h_cut, &regime)?;
                h_taken = h_cut;
            }
            // The range along the line of sight must increase over the
            // whole step for the range test below to see every crossing. If
            // the step passes the point where it stops increasing, cut the
            // step there; with no event before it the projectile has stopped
            // moving downrange.
            let mut turned = false;
            if self.advance_rate(&candidate) <= 0.0 {
                let h_turn =
                    self.locate(
                        &s,
                        t,
                        0.0,
                        h_taken,
                        &regime,
                        |st| Ok(-self.advance_rate(st)),
                    )?;
                candidate = self.propagate(&s, h_turn, &regime)?;
                h_taken = h_turn;
                turned = true;
            }

            let mut earliest: Option<(f64, Event)> = None;
            if self.frame.range(&candidate) >= target {
                let h_star = self.locate(&s, t, 0.0, h_taken, &regime, |st| {
                    Ok(self.frame.range(st) - target)
                })?;
                earliest = Some((h_star, Event::Range(target)));
            }
            if let Some((h_star, next_band)) =
                self.band_crossing(&s, &candidate, t, h_taken, &regime)?
            {
                if earliest.as_ref().is_none_or(|(h_r, _)| h_star < *h_r) {
                    earliest = Some((h_star, Event::Band { next_band }));
                }
            }
            if s.vx > 0.0 && candidate.x >= regime.wind_to {
                let boundary = regime.wind_to;
                let h_star = self.locate(&s, t, 0.0, h_taken, &regime, |st| Ok(st.x - boundary))?;
                if earliest.as_ref().is_none_or(|(h_r, _)| h_star < *h_r) {
                    earliest = Some((h_star, Event::Wind(boundary)));
                }
            }
            if s.vx < 0.0 && candidate.x < regime.wind_from {
                let boundary = regime.wind_from;
                let h_star = self.locate(&s, t, 0.0, h_taken, &regime, |st| Ok(boundary - st.x))?;
                if earliest.as_ref().is_none_or(|(h_r, _)| h_star < *h_r) {
                    earliest = Some((h_star, Event::Wind(boundary)));
                }
            }

            let Some((h_star, event)) = earliest else {
                if turned {
                    return Err(Error::NotMovingDownrange {
                        range_m: self.frame.range(&candidate),
                    });
                }
                s = candidate;
                t += h_taken;
                h = h_next;
                continue;
            };
            s = self.propagate(&s, h_star, &regime)?;
            t += h_star;
            match event {
                Event::Range(x) => {
                    self.set_range(&mut s, x);
                    out.push(self.point(&s, t, x, &regime)?);
                    targets.next();
                }
                Event::Band { next_band } => {
                    // The airspeed must keep moving away from the bound
                    // under the new band; otherwise the bands trap it there.
                    let next = Regime {
                        band: next_band,
                        ..regime
                    };
                    let rate = self.airspeed_rate(&s, &next)?;
                    let crossed_down = next_band < regime.band;
                    if (crossed_down && rate > 0.0) || (!crossed_down && rate < 0.0) {
                        let bound = bc.lower_bound(regime.band.max(next_band))?;
                        return Err(Error::BandBoundaryReversal {
                            bound_m_s: bound,
                            time_s: t,
                        });
                    }
                    regime.band = next_band;
                }
                Event::Wind(boundary) => {
                    // Land exactly on the boundary; the interval is changed
                    // at the top of the loop, in the direction of motion.
                    s.x = boundary;
                }
            }
            h = h_next;
        }
        Ok(out)
    }

    /// The rate that must stay positive while output ranges remain: the
    /// velocity along the line of sight, V·ℓ.
    fn advance_rate(&self, s: &State) -> f64 {
        self.frame.closing_speed(s)
    }

    /// Rate of change of the airspeed along the path.
    ///
    /// With u = V − W(x, y): du/dt = dV/dt − dW/dt, where
    /// dW/dt = (∂W/∂x) V_x + (∂W/∂y) V_y is the rate of change of the wind
    /// seen by the moving projectile ([`WindModel::wind_rate`]). Then
    /// d|u|/dt = u·(du/dt)/|u| = [u·(dV/dt) − u·(dW/dt)]/|u|. For a constant
    /// wind dW/dt = 0; for a wind varying linearly with height the second
    /// term is −u·(dW/dy) V_y/|u|.
    fn airspeed_rate(&self, s: &State, regime: &Regime) -> Result<f64, Error> {
        let d = self.derivative(s, regime)?;
        let (ux, uy, uz) = self.relative_velocity(s, regime)?;
        let w = self.shot.wind.wind_rate(
            Self::wind_range(s, regime),
            Length::from_meters(s.y),
            Velocity::from_meters_per_second(s.vx),
            Velocity::from_meters_per_second(s.vy),
        )?;
        let speed = libm::sqrt(ux * ux + uy * uy + uz * uz);
        Ok((ux * (d.vx - w.downrange.meters_per_second_squared())
            + uy * (d.vy - w.vertical.meters_per_second_squared())
            + uz * (d.vz - w.crossrange.meters_per_second_squared()))
            / speed)
    }

    /// Finds the first ballistic-coefficient band boundary crossed in the
    /// step of length `h` from `s` (which ends at `end`), if any.
    ///
    /// The step is split at an airspeed extremum, if the rate of change of
    /// airspeed changes sign between its ends, so that the airspeed is
    /// monotone on each piece; a band change is then detected by comparing
    /// the band at the start and end of each piece. This finds every
    /// crossing provided the airspeed has at most one stationary point
    /// within a single step.
    fn band_crossing(
        &self,
        s: &State,
        end: &State,
        t: f64,
        h: f64,
        regime: &Regime,
    ) -> Result<Option<(f64, usize)>, Error> {
        let bc = &self.shot.projectile.ballistic_coefficient;
        if !bc.is_banded() {
            return Ok(None);
        }
        let band = regime.band;
        let rate_start = self.airspeed_rate(s, regime)?;
        let rate_end = self.airspeed_rate(end, regime)?;
        let mut pieces = [(0.0, h, true), (h, h, false)];
        if rate_start * rate_end < 0.0 {
            // Orient the rate so it is negative at the start of the step.
            let sign = if rate_start < 0.0 { 1.0 } else { -1.0 };
            let h_extremum = self.locate(s, t, 0.0, h, regime, |st| {
                Ok(sign * self.airspeed_rate(st, regime)?)
            })?;
            pieces = [(0.0, h_extremum, false), (h_extremum, h, true)];
        }
        for (a, b, ends_step) in pieces {
            if b <= a {
                continue;
            }
            let at_b = if ends_step {
                *end
            } else {
                self.propagate(s, b, regime)?
            };
            let band_b = bc.band_of(self.airspeed(&at_b, regime)?);
            if band_b == band {
                continue;
            }
            let (next_band, bound, increasing) = if band_b < band {
                (band - 1, bc.lower_bound(band)?, false)
            } else {
                (band + 1, bc.lower_bound(band + 1)?, true)
            };
            let h_star = self.locate(s, t, a, b, regime, |st| {
                let v = self.airspeed(st, regime)?;
                Ok(if increasing { v - bound } else { bound - v })
            })?;
            return Ok(Some((h_star, next_band)));
        }
        Ok(None)
    }

    /// Advances `s` by `h` with the same propagator the integrator accepts:
    /// two RK4 half steps for the adaptive method (whose error the step
    /// doubling controls), one RK4 step for the fixed-step method.
    fn propagate(&self, s: &State, h: f64, regime: &Regime) -> Result<State, Error> {
        match self.shot.integrator {
            Integrator::FixedRungeKutta4 { .. } => self.rk4(s, h, regime),
            Integrator::AdaptiveRungeKutta4 { .. } => {
                let mid = self.rk4(s, h / 2.0, regime)?;
                self.rk4(&mid, h / 2.0, regime)
            }
        }
    }

    /// Takes one accepted step from `s`. Returns the new state, the step
    /// length used and the suggested next step length.
    fn step(
        &mut self,
        s: &State,
        t: f64,
        h: f64,
        regime: &Regime,
    ) -> Result<(State, f64, f64), Error> {
        match self.shot.integrator {
            Integrator::FixedRungeKutta4 { step } => {
                let h = step.seconds();
                Ok((self.rk4(s, h, regime)?, h, h))
            }
            Integrator::AdaptiveRungeKutta4 {
                relative_tolerance,
                position_tolerance,
                velocity_tolerance,
            } => {
                let atol_p = position_tolerance.meters();
                let atol_v = velocity_tolerance.meters_per_second();
                let mut h = h;
                loop {
                    let trial = self
                        .rk4(s, h, regime)
                        .and_then(|full| Ok((full, self.propagate(s, h, regime)?)));
                    let (full, half) = match trial {
                        Ok(pair) => pair,
                        Err(e) if is_domain_error(&e) => {
                            // A trial stage left the domain of a model (drag
                            // table, atmosphere, wind profile). That is not
                            // an error of the path unless the state the step
                            // starts from is itself outside: reject the step
                            // and retry with a fifth of it.
                            self.derivative(s, regime)?;
                            h *= 0.2;
                            self.count_step()?;
                            if h < 1e-12 * (libm::fabs(t) + 1.0) {
                                return Err(e);
                            }
                            continue;
                        }
                        Err(e) => return Err(e),
                    };
                    // Error of `half` ≈ (half − full) / 15 (step doubling).
                    let mut norm = 0.0_f64;
                    let tolerances = [atol_p, atol_p, atol_p, atol_v, atol_v, atol_v];
                    for (((a, b), y0), atol) in half
                        .components()
                        .iter()
                        .zip(full.components().iter())
                        .zip(s.components().iter())
                        .zip(tolerances.iter())
                    {
                        let scale =
                            atol + relative_tolerance * libm::fmax(libm::fabs(*a), libm::fabs(*y0));
                        let e = libm::fabs(a - b) / 15.0 / scale;
                        norm = libm::fmax(norm, e);
                    }
                    if !norm.is_finite() {
                        return Err(Error::NonFiniteState { time_s: t });
                    }
                    let factor = if norm == 0.0 {
                        5.0
                    } else {
                        (0.9 * libm::pow(norm, -0.2)).clamp(0.2, 5.0)
                    };
                    if norm <= 1.0 {
                        // Growth is limited to 10 (|t| + 1 s) so that a
                        // solution the method follows exactly (zero error
                        // estimate, as in a vacuum) cannot overflow the step.
                        let h_next = libm::fmin(h * factor, 10.0 * (libm::fabs(t) + 1.0));
                        return Ok((half, h, h_next));
                    }
                    h *= factor;
                    self.count_step()?;
                    if h < 1e-12 * (libm::fabs(t) + 1.0) {
                        return Err(Error::StepSizeTooSmall { time_s: t });
                    }
                }
            }
        }
    }

    /// Finds h* in [a0, b0] with g(propagate(s, h*)) = 0, where g is
    /// negative at a0 and non-negative at b0. Uses the Illinois variant of
    /// regula falsi on the step length. Returns an error if the bracket does
    /// not hold or the iteration does not converge.
    ///
    /// The steps evaluated are no longer than an accepted step from the same
    /// state, so their stages lie close to points already evaluated; a model
    /// evaluated outside its valid range here is nevertheless reported as an
    /// error rather than retried.
    fn locate(
        &self,
        s: &State,
        t: f64,
        a0: f64,
        b0: f64,
        regime: &Regime,
        g: impl Fn(&State) -> Result<f64, Error>,
    ) -> Result<f64, Error> {
        let eval = |h: f64| -> Result<f64, Error> {
            if h == 0.0 {
                g(s)
            } else {
                g(&self.propagate(s, h, regime)?)
            }
        };
        let (mut a, mut b) = (a0, b0);
        let mut ga = eval(a)?;
        let mut gb = eval(b)?;
        if !(ga.is_finite() && gb.is_finite()) || ga >= 0.0 || gb < 0.0 {
            // A crossing exactly at the start of the interval.
            if ga == 0.0 {
                return Ok(a);
            }
            return Err(Error::EventNotConverged { time_s: t });
        }
        let scale = libm::fmax(libm::fabs(ga), libm::fabs(gb));
        let mut side = 0_i8;
        for _ in 0..200 {
            let c = ((a * gb - b * ga) / (gb - ga)).clamp(a, b);
            let gc = eval(c)?;
            if !gc.is_finite() {
                return Err(Error::EventNotConverged { time_s: t });
            }
            if libm::fabs(gc) <= 1e-13 * libm::fmax(scale, 1.0)
                || libm::fabs(b - a) <= 4.0 * f64::EPSILON * libm::fmax(b0, 1e-300)
            {
                return Ok(c);
            }
            if gc < 0.0 {
                a = c;
                ga = gc;
                if side == -1 {
                    gb *= 0.5;
                }
                side = -1;
            } else {
                b = c;
                gb = gc;
                if side == 1 {
                    ga *= 0.5;
                }
                side = 1;
            }
        }
        Err(Error::EventNotConverged { time_s: t })
    }
}
