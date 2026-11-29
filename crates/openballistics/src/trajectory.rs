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
//! Gravity acts along −y. This is the flat-earth frame of McCoy's
//! point-mass model: the curvature of the earth and the change in the
//! direction of gravity along the path are not included in the equations
//! of motion.
//! With constant gravity the atmosphere is evaluated at the muzzle
//! altitude plus y, the height above the muzzle's horizontal plane. With
//! normal gravity it is evaluated at the true height: the muzzle altitude
//! plus the change in height above the WGS 84 ellipsoid from the muzzle to
//! the projectile, which includes the earth's curvature (about x²/2R,
//! 0.31 m at 2 km), the same height at which gravity is evaluated. This
//! takes the geoid parallel to the ellipsoid over the trajectory: the
//! altitude of the atmosphere is then off by N(P) − N(muzzle), the change
//! in geoid undulation between the muzzle and the projectile, which is not
//! modelled (it can be bounded from a geoid model for the site). The wind
//! is evaluated at y in both cases: wind profiles are defined in the
//! trajectory frame.
//!
//! # Gravity
//!
//! By default the magnitude of gravity is constant along the path
//! ([`Shot::with_gravity`], standard gravity g_n unless set). With
//! [`Shot::with_normal_gravity`] it is instead the WGS 84 normal gravity
//! ([`NormalGravity`]) at the projectile's position, evaluated at every
//! evaluation of the equations of motion in every model: it varies with the
//! latitude and the height above the ellipsoid along the path. Normal
//! gravity includes the centrifugal acceleration of the earth's rotation,
//! so with [`Shot::with_earth_rotation`] the Coriolis acceleration is the
//! only term added for the rotation. Its direction stays −y (see
//! [`NormalGravity`]).
//!
//! # Earth rotation
//!
//! The frame is fixed to the rotating earth. With
//! [`Shot::with_earth_rotation`] the Coriolis acceleration −2 Ω × V is added
//! to the equations of motion, with the full rotation vector Ω of
//! [`EarthRotation`] and V the velocity
//! relative to the ground (McCoy (8.27)). It is off by default.
//!
//! # Spin and stability
//!
//! When the projectile has [`SpinProperties`] with a spin damping table,
//! the spin rate p is integrated along the path with the other state
//! variables, from the axial moment equation (McCoy (10.39), no canted
//! fins): I_x dp/dt = ½ ρ Ṽ S d² C_lp(M) p, with the air density, airspeed
//! and Mach number at each point. With constant ρ and coefficients this
//! reproduces McCoy (10.78) exactly; here they vary along the path. It
//! starts from p₀ = 2π V₀/(length per turn) (McCoy (12.97)). Each output
//! point then reports the gyroscopic and dynamic stability factors of the
//! linear theory (see [`crate::stability`]) when the needed coefficient
//! tables are given. In the point-mass model spin and stability are
//! outputs: they do not act on the path.
//!
//! # Modified point-mass model
//!
//! With [`Shot::with_model`] and [`Model::ModifiedPointMass`] the path is
//! that of the modified point-mass model of McCoy Ch. 9, §9.7 (originally
//! Lieske and Reiter, BRL Report No. 1314). The projectile's axis is taken
//! to lie at its yaw of repose α⃗_R, the quasi-steady angle at which the
//! overturning moment balances the gyroscopic response to the turning of
//! the air-relative velocity, and the acceleration is McCoy (9.59):
//!
//! dV⃗/dt = −(ρ S C_D / 2m) v v⃗ + (ρ S C_Lα / 2m) v² α⃗_R
//!         + (ρ S d C_Npα / 2m) p (v⃗ × α⃗_R) + g⃗ + Λ⃗,
//!
//! with v⃗ = V⃗ − W⃗, v = |v⃗|, S = π d²/4 and the spin rate p integrated as
//! above (McCoy (9.60), no canted fins). The zero-yaw drag is that of the
//! point-mass model, Ĉ = ρ π C_D,ref/(8 C); the yaw drag
//! (ρ S C_Dδ² sin²α_t / 2m) v v⃗ and the lift and Magnus force use the mass
//! m and diameter d of the [`SpinProperties`]. Coefficients are evaluated
//! at the local Mach number and, where yaw-dependent tables are given, at
//! α_t = asin |α⃗_R|. Spin drift is the deflection these forces cause; no
//! separate drift term is added. The yaw of repose is computed by one of
//! the formulas of [`YawOfRepose`] (default McCoy (9.56), with the Magnus
//! force and moment) and reported in each [`TrajectoryPoint`].
//!
//! The model is defined by these approximations (McCoy §9.7): the
//! transient epicyclic yawing motion is neglected and only the
//! quasi-steady yaw of repose is kept; dα⃗_R/dt is neglected; the
//! pitch-damping force and moment are neglected; in the moment balance
//! cos α_t is taken as 1 and the terms in d²i/dt² (the curvature of the
//! path's rate of turn) are dropped. It does not hold where the transient
//! motion is large, notably near the summit of a very high-angle
//! trajectory (McCoy p. 212), and it needs a gyroscopically stable
//! projectile: a state with S_g ≤ 1 is an error
//! ([`Error::GyroscopicallyUnstable`]). Unlike McCoy's derivation (and
//! Lieske and Reiter's), the rotation of the earth (through the inertial
//! rate of turn of the flight path and the inertial spin) and the rate of
//! change of the wind seen by the projectile are kept in the moment balance
//! (see [`YawOfRepose`]).
//! The model assumes a small yaw of repose; above the shot's limit
//! ([`Shot::with_yaw_of_repose_limit`], default 5°) the result is
//! [`Error::YawOfReposeTooLarge`].
//!
//! The yaw of repose depends on the rate of change of the wind seen by the
//! projectile. With [`HeightProfileWind`] that rate jumps where the profile
//! has a knot (the wind is continuous there but its slope is not), so the
//! yaw of repose and the forces it causes jump too; the integrator does not
//! land on those heights, and its error control handles the jump as it
//! handles any other kink. With [`RangeSegmentedWind`] the wind itself jumps
//! at a segment boundary: its rate of change there is impulsive, and that
//! impulse is not represented (the yaw of repose on each side uses that
//! side's wind, whose rate is zero), so the brief yawing the jump would
//! cause in flight is neglected.
//!
//! The data the model needs are listed under [`Model::ModifiedPointMass`]
//! and [`YawOfRepose`]; a missing table is
//! [`Error::MissingProjectileData`], checked before integration.
//!
//! # Six-degree-of-freedom model
//!
//! With the `six-dof` feature, `Model::SixDegreesOfFreedom` integrates the
//! rigid-body equations of McCoy Ch. 9, §9.1–9.3 (originally Lieske and
//! McCoy, BRL Report No. 1244): besides position and velocity, the unit
//! vector x⃗ along the projectile's axis and its angular momentum divided by
//! the transverse moment of inertia, h⃗ = H⃗/I_y, under the drag (zero-yaw
//! and yaw drag), lift, Magnus and pitch damping forces and the spin
//! damping, overturning, Magnus and pitch damping moments of McCoy (9.8)
//! and (9.9). Nothing about the yawing motion is assumed: the epicyclic
//! transients that follow the launch, the yaw of repose, nonlinear coning
//! and the aerodynamic jump all come out of the integration. The model is
//! a research tool; it needs a full set of aerodynamic coefficients and
//! takes far more integration steps than the other models. Its equations,
//! inputs and limits are documented with the model variant and with
//! `SixDofLaunch`. Each output point then also reports the angle of attack
//! and its components, the axis vector and the angular velocity.
//!
//! # Aerodynamic jump
//!
//! With [`Shot::with_aerodynamic_jump`] the launch direction is turned by
//! the aerodynamic jump due to the wind at the muzzle
//! ([`aerodynamic_jump`], McCoy (12.93)):
//! the bore direction b becomes the unit vector along
//! b + tan(J_v) u_b + tan(J_h) r_b, where u_b and r_b are the unit vectors
//! perpendicular to the bore toward the rifle's top and right, and J_v and
//! J_h the vertical and horizontal jump angles. For a bore along the line
//! of sight this is a rotation by J_v about the rifle's right axis. The
//! muzzle speed is unchanged. The wind components used are those of the
//! wind at the muzzle along u_b and r_b. It is off by default.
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
//! like an output range, so no step straddles it. The interval a step
//! starts in is the one the horizontal motion enters: from the sign of the
//! horizontal velocity V_x, or, when V_x is exactly zero, of its rate. On a
//! discontinuity with V_x exactly zero the rate is found with the wind on
//! both sides: if each side pushes the projectile into the other, it would
//! slide along the discontinuity, a motion the piecewise wind does not
//! define, and [`Error::WindBoundarySliding`] is returned; if each pushes it
//! away, it stays in the interval it is in. Positions near a discontinuity
//! are resolved to the event tolerance to which requested ranges are
//! located (1e-13 m, or 1e-13 of the step length when a step covers more
//! than 1 m): a discontinuity is landed on to within 1e-13 of the
//! distance still to go, and a projectile that the winds on both sides
//! would hold on a discontinuity with excursions no larger than that is
//! reported with the same error. Discontinuities should be at least
//! [`MIN_WIND_DISCONTINUITY_SPACING`] (1e-9 m) apart.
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
use crate::effects::{EarthRotation, MuzzleConditions, aerodynamic_jump};
use crate::error::Error;
use crate::gravity::{GravityField, NormalGravity};
use crate::stability::{AerodynamicCoefficients, SpinProperties, damping_and_magnus_lift_terms};
use crate::units::{
    Acceleration, Angle, AngularVelocity, ArealDensity, Energy, Length, Mass, Time, Velocity,
};

mod aim;
mod modified;
mod muzzle_velocity;
#[cfg(feature = "six-dof")]
mod six_dof;
mod variation;
mod wind;

pub use aim::{Lead, ZeroOffset, ZeroSolution};
pub use modified::{Model, YawOfRepose};
pub use muzzle_velocity::MuzzleVelocity;
#[cfg(feature = "six-dof")]
pub use six_dof::SixDofLaunch;
pub(crate) use variation::Variation;
pub use wind::{
    HeightProfileWind, MIN_WIND_DISCONTINUITY_SPACING, RangeSegmentedWind, Wind, WindModel,
    WindRate,
};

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

    /// The ballistic coefficient with every band's value multiplied by
    /// `factor` (the band bounds are unchanged). This applies a fitted
    /// scale factor k_C such as that of [`crate::truing`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless every scaled value is
    /// finite and positive.
    pub fn scaled(&self, factor: f64) -> Result<Self, Error> {
        let bands = self
            .bands
            .iter()
            .map(|&(bound, value)| {
                let scaled = value * factor;
                check_bc(scaled).map(|()| (bound, scaled))
            })
            .collect::<Result<Vec<_>, Error>>()?;
        Ok(Self { bands })
    }

    /// Iterates over the bands as `(lower speed bound, value)`.
    pub fn bands(&self) -> impl Iterator<Item = (Velocity, ArealDensity)> + '_ {
        self.bands.iter().copied()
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
/// coefficient referenced to it, and optionally its mass and its spin
/// properties.
#[derive(Debug, Clone, PartialEq)]
pub struct Projectile<D> {
    drag: D,
    ballistic_coefficient: BallisticCoefficient,
    mass: Option<Mass>,
    spin: Option<SpinProperties>,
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
            spin: None,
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
            spin: None,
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

    /// Sets the spin properties: inertia, twist and aerodynamic
    /// coefficients, for the spin rate and stability factors reported along
    /// the path, for the aerodynamic jump and for the modified point-mass
    /// model ([`Model::ModifiedPointMass`]).
    ///
    /// The drag coefficient of the projectile itself, needed for the
    /// dynamic stability factor, is C_D = C_D,ref(M) m/(C d²), with m and d
    /// from the spin properties and C the ballistic coefficient: the drag
    /// that gives the deceleration of the point-mass model (McCoy (6.5),
    /// (6.43)). With [`Projectile::from_mass_and_diameter`] and the same
    /// mass and diameter this is the form factor times the drag model's
    /// coefficient.
    ///
    /// The coefficient tables should span the Mach numbers of the flight.
    /// The spin damping table enters the integrated state, so a trajectory
    /// whose Mach number leaves it fails with [`Error::MachOutOfRange`]. The
    /// other tables feed only the reported stability factors: where they
    /// do not cover the Mach number the factor is not reported at that point
    /// (`None`; tables are never extrapolated). The aerodynamic jump needs
    /// the lift force and overturning moment tables to cover the muzzle
    /// Mach number.
    #[must_use]
    pub fn with_spin(mut self, spin: SpinProperties) -> Self {
        self.spin = Some(spin);
        self
    }

    /// The spin properties, if given.
    pub fn spin(&self) -> Option<&SpinProperties> {
        self.spin.as_ref()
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
    /// step reaches the minimum length. (A yaw-dependent coefficient table
    /// evaluated beyond its angles, or a yaw of repose above the shot's
    /// limit, counts as outside a valid range too.) The
    /// tolerances are given by
    /// [`AdaptiveTolerances`].
    AdaptiveRungeKutta4(AdaptiveTolerances),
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
        Self::AdaptiveRungeKutta4(AdaptiveTolerances::default())
    }
}

/// The error tolerances of [`Integrator::AdaptiveRungeKutta4`]: one
/// relative tolerance and an absolute tolerance for each kind of state
/// component.
///
/// Start from [`AdaptiveTolerances::default`] and change what you need with
/// the `with_*` methods. Every tolerance must be finite and positive; this
/// is checked when a trajectory is computed.
///
/// ```
/// use openballistics::trajectory::{AdaptiveTolerances, Integrator};
/// use openballistics::units::Length;
///
/// let tight = Integrator::AdaptiveRungeKutta4(
///     AdaptiveTolerances::default()
///         .with_relative(1e-13)
///         .with_position(Length::from_meters(1e-12)),
/// );
/// # let _ = tight;
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(default)
)]
#[non_exhaustive]
pub struct AdaptiveTolerances {
    relative: f64,
    position: Length,
    velocity: Velocity,
    spin: AngularVelocity,
    #[cfg(feature = "six-dof")]
    axis: f64,
    #[cfg(feature = "six-dof")]
    angular_momentum: AngularVelocity,
}

impl Default for AdaptiveTolerances {
    /// Relative 1e-10, position 1e-9 m, velocity 1e-9 m/s, spin rate
    /// 1e-9 rad/s; with the `six-dof` feature also axis 1e-10 and angular
    /// momentum 1e-9 rad/s.
    fn default() -> Self {
        Self {
            relative: 1e-10,
            position: Length::from_meters(1e-9),
            velocity: Velocity::from_meters_per_second(1e-9),
            spin: AngularVelocity::from_radians_per_second(1e-9),
            #[cfg(feature = "six-dof")]
            axis: 1e-10,
            #[cfg(feature = "six-dof")]
            angular_momentum: AngularVelocity::from_radians_per_second(1e-9),
        }
    }
}

impl AdaptiveTolerances {
    /// Sets the relative tolerance (dimensionless; default 1e-10).
    #[must_use]
    pub fn with_relative(mut self, relative: f64) -> Self {
        self.relative = relative;
        self
    }

    /// Sets the absolute tolerance for position components (default
    /// 1e-9 m).
    #[must_use]
    pub fn with_position(mut self, position: Length) -> Self {
        self.position = position;
        self
    }

    /// Sets the absolute tolerance for velocity components (default
    /// 1e-9 m/s).
    #[must_use]
    pub fn with_velocity(mut self, velocity: Velocity) -> Self {
        self.velocity = velocity;
        self
    }

    /// Sets the absolute tolerance for the spin rate, used when it is
    /// integrated (default 1e-9 rad/s).
    #[must_use]
    pub fn with_spin(mut self, spin: AngularVelocity) -> Self {
        self.spin = spin;
        self
    }

    /// The relative tolerance.
    #[must_use]
    pub fn relative(&self) -> f64 {
        self.relative
    }

    /// The absolute tolerance for position components.
    #[must_use]
    pub fn position(&self) -> Length {
        self.position
    }

    /// The absolute tolerance for velocity components.
    #[must_use]
    pub fn velocity(&self) -> Velocity {
        self.velocity
    }

    /// The absolute tolerance for the spin rate.
    #[must_use]
    pub fn spin(&self) -> AngularVelocity {
        self.spin
    }

    /// Sets the absolute tolerance for the components of the unit axis
    /// vector x⃗ of the six-degree-of-freedom model (dimensionless; default
    /// 1e-10).
    #[cfg(feature = "six-dof")]
    #[must_use]
    pub fn with_axis(mut self, axis: f64) -> Self {
        self.axis = axis;
        self
    }

    /// Sets the absolute tolerance for the components of h⃗ = H⃗/I_y, the
    /// angular momentum divided by the transverse moment of inertia, of the
    /// six-degree-of-freedom model (an angular velocity; default
    /// 1e-9 rad/s).
    #[cfg(feature = "six-dof")]
    #[must_use]
    pub fn with_angular_momentum(mut self, angular_momentum: AngularVelocity) -> Self {
        self.angular_momentum = angular_momentum;
        self
    }

    /// The absolute tolerance for the axis components.
    #[cfg(feature = "six-dof")]
    #[must_use]
    pub fn axis(&self) -> f64 {
        self.axis
    }

    /// The absolute tolerance for the components of h⃗ = H⃗/I_y.
    #[cfg(feature = "six-dof")]
    #[must_use]
    pub fn angular_momentum(&self) -> AngularVelocity {
        self.angular_momentum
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
    /// Spin rate relative to the earth (and so to the air; positive for a
    /// right-hand spin), if the projectile has spin properties with a spin
    /// damping table. In the point-mass and modified point-mass models it
    /// is the integrated spin of McCoy (10.39); in the six-degree-of-freedom
    /// model it is the spin about the axis, p = (I_y/I_x)(h⃗·x⃗) − Ω⃗·x⃗, the
    /// inertial spin (McCoy (9.6)) less the earth's rotation about the axis
    /// (Ω⃗ = 0 without earth rotation).
    pub spin_rate: Option<AngularVelocity>,
    /// Gyroscopic stability factor S_g = P²/(4M) of the linear theory
    /// (McCoy (10.85)) at this point, from the spin rate and airspeed here
    /// and the zero-yaw overturning moment coefficient C_Mα0 (in every
    /// model, including the six-degree-of-freedom model at a non-zero angle
    /// of attack, where the yaw term of C_Mα is not included). Greater than 1 for a gyroscopically
    /// stable spin-stabilized projectile; negative for a statically stable
    /// one (C_Mα < 0), which is gyroscopically stable at any spin.
    ///
    /// `None` when it is not defined here: no spin rate is integrated, no
    /// overturning moment table is given, the table does not cover this
    /// Mach number (it is not extrapolated), C_Mα is zero, or the air
    /// density is zero.
    pub gyroscopic_stability: Option<f64>,
    /// Dynamic stability factor S_d = 2T/H of the linear theory (McCoy
    /// (10.107)) at this point, from the lift force, pitch damping and
    /// Magnus moment tables and the drag coefficient of the projectile.
    ///
    /// `None` when it is not defined here: one of those tables is not given
    /// or does not cover this Mach number (it is not extrapolated), the
    /// damping term H is zero, or the air density is zero.
    pub dynamic_stability: Option<f64>,
    /// The yaw of repose of the modified point-mass model: the total angle
    /// of attack α_t = asin |α⃗_R| between the projectile's axis and the
    /// velocity relative to the air (McCoy (9.42)).
    ///
    /// `None` with the point-mass model, and where there is no yaw of
    /// repose (zero air density or airspeed).
    pub yaw_of_repose: Option<Angle>,
    /// The vertical component of the yaw of repose (McCoy's pitch of
    /// repose, positive with the nose above the air-relative velocity): the
    /// angle whose sine is the component of α⃗_R along j = k × i, where
    /// i = v⃗/|v⃗| is along the velocity relative to the air and
    /// k = (i × up)/|i × up| is horizontal and to the right.
    ///
    /// `None` when [`yaw_of_repose`](Self::yaw_of_repose) is, or when the
    /// air-relative velocity is vertical (k is then undefined).
    pub yaw_of_repose_vertical: Option<Angle>,
    /// The horizontal component of the yaw of repose (positive with the
    /// nose to the right of the air-relative velocity): the angle whose
    /// sine is the component of α⃗_R along k (see
    /// [`yaw_of_repose_vertical`](Self::yaw_of_repose_vertical)).
    pub yaw_of_repose_horizontal: Option<Angle>,
    /// The total angle of attack α_t of the six-degree-of-freedom model:
    /// the angle between the projectile's axis x⃗ and the velocity relative
    /// to the air v⃗ (McCoy Ch. 9, cos α_t = v⃗·x⃗/v).
    ///
    /// `None` with the other models and where the airspeed is zero.
    #[cfg(feature = "six-dof")]
    pub angle_of_attack: Option<Angle>,
    /// The vertical component of the angle of attack (McCoy's pitch α,
    /// positive with the nose above the air-relative velocity): the angle
    /// whose sine is the component of x⃗ along j = k × i, with i = v⃗/v and k
    /// horizontal and to the right (as for
    /// [`yaw_of_repose_vertical`](Self::yaw_of_repose_vertical)).
    ///
    /// `None` when [`angle_of_attack`](Self::angle_of_attack) is, or when
    /// the air-relative velocity is vertical.
    #[cfg(feature = "six-dof")]
    pub angle_of_attack_vertical: Option<Angle>,
    /// The horizontal component of the angle of attack (McCoy's yaw β,
    /// positive with the nose to the right of the air-relative velocity):
    /// the angle whose sine is the component of x⃗ along k.
    #[cfg(feature = "six-dof")]
    pub angle_of_attack_horizontal: Option<Angle>,
    /// The unit vector x⃗ along the projectile's axis (tail to nose) of the
    /// six-degree-of-freedom model, in the earth frame of the
    /// [module documentation](self): (downrange, up, right). `None` with
    /// the other models.
    #[cfg(feature = "six-dof")]
    pub axis: Option<[f64; 3]>,
    /// The angular velocity of the projectile relative to the earth frame,
    /// in components (downrange, up, right), with the six-degree-of-freedom
    /// model: the spin about the axis plus the transverse angular velocity.
    /// `None` with the other models.
    #[cfg(feature = "six-dof")]
    pub angular_velocity: Option<[AngularVelocity; 3]>,
    /// The largest departure |x⃗·x⃗ − 1| of the integrated axis vector from
    /// unit length over the accepted steps from the muzzle to this point
    /// (the accuracy check of McCoy (9.37)), with the six-degree-of-freedom
    /// model. The axis is never renormalised, so this measures the
    /// integration error. `None` with the other models.
    #[cfg(feature = "six-dof")]
    pub axis_length_error: Option<f64>,
}

/// The gravity model of a shot.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Gravity {
    /// A constant magnitude along −y.
    Constant(Acceleration),
    /// WGS 84 normal gravity at the projectile's position, along −y.
    Normal(NormalGravity),
}

/// The gravity model prepared for a trajectory.
#[derive(Debug, Clone, Copy)]
enum SolverGravity {
    /// Constant magnitude, m/s².
    Constant(f64),
    /// Normal gravity.
    Normal(GravityField),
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
    gravity: Gravity,
    integrator: Integrator,
    max_steps: u64,
    earth_rotation: Option<EarthRotation>,
    aerodynamic_jump: bool,
    model: Model,
    yaw_of_repose_limit: Angle,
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
            gravity: Gravity::Constant(Acceleration::STANDARD_GRAVITY),
            integrator: Integrator::default(),
            max_steps: 10_000_000,
            earth_rotation: None,
            aerodynamic_jump: false,
            model: Model::PointMass,
            yaw_of_repose_limit: Angle::from_degrees(5.0),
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
    /// height above the muzzle's horizontal plane, or, with
    /// [`Shot::with_normal_gravity`], plus its change in height above the
    /// ellipsoid from the muzzle, which includes the earth's curvature (see
    /// the [module documentation](self)). With a site-anchored atmosphere
    /// such as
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
            earth_rotation: self.earth_rotation,
            aerodynamic_jump: self.aerodynamic_jump,
            model: self.model,
            yaw_of_repose_limit: self.yaw_of_repose_limit,
        }
    }

    /// Sets the magnitude of the acceleration of gravity, constant along
    /// the path (default standard gravity g_n = 9.806 65 m/s²). It should
    /// be the local effective gravity, which includes the centrifugal
    /// acceleration of the earth's rotation. This replaces any
    /// [`NormalGravity`] set with [`Shot::with_normal_gravity`]: the last
    /// of the two calls decides the gravity model.
    #[must_use]
    pub fn with_gravity(mut self, gravity: Acceleration) -> Self {
        self.gravity = Gravity::Constant(gravity);
        self
    }

    /// Uses the WGS 84 normal gravity at the projectile's position instead
    /// of a constant magnitude (see [`NormalGravity`] and the
    /// [module documentation](self)). The direction of gravity stays −y.
    /// This replaces a constant set with [`Shot::with_gravity`]: the last
    /// of the two calls decides the gravity model.
    ///
    /// The height of the muzzle above the ellipsoid is given in the
    /// [`NormalGravity`]; it is independent of
    /// [`Shot::with_muzzle_altitude`], the altitude above mean sea level of
    /// the muzzle. With normal gravity the atmosphere is evaluated at that
    /// altitude plus the projectile's change in height above the ellipsoid
    /// from the muzzle, which includes the earth's curvature, instead of
    /// plus its height y above the muzzle's horizontal plane. The geoid is
    /// taken parallel to the ellipsoid over the trajectory, so that
    /// altitude is off by the change in geoid undulation between the muzzle
    /// and the projectile, which is not modelled (it can be bounded from a
    /// geoid model for the site). The wind is still evaluated at y.
    #[must_use]
    pub fn with_normal_gravity(mut self, gravity: NormalGravity) -> Self {
        self.gravity = Gravity::Normal(gravity);
        self
    }

    /// The normal gravity model, if set with [`Shot::with_normal_gravity`]
    /// (`None` when the magnitude of gravity is constant).
    pub fn normal_gravity(&self) -> Option<NormalGravity> {
        match self.gravity {
            Gravity::Normal(g) => Some(g),
            Gravity::Constant(_) => None,
        }
    }

    /// The magnitude of gravity at the muzzle, m/s².
    fn muzzle_gravity(&self) -> Result<f64, Error> {
        match self.gravity {
            Gravity::Constant(g) => Ok(g.meters_per_second_squared()),
            Gravity::Normal(g) => g.field().magnitude(0.0, 0.0, 0.0),
        }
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

    /// Adds the Coriolis acceleration of the rotating earth for the given
    /// latitude and azimuth of the line of sight (see the
    /// [module documentation](self) and [`EarthRotation`]). Off by default.
    #[must_use]
    pub fn with_earth_rotation(mut self, rotation: EarthRotation) -> Self {
        self.earth_rotation = Some(rotation);
        self
    }

    /// Turns the aerodynamic jump due to the wind at the muzzle on or off
    /// (off by default). When on, the projectile must have
    /// [`SpinProperties`] with lift force and overturning moment tables and
    /// be gyroscopically stable at the muzzle; see
    /// [`aerodynamic_jump`] and the
    /// [module documentation](self).
    #[must_use]
    pub fn with_aerodynamic_jump(mut self, enabled: bool) -> Self {
        self.aerodynamic_jump = enabled;
        self
    }

    /// Sets the trajectory model (default [`Model::PointMass`]). The
    /// modified point-mass model needs [`SpinProperties`] with the tables
    /// named by [`Model::ModifiedPointMass`]; see the
    /// [module documentation](self).
    #[must_use]
    pub fn with_model(mut self, model: Model) -> Self {
        self.model = model;
        self
    }

    /// The trajectory model.
    pub fn model(&self) -> Model {
        self.model
    }

    /// Sets the largest yaw of repose the modified point-mass model accepts
    /// (default 5°; valid range strictly between 0 and 90°). A larger yaw of
    /// repose anywhere along the path is
    /// [`Error::YawOfReposeTooLarge`].
    ///
    /// The model takes cos α_t as 1 in the moment balance and uses lift and
    /// Magnus forces linear in the yaw. At the default 5° the first is in
    /// error by 1 − cos 5° ≈ 0.4 %, and for typical bullets the
    /// coefficients start to depart from their small-yaw values there (the
    /// Magnus moment of McCoy's Appendix A changes markedly between 0 and
    /// 5°). A larger limit, as for the high-angle shell examples of McCoy
    /// §9.8, accepts those errors.
    #[must_use]
    pub fn with_yaw_of_repose_limit(mut self, limit: Angle) -> Self {
        self.yaw_of_repose_limit = limit;
        self
    }

    /// The largest yaw of repose accepted by the modified point-mass model.
    pub fn yaw_of_repose_limit(&self) -> Angle {
        self.yaw_of_repose_limit
    }

    /// The rotation of the earth, if set.
    pub fn earth_rotation(&self) -> Option<EarthRotation> {
        self.earth_rotation
    }

    /// Whether the aerodynamic jump is applied.
    pub fn aerodynamic_jump(&self) -> bool {
        self.aerodynamic_jump
    }

    /// The projectile.
    pub fn projectile(&self) -> &Projectile<D> {
        &self.projectile
    }

    /// The muzzle velocity.
    pub fn muzzle_velocity(&self) -> Velocity {
        self.muzzle_velocity
    }

    /// The cant angle.
    pub fn cant(&self) -> Angle {
        self.cant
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
    /// range, if the projectile would slide along a wind discontinuity
    /// ([`Error::WindBoundarySliding`]), or if the integrator cannot meet
    /// its tolerance.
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
        if let Model::ModifiedPointMass { yaw_of_repose } = self.model {
            modified::check_data(self.projectile.spin.as_ref(), yaw_of_repose)?;
            let limit = self.yaw_of_repose_limit.radians();
            if !(limit.is_finite() && limit > 0.0 && limit < PI / 2.0) {
                return Err(Error::InvalidParameter {
                    parameter: "yaw of repose limit",
                    value: limit,
                    expected: "an angle strictly between 0 and 90°, in radians",
                });
            }
        }
        #[cfg(feature = "six-dof")]
        if let Model::SixDegreesOfFreedom(launch) = self.model {
            six_dof::check_data(self.projectile.spin.as_ref())?;
            launch.check()?;
            if self.projectile.ballistic_coefficient.is_banded() {
                return Err(Error::InvalidParameter {
                    parameter: "ballistic coefficient",
                    value: f64::NAN,
                    expected: "a single ballistic coefficient: the six-degree-of-freedom model \
                               uses the drag coefficient itself, not velocity bands",
                });
            }
            if let (Integrator::FixedRungeKutta4 { step }, Some(spin)) =
                (self.integrator, self.projectile.spin.as_ref())
            {
                // McCoy §9.4: about 50 steps per yaw cycle. The fast mode's
                // frequency is at most P = I_x |p₀|/I_y.
                let p0 = spin
                    .twist()
                    .spin_rate(self.muzzle_velocity)
                    .radians_per_second();
                let big_p = spin.axial_moment_of_inertia().kilogram_square_meters()
                    / spin.transverse_moment_of_inertia().kilogram_square_meters()
                    * libm::fabs(p0);
                let h = step.seconds();
                if big_p > 0.0 && h > 2.0 * PI / (50.0 * big_p) {
                    return Err(Error::InvalidParameter {
                        parameter: "time step",
                        value: h,
                        expected: "with the six-degree-of-freedom model, at most 1/50 of the \
                                   fast yawing period 2π I_y/(I_x |p₀|) at the muzzle (s)",
                    });
                }
            }
            if self.aerodynamic_jump {
                return Err(Error::InvalidParameter {
                    parameter: "aerodynamic jump",
                    value: 1.0,
                    expected: "off (0) with the six-degree-of-freedom model, which computes \
                               the jump from the motion of the projectile",
                });
            }
        }
        if let Gravity::Constant(g) = self.gravity {
            let g = g.meters_per_second_squared();
            if !(g.is_finite() && g >= 0.0) {
                return Err(Error::InvalidParameter {
                    parameter: "gravity",
                    value: g,
                    expected: "a finite, non-negative acceleration (m/s²)",
                });
            }
        }
        match self.integrator {
            Integrator::AdaptiveRungeKutta4(tolerances) => {
                let (relative_tolerance, position_tolerance, velocity_tolerance, spin_tolerance) = (
                    tolerances.relative,
                    tolerances.position,
                    tolerances.velocity,
                    tolerances.spin,
                );
                check_positive(
                    "spin tolerance",
                    spin_tolerance.radians_per_second(),
                    "a finite, positive angular velocity (rad/s)",
                )?;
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
                #[cfg(feature = "six-dof")]
                {
                    check_positive(
                        "axis tolerance",
                        tolerances.axis,
                        "a finite, positive number",
                    )?;
                    check_positive(
                        "angular momentum tolerance",
                        tolerances.angular_momentum.radians_per_second(),
                        "a finite, positive angular velocity (rad/s)",
                    )?;
                }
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

/// Position, velocity and spin rate, SI units. The spin rate is zero and
/// stays zero when it is not integrated.
#[derive(Debug, Clone, Copy, PartialEq)]
struct State {
    x: f64,
    y: f64,
    z: f64,
    vx: f64,
    vy: f64,
    vz: f64,
    spin: f64,
    /// The axis x⃗ of the six-degree-of-freedom model (zero otherwise).
    #[cfg(feature = "six-dof")]
    axis: [f64; 3],
    /// h⃗ = H⃗/I_y of the six-degree-of-freedom model, 1/s (zero
    /// otherwise).
    #[cfg(feature = "six-dof")]
    momentum: [f64; 3],
}

#[cfg(feature = "six-dof")]
fn advanced3(a: &[f64; 3], rate: &[f64; 3], h: f64) -> [f64; 3] {
    [a[0] + h * rate[0], a[1] + h * rate[1], a[2] + h * rate[2]]
}

#[cfg(feature = "six-dof")]
fn weighted3(k1: &[f64; 3], k2: &[f64; 3], k3: &[f64; 3], k4: &[f64; 3]) -> [f64; 3] {
    let w = |i: usize| -> f64 {
        let at = |k: &[f64; 3]| k.get(i).copied().unwrap_or(0.0);
        (at(k1) + 2.0 * at(k2) + 2.0 * at(k3) + at(k4)) / 6.0
    };
    [w(0), w(1), w(2)]
}

impl State {
    /// The muzzle: the origin, at rest, no spin.
    fn origin() -> State {
        State {
            x: 0.0,
            y: 0.0,
            z: 0.0,
            vx: 0.0,
            vy: 0.0,
            vz: 0.0,
            spin: 0.0,
            #[cfg(feature = "six-dof")]
            axis: [0.0; 3],
            #[cfg(feature = "six-dof")]
            momentum: [0.0; 3],
        }
    }

    /// self + h · rate
    fn advanced(&self, rate: &State, h: f64) -> State {
        State {
            x: self.x + h * rate.x,
            y: self.y + h * rate.y,
            z: self.z + h * rate.z,
            vx: self.vx + h * rate.vx,
            vy: self.vy + h * rate.vy,
            vz: self.vz + h * rate.vz,
            spin: self.spin + h * rate.spin,
            #[cfg(feature = "six-dof")]
            axis: advanced3(&self.axis, &rate.axis, h),
            #[cfg(feature = "six-dof")]
            momentum: advanced3(&self.momentum, &rate.momentum, h),
        }
    }

    fn components(&self) -> [f64; 7] {
        [self.x, self.y, self.z, self.vx, self.vy, self.vz, self.spin]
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

/// A table lookup for an output-only quantity: a Mach number outside the
/// table means the quantity is not reported (`None`); other errors stand.
fn covered(value: Result<f64, Error>) -> Result<Option<f64>, Error> {
    match value {
        Ok(v) => Ok(Some(v)),
        Err(Error::MachOutOfRange { .. }) => Ok(None),
        Err(e) => Err(e),
    }
}

/// Whether an error says that a model was evaluated outside its domain (as
/// a trial step can do near the edge of that domain).
pub(crate) fn is_domain_error(e: &Error) -> bool {
    matches!(
        e,
        Error::MachOutOfRange { .. }
            | Error::DragCorrectionOutOfRange { .. }
            | Error::AltitudeOutOfRange { .. }
            | Error::WindHeightOutOfRange { .. }
            | Error::YawOutOfRange { .. }
            | Error::YawOfReposeTooLarge { .. }
            | Error::GravityHeightOutOfRange { .. }
    )
}

/// The magnitude asin |α⃗_R| of the yaw of repose and the angles whose
/// sines are its components along j and k of the trajectory frame (see
/// [`TrajectoryPoint::yaw_of_repose_vertical`]).
#[allow(clippy::type_complexity)]
fn repose_angles(
    yaw: &[f64; 3],
    air_velocity: &[f64; 3],
) -> (Option<Angle>, Option<Angle>, Option<Angle>) {
    let size = libm::sqrt(dot(yaw, yaw));
    let magnitude = Some(Angle::from_radians(libm::asin(libm::fmin(size, 1.0))));
    let v = libm::sqrt(dot(air_velocity, air_velocity));
    let i = [
        air_velocity[0] / v,
        air_velocity[1] / v,
        air_velocity[2] / v,
    ];
    // k = (i × ŷ)/|i × ŷ| = (−i_z, 0, i_x)/√(i_x² + i_z²); j = k × i.
    let horizontal = libm::hypot(i[0], i[2]);
    if horizontal == 0.0 || !horizontal.is_finite() {
        return (magnitude, None, None);
    }
    let k = [-i[2] / horizontal, 0.0, i[0] / horizontal];
    let j = [
        k[1] * i[2] - k[2] * i[1],
        k[2] * i[0] - k[0] * i[2],
        k[0] * i[1] - k[1] * i[0],
    ];
    let component = |e: &[f64; 3]| {
        Some(Angle::from_radians(libm::asin(
            dot(yaw, e).clamp(-1.0, 1.0),
        )))
    };
    (magnitude, component(&j), component(&k))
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
    /// Unit vector perpendicular to the bore toward the rifle's top, u_b.
    bore_up: [f64; 3],
    /// Unit vector perpendicular to the bore toward the rifle's right,
    /// r_b = b × u_b.
    bore_right: [f64; 3],
    /// The earth's angular velocity Ω in the frame, rad/s, when the
    /// rotation of the earth is included.
    rotation: Option<[f64; 3]>,
    /// The spin properties, when the spin rate is integrated (a spin
    /// damping table is given).
    spin: Option<&'s SpinProperties>,
    /// The spin properties and the yaw-of-repose variant, with the
    /// modified point-mass model.
    modified: Option<(&'s SpinProperties, YawOfRepose)>,
    /// The spin properties and the launch, with the six-degree-of-freedom
    /// model.
    #[cfg(feature = "six-dof")]
    rigid: Option<(&'s SpinProperties, six_dof::SixDofLaunch)>,
    /// The largest |x⃗·x⃗ − 1| over the accepted states so far.
    #[cfg(feature = "six-dof")]
    axis_length_error: f64,
    /// The gravity model.
    gravity: SolverGravity,
    steps: u64,
}

/// Which event ended a step early.
enum Event {
    Range(f64),
    Band {
        next_band: usize,
    },
    /// A wind discontinuity, with the resolution of events in the step
    /// that reached it (m).
    Wind {
        boundary: f64,
        resolution: f64,
    },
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
        // u_b = ∂b/∂θv = −sin θv cos θh ℓ + cos θv u' − sin θv sin θh r'
        // (unit length, perpendicular to b); r_b = b × u_b completes the
        // right-handed set (ℓ × u' = r'), so that r_b = r' when θh = 0.
        let bore_up = [
            -sv * ch * along[0] + cv * rifle_up[0] - sv * sh * rifle_right[0],
            -sv * ch * along[1] + cv * rifle_up[1] - sv * sh * rifle_right[1],
            -sv * ch * along[2] + cv * rifle_up[2] - sv * sh * rifle_right[2],
        ];
        let bore_right = [
            bore[1] * bore_up[2] - bore[2] * bore_up[1],
            bore[2] * bore_up[0] - bore[0] * bore_up[2],
            bore[0] * bore_up[1] - bore[1] * bore_up[0],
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
            bore_up,
            bore_right,
            rotation: shot.earth_rotation.map(|r| r.vector()),
            spin: shot
                .projectile
                .spin
                .as_ref()
                .filter(|p| p.spin_damping().is_some() && !shot.model.is_rigid_body()),
            modified: match shot.model {
                Model::ModifiedPointMass { yaw_of_repose } => shot
                    .projectile
                    .spin
                    .as_ref()
                    .map(|spin| (spin, yaw_of_repose)),
                _ => None,
            },
            #[cfg(feature = "six-dof")]
            rigid: match shot.model {
                Model::SixDegreesOfFreedom(launch) => {
                    shot.projectile.spin.as_ref().map(|spin| (spin, launch))
                }
                _ => None,
            },
            #[cfg(feature = "six-dof")]
            axis_length_error: 0.0,
            gravity: match shot.gravity {
                Gravity::Constant(g) => SolverGravity::Constant(g.meters_per_second_squared()),
                Gravity::Normal(g) => SolverGravity::Normal(g.field()),
            },
            steps: 0,
        }
    }

    /// The air and the magnitude of gravity (m/s²) at a state.
    ///
    /// With constant gravity the atmosphere is evaluated at the muzzle
    /// altitude plus y, the height above the muzzle's horizontal plane.
    ///
    /// With normal gravity, gravity is the WGS 84 normal gravity at the
    /// state's position (see [`NormalGravity`]) and the atmosphere is
    /// evaluated at the true height of that position: the muzzle altitude
    /// plus the change in ellipsoidal height from the muzzle, h(P) − h₀,
    /// which includes the earth's curvature (about x²/2R along the
    /// horizontal plane). Derivation: the atmosphere models take the
    /// altitude above mean sea level, which at P is h(P) − N(P), the
    /// ellipsoidal height less the geoid undulation N (see the
    /// [`gravity`](crate::gravity) module documentation). With N(P) taken
    /// equal to N at the muzzle, that is, the geoid parallel to the
    /// ellipsoid over the trajectory (the error, N(P) − N(muzzle), is not
    /// modelled), this is
    /// (h₀ − N(muzzle)) + (h(P) − h₀) = muzzle altitude + (h(P) − h₀). The
    /// height is found once and also serves the range check of the gravity
    /// field. Its rounding error (measured at most 2.3 × 10⁻⁹ m along a
    /// 2 km path) changes the density by about 2 × 10⁻¹³ relative.
    fn environment(&self, s: &State) -> Result<(Air, f64), Error> {
        match &self.gravity {
            SolverGravity::Constant(g) => Ok((
                self.shot
                    .atmosphere
                    .air_at(self.shot.muzzle_altitude + Length::from_meters(s.y))?,
                *g,
            )),
            SolverGravity::Normal(field) => {
                let point = field.at(s.x, s.y, s.z)?;
                let air = self
                    .shot
                    .atmosphere
                    .air_at(self.shot.muzzle_altitude + Length::from_meters(point.height_change))?;
                Ok((air, point.magnitude))
            }
        }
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
        let (air, gravity) = self.environment(s)?;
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
        let mut rate = State {
            x: s.vx,
            y: s.vy,
            z: s.vz,
            vx: -k * ux,
            vy: -k * uy - gravity,
            vz: -k * uz,
            spin: 0.0,
            #[cfg(feature = "six-dof")]
            axis: [0.0; 3],
            #[cfg(feature = "six-dof")]
            momentum: [0.0; 3],
        };
        if let Some([ox, oy, oz]) = self.rotation {
            // Coriolis acceleration Λ = −2 Ω × V with V relative to the
            // ground; component by component this is McCoy (8.27).
            rate.vx += -2.0 * (oy * s.vz - oz * s.vy);
            rate.vy += -2.0 * (oz * s.vx - ox * s.vz);
            rate.vz += -2.0 * (ox * s.vy - oy * s.vx);
        }
        if let Some(spin) = self.spin {
            // McCoy (10.39) without fin cant, at the local air and Mach.
            rate.spin = spin.spin_acceleration(
                air.density.kilograms_per_cubic_meter(),
                airspeed,
                mach,
                s.spin,
            )?;
        }
        if let Some(repose) = self.repose(s, regime, &air, [ux, uy, uz], mach, gravity)? {
            // McCoy (9.59): the lift, Magnus force and yaw drag due to the
            // yaw of repose, added to the point-mass terms.
            rate.vx += repose.acceleration[0];
            rate.vy += repose.acceleration[1];
            rate.vz += repose.acceleration[2];
        }
        #[cfg(feature = "six-dof")]
        if let Some((properties, _)) = self.rigid {
            // McCoy (9.7)–(9.9): the remaining aerodynamic forces, and the
            // rates of the axis and of the angular momentum.
            let rigid = six_dof::rates(
                properties,
                &six_dof::RigidInputs {
                    density: air.density.kilograms_per_cubic_meter(),
                    mach,
                    air_velocity: [ux, uy, uz],
                    axis: s.axis,
                    momentum: s.momentum,
                    rotation: self.rotation.unwrap_or([0.0; 3]),
                },
            )?;
            rate.vx += rigid.acceleration[0];
            rate.vy += rigid.acceleration[1];
            rate.vz += rigid.acceleration[2];
            rate.axis = rigid.axis;
            rate.momentum = rigid.momentum;
        }
        Ok(rate)
    }

    /// The yaw of repose at a state, with the modified point-mass model
    /// (see [`modified`]); `None` with the point-mass model or where it
    /// does not exist. `gravity` is the magnitude of gravity at the state,
    /// m/s².
    fn repose(
        &self,
        s: &State,
        regime: &Regime,
        air: &Air,
        air_velocity: [f64; 3],
        mach: f64,
        gravity: f64,
    ) -> Result<Option<modified::Repose>, Error> {
        let Some((spin, variant)) = self.modified else {
            return Ok(None);
        };
        // G⃗ = g⃗ + Λ⃗ + Ω⃗ × v⃗ − dW⃗/dt: the non-aerodynamic part of the
        // inertial turning of v⃗ (see [`modified`]), and the inertial spin
        // p + Ω⃗·i of the gyroscopic term.
        let mut forcing = [0.0, -gravity, 0.0];
        let mut gyroscopic_spin = s.spin;
        if let Some([ox, oy, oz]) = self.rotation {
            forcing[0] += -2.0 * (oy * s.vz - oz * s.vy);
            forcing[1] += -2.0 * (oz * s.vx - ox * s.vz);
            forcing[2] += -2.0 * (ox * s.vy - oy * s.vx);
            let [ux, uy, uz] = air_velocity;
            forcing[0] += oy * uz - oz * uy;
            forcing[1] += oz * ux - ox * uz;
            forcing[2] += ox * uy - oy * ux;
            let speed = libm::sqrt(ux * ux + uy * uy + uz * uz);
            if speed > 0.0 {
                gyroscopic_spin += (ox * ux + oy * uy + oz * uz) / speed;
            }
        }
        let w = self.shot.wind.wind_rate(
            Self::wind_range(s, regime),
            Length::from_meters(s.y),
            Velocity::from_meters_per_second(s.vx),
            Velocity::from_meters_per_second(s.vy),
        )?;
        forcing[0] -= w.downrange.meters_per_second_squared();
        forcing[1] -= w.vertical.meters_per_second_squared();
        forcing[2] -= w.crossrange.meters_per_second_squared();
        modified::yaw_of_repose(
            spin,
            variant,
            &modified::ReposeInputs {
                density: air.density.kilograms_per_cubic_meter(),
                mach,
                air_velocity,
                spin: s.spin,
                gyroscopic_spin,
                forcing,
                limit: self.shot.yaw_of_repose_limit.radians(),
            },
        )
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
            spin: (k1.spin + 2.0 * k2.spin + 2.0 * k3.spin + k4.spin) / 6.0,
            #[cfg(feature = "six-dof")]
            axis: weighted3(&k1.axis, &k2.axis, &k3.axis, &k4.axis),
            #[cfg(feature = "six-dof")]
            momentum: weighted3(&k1.momentum, &k2.momentum, &k3.momentum, &k4.momentum),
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
        let (air, gravity) = self.environment(s)?;
        let airspeed = self.airspeed(s, regime)?;
        let speed = libm::sqrt(s.vx * s.vx + s.vy * s.vy + s.vz * s.vz);
        let energy = self
            .shot
            .projectile
            .mass
            .map(|m| Energy::from_joules(0.5 * m.kilograms() * speed * speed));
        let d = self.frame.sight_to(s);
        let mach = airspeed / air.speed_of_sound.meters_per_second();
        let (spin_rate, gyroscopic_stability, dynamic_stability) =
            self.stability_at(s, &air, airspeed, mach, regime)?;
        let air_velocity = {
            let (ux, uy, uz) = self.relative_velocity(s, regime)?;
            [ux, uy, uz]
        };
        let (yaw_of_repose, yaw_of_repose_vertical, yaw_of_repose_horizontal) =
            match self.repose(s, regime, &air, air_velocity, mach, gravity)? {
                Some(repose) => repose_angles(&repose.yaw, &air_velocity),
                None => (None, None, None),
            };
        #[cfg(feature = "six-dof")]
        let rigid = self.rigid.map(|(properties, _)| {
            let rotation = self.rotation.unwrap_or([0.0; 3]);
            let w = six_dof::angular_velocity(properties, &s.axis, &s.momentum, &rotation);
            (
                six_dof::attitude(&s.axis, &air_velocity),
                [
                    AngularVelocity::from_radians_per_second(w[0]),
                    AngularVelocity::from_radians_per_second(w[1]),
                    AngularVelocity::from_radians_per_second(w[2]),
                ],
            )
        });
        Ok(TrajectoryPoint {
            range: Length::from_meters(range),
            horizontal_range: Length::from_meters(s.x),
            time: Time::from_seconds(t),
            height: Length::from_meters(s.y),
            height_above_line_of_sight: Length::from_meters(dot(&d, &self.frame.up)),
            windage: Length::from_meters(dot(&d, &self.frame.right)),
            velocity: Velocity::from_meters_per_second(speed),
            airspeed: Velocity::from_meters_per_second(airspeed),
            mach,
            energy,
            spin_rate,
            gyroscopic_stability,
            dynamic_stability,
            yaw_of_repose,
            yaw_of_repose_vertical,
            yaw_of_repose_horizontal,
            #[cfg(feature = "six-dof")]
            angle_of_attack: rigid.and_then(|((total, _, _), _)| total),
            #[cfg(feature = "six-dof")]
            angle_of_attack_vertical: rigid.and_then(|((_, vertical, _), _)| vertical),
            #[cfg(feature = "six-dof")]
            angle_of_attack_horizontal: rigid.and_then(|((_, _, horizontal), _)| horizontal),
            #[cfg(feature = "six-dof")]
            axis: rigid.map(|_| s.axis),
            #[cfg(feature = "six-dof")]
            angular_velocity: rigid.map(|(_, w)| w),
            #[cfg(feature = "six-dof")]
            axis_length_error: rigid.map(|_| self.axis_length_error),
        })
    }

    /// The spin rate and the stability factors of the linear theory at a
    /// state, each when its data are given (see [`TrajectoryPoint`]). The
    /// drag coefficient of the projectile is C_D,ref(M) m/(C d²).
    #[allow(clippy::type_complexity)]
    fn stability_at(
        &self,
        s: &State,
        air: &Air,
        airspeed: f64,
        mach: f64,
        regime: &Regime,
    ) -> Result<(Option<AngularVelocity>, Option<f64>, Option<f64>), Error> {
        let Some(properties) = self.shot.projectile.spin.as_ref() else {
            return Ok((None, None, None));
        };
        let spin_rate = self
            .spin_rate(s)
            .map(AngularVelocity::from_radians_per_second);
        if air.density.kilograms_per_cubic_meter() <= 0.0 {
            return Ok((spin_rate, None, None));
        }
        let d = properties.diameter().meters();
        let c = self
            .shot
            .projectile
            .ballistic_coefficient
            .value(regime.band)?;
        let drag = self.shot.projectile.drag.drag_coefficient(mach)?
            * properties.mass().kilograms()
            / (c * d * d);
        let (axial, transverse) = properties.inertia_factors();
        let density_factor = properties.density_factor(air.density);
        // S_g = P²/(4M) needs only the spin rate and C_Mα. It is absent where
        // the C_Mα table does not cover the Mach number or C_Mα is zero.
        let gyroscopic = match (spin_rate, properties.overturning_moment()) {
            (Some(p), Some(table)) => match covered(table.coefficient(mach))? {
                Some(overturning) => {
                    let ratio = p.radians_per_second() * d / airspeed;
                    let big_p = (transverse / axial) * ratio;
                    let big_m = transverse * density_factor * overturning;
                    (big_m != 0.0).then(|| big_p * big_p / (4.0 * big_m))
                }
                None => None,
            },
            _ => None,
        };
        // S_d = 2T/H needs C_Lα, C_Mq + C_Mα̇, C_Mpα and C_D, not the spin
        // rate. It is absent where one of the tables does not cover the
        // Mach number or H is zero.
        let dynamic = match (
            properties.lift_force(),
            properties.pitch_damping(),
            properties.magnus_moment(),
        ) {
            (Some(lift), Some(damping), Some(magnus)) => {
                match (
                    covered(lift.coefficient(mach))?,
                    covered(damping.coefficient(mach))?,
                    covered(magnus.coefficient(mach))?,
                ) {
                    (Some(lift_force), Some(pitch_damping), Some(magnus_moment)) => {
                        let coefficients = AerodynamicCoefficients::default()
                            .with_drag(drag)
                            .with_lift_force(lift_force)
                            .with_pitch_damping(pitch_damping)
                            .with_magnus_moment(magnus_moment);
                        let (h, t) = damping_and_magnus_lift_terms(
                            density_factor,
                            axial,
                            transverse,
                            &coefficients,
                        );
                        (h != 0.0).then(|| 2.0 * t / h)
                    }
                    _ => None,
                }
            }
            _ => None,
        };
        Ok((spin_rate, gyroscopic, dynamic))
    }

    /// The spin rate at a state, when it is known: integrated (with a spin
    /// damping table) or, with the six-degree-of-freedom model, from h⃗ and
    /// x⃗.
    fn spin_rate(&self, s: &State) -> Option<f64> {
        #[cfg(feature = "six-dof")]
        if let Some((properties, _)) = self.rigid {
            return Some(six_dof::spin_rate(
                properties,
                &s.axis,
                &s.momentum,
                &self.rotation.unwrap_or([0.0; 3]),
            ));
        }
        self.spin.map(|_| s.spin)
    }

    /// Records the departure of the axis from unit length at an accepted
    /// state (six-degree-of-freedom model).
    #[cfg(feature = "six-dof")]
    fn track(&mut self, s: &State) {
        if self.rigid.is_some() {
            let e = libm::fabs(six_dof::dot(&s.axis, &s.axis) - 1.0);
            self.axis_length_error = libm::fmax(self.axis_length_error, e);
        }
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

    /// The wind model's previous discontinuity, which must be strictly
    /// less than `before` (see [`WindModel::previous_discontinuity`]); a
    /// model that breaks this would leave the solver changing intervals
    /// without moving.
    fn previous_wind_discontinuity(&self, before: f64) -> Result<f64, Error> {
        let previous = self
            .shot
            .wind
            .previous_discontinuity(Length::from_meters(before))
            .map_or(f64::NEG_INFINITY, Length::meters);
        if previous < before {
            Ok(previous)
        } else {
            Err(Error::InvalidParameter {
                parameter: "previous wind discontinuity",
                value: previous,
                expected: "a horizontal range strictly less than the one it is asked for (m)",
            })
        }
    }

    /// The wind model's next discontinuity, which must be strictly greater
    /// than `after` (see [`WindModel::next_discontinuity`]).
    fn next_wind_discontinuity(&self, after: f64) -> Result<f64, Error> {
        let next = self
            .shot
            .wind
            .next_discontinuity(Length::from_meters(after))
            .map_or(f64::INFINITY, Length::meters);
        if next > after {
            Ok(next)
        } else {
            Err(Error::InvalidParameter {
                parameter: "next wind discontinuity",
                value: next,
                expected: "a horizontal range strictly greater than the one it is asked for (m)",
            })
        }
    }

    /// The wind interval [`wind_from`, `wind_to`), with the band of the
    /// airspeed at `s` in its wind (found afresh because the airspeed jumps
    /// with the wind).
    fn interval(&self, s: &State, wind_from: f64, wind_to: f64) -> Result<Regime, Error> {
        let mut regime = Regime {
            band: 0,
            wind_from,
            wind_to,
        };
        regime.band = self
            .shot
            .projectile
            .ballistic_coefficient
            .band_of(self.airspeed(s, &regime)?);
        Ok(regime)
    }

    /// The wind interval on the other side of the discontinuity b = x that
    /// bounds `regime`.
    fn across(&self, s: &State, regime: &Regime) -> Result<Regime, Error> {
        if exactly_at(s.x, regime.wind_to) {
            self.interval(s, s.x, self.next_wind_discontinuity(s.x)?)
        } else {
            self.interval(s, self.previous_wind_discontinuity(s.x)?, s.x)
        }
    }

    /// The launch direction: the bore direction, turned by the
    /// aerodynamic jump when it is switched on (see the
    /// [module documentation](self)).
    fn launch_direction(&self) -> Result<[f64; 3], Error> {
        if !self.shot.aerodynamic_jump {
            return Ok(self.bore);
        }
        let spin = self
            .shot
            .projectile
            .spin
            .as_ref()
            .ok_or(Error::MissingProjectileData {
                data: "spin properties (for the aerodynamic jump)",
            })?;
        let muzzle = State::origin();
        let (air, _) = self.environment(&muzzle)?;
        let w = self
            .shot
            .wind
            .wind_at(Length::from_meters(0.0), Length::from_meters(0.0))?;
        let wind = [
            w.downrange.meters_per_second(),
            w.vertical.meters_per_second(),
            w.crossrange.meters_per_second(),
        ];
        let v0 = self.shot.muzzle_velocity.meters_per_second();
        let relative = [
            v0 * self.bore[0] - wind[0],
            v0 * self.bore[1] - wind[1],
            v0 * self.bore[2] - wind[2],
        ];
        let airspeed = libm::sqrt(dot(&relative, &relative));
        let jump = aerodynamic_jump(
            spin,
            &MuzzleConditions {
                muzzle_velocity: self.shot.muzzle_velocity,
                mach: airspeed / air.speed_of_sound.meters_per_second(),
                density: air.density,
                crosswind: Velocity::from_meters_per_second(dot(&wind, &self.bore_right)),
                vertical_wind: Velocity::from_meters_per_second(dot(&wind, &self.bore_up)),
            },
        )?;
        let (tv, th) = (jump.vertical.tan(), jump.horizontal.tan());
        let turned = [
            self.bore[0] + tv * self.bore_up[0] + th * self.bore_right[0],
            self.bore[1] + tv * self.bore_up[1] + th * self.bore_right[1],
            self.bore[2] + tv * self.bore_up[2] + th * self.bore_right[2],
        ];
        let length = libm::sqrt(dot(&turned, &turned));
        Ok([turned[0] / length, turned[1] / length, turned[2] / length])
    }

    fn run(&mut self, ranges: &[Length]) -> Result<Vec<TrajectoryPoint>, Error> {
        let v0 = self.shot.muzzle_velocity.meters_per_second();
        let launch = self.launch_direction()?;
        let mut s = State {
            vx: v0 * launch[0],
            vy: v0 * launch[1],
            vz: v0 * launch[2],
            spin: self.spin.map_or(0.0, |p| {
                p.twist()
                    .spin_rate(self.shot.muzzle_velocity)
                    .radians_per_second()
            }),
            ..State::origin()
        };
        #[cfg(feature = "six-dof")]
        if let Some((properties, launch_state)) = self.rigid {
            // McCoy (9.21)–(9.31): the axis and angular momentum at the
            // muzzle, from the bore (the launch direction: the aerodynamic
            // jump option is refused with this model).
            let p0 = properties
                .twist()
                .spin_rate(self.shot.muzzle_velocity)
                .radians_per_second();
            let (axis, momentum) = six_dof::initial_conditions(
                properties,
                &launch_state,
                &launch,
                p0,
                &self.rotation.unwrap_or([0.0; 3]),
            )?;
            s.axis = axis;
            s.momentum = momentum;
            self.track(&s);
        }
        let mut t = 0.0_f64;
        let bc = &self.shot.projectile.ballistic_coefficient;
        // The wind interval [wind_from, wind_to) containing the muzzle.
        let mut regime = Regime {
            band: 0,
            wind_from: self.previous_wind_discontinuity(f64::from_bits(1))?,
            wind_to: self.next_wind_discontinuity(s.x)?,
        };
        regime.band = bc.band_of(self.airspeed(&s, &regime)?);
        let mut h = match self.shot.integrator {
            Integrator::FixedRungeKutta4 { step } => step.seconds(),
            Integrator::AdaptiveRungeKutta4(_) => 1e-4,
        };

        // Whether the interval has been switched at the current state by a
        // step without first-order horizontal motion (see below); at most
        // one such switch is made per state.
        let mut switched = false;
        let mut out = Vec::with_capacity(ranges.len());
        let mut targets = ranges.iter().map(|r| r.meters()).peekable();
        // A requested range of zero is the muzzle (the sight lies on the
        // normal to the line of sight through the muzzle).
        if targets.peek().is_some_and(|&x| x <= 0.0) {
            out.push(self.point(&s, t, 0.0, &regime)?);
            targets.next();
        }

        while let Some(&target) = targets.peek() {
            // Direction of horizontal motion at the start of the step (see
            // `horizontal_direction`; it differs from the sign of V_x only
            // when V_x is exactly zero). On a wind discontinuity with V_x
            // exactly zero the interval is chosen here, once, from the winds
            // on both sides (see `interval_on_boundary`), and the checks
            // below then leave it unchanged; every other interval change
            // below needs V_x of the same sign as the change or x strictly
            // outside the interval, so the changes at one state move one
            // way and end. Each pass through the loop therefore either
            // changes the interval a bounded number of times, reports a
            // range, or takes a counted step (a step redone in the other
            // interval below is counted, and is redone at most once per
            // state).
            let direction = if s.vx == 0.0
                && (exactly_at(s.x, regime.wind_to) || exactly_at(s.x, regime.wind_from))
            {
                let (side, direction) = self.interval_on_boundary(&s, t, &regime)?;
                regime = side;
                direction
            } else {
                self.horizontal_direction(&s, &regime)?
            };
            // At or past a wind discontinuity in the direction of motion:
            // enter the next interval (the band is found afresh because the
            // air-relative velocity jumps with the wind).
            if s.x >= regime.wind_to && (s.x > regime.wind_to || direction > 0.0) {
                regime.wind_from = regime.wind_to;
                regime.wind_to = self.next_wind_discontinuity(regime.wind_to)?;
                regime.band = bc.band_of(self.airspeed(&s, &regime)?);
                continue;
            }
            if s.x <= regime.wind_from && (s.x < regime.wind_from || direction < 0.0) {
                regime.wind_to = regime.wind_from;
                regime.wind_from = self.previous_wind_discontinuity(regime.wind_from)?;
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
            // A step that starts at V_x = 0 is not cut: its direction is
            // that of dV_x/dt, and a root of V_x at its start cannot be
            // bracketed. A second sign change of V_x within one step (back
            // to the starting sign) is not seen either; that needs V_x to
            // pass through zero twice within one step, which the error
            // control's step length makes negligible except at a turning
            // point exactly at a step's start. The signs are compared
            // directly: the product V_x(0) V_x(h) can underflow to zero
            // when V_x(0) is tiny (as just after such a cut).
            let has_boundaries = regime.wind_from.is_finite() || regime.wind_to.is_finite();
            let reversed = if s.vx > 0.0 {
                candidate.vx <= 0.0
            } else {
                candidate.vx >= 0.0
            };
            if has_boundaries && s.vx != 0.0 && reversed {
                let sign = if s.vx > 0.0 { 1.0 } else { -1.0 };
                let h_cut = self.locate(&s, t, 0.0, h_taken, &regime, |st| Ok(-sign * st.vx))?;
                candidate = self.propagate(&s, h_cut, &regime)?;
                // Land exactly on V_x = 0 (a change within the event
                // tolerance), as on a range or a wind discontinuity, so that
                // the next step's direction comes from dV_x/dt. A residual
                // V_x of either sign, however small, would otherwise give
                // the direction, and one of the wrong sign makes the next
                // step reverse at once, with a cut of vanishing length.
                candidate.vx = 0.0;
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
            // The direction in which the step can cross a wind boundary.
            // With no first-order horizontal motion (V_x = dV_x/dt = 0) x
            // moves only through higher-order terms, and the step's own
            // displacement gives the direction. If that carries x off the
            // boundary it starts on, the step was taken with the wind of
            // the interval being left, and is redone with the other.
            let crossing = if direction != 0.0 {
                direction
            } else {
                direction_of_motion(candidate.x - s.x, 0.0)
            };
            if direction == 0.0
                && ((crossing > 0.0 && exactly_at(s.x, regime.wind_to))
                    || (crossing < 0.0 && exactly_at(s.x, regime.wind_from)))
            {
                // Redo the step with the wind across the boundary. If x
                // moves the same way there (or not at all), the motion into
                // that interval is consistent with its own wind: continue
                // in it, once for this state. If it moves back, each side's
                // wind moves the projectile toward the other.
                let other = self.across(&s, &regime)?;
                let moved = self.propagate(&s, h_taken, &other)?;
                if switched || direction_of_motion(moved.x - s.x, 0.0) * crossing < 0.0 {
                    return Err(Error::WindBoundarySliding {
                        horizontal_range_m: s.x,
                        time_s: t,
                    });
                }
                regime = other;
                switched = true;
                continue;
            }
            if crossing > 0.0 && candidate.x >= regime.wind_to {
                let boundary = regime.wind_to;
                let h_star = self.locate_to(
                    &s,
                    t,
                    0.0,
                    h_taken,
                    &regime,
                    Some(wind_landing_tolerance(s.x, candidate.x, boundary)),
                    |st| Ok(st.x - boundary),
                )?;
                if earliest.as_ref().is_none_or(|(h_r, _)| h_star < *h_r) {
                    // The resolution of other events in this step (the
                    // bracket's scale is the larger distance of the step's
                    // ends from the boundary).
                    let scale = libm::fmax(
                        libm::fabs(s.x - boundary),
                        libm::fabs(candidate.x - boundary),
                    );
                    earliest = Some((
                        h_star,
                        Event::Wind {
                            boundary,
                            resolution: event_tolerance(scale),
                        },
                    ));
                }
            }
            if crossing < 0.0 && candidate.x < regime.wind_from {
                let boundary = regime.wind_from;
                let h_star = self.locate_to(
                    &s,
                    t,
                    0.0,
                    h_taken,
                    &regime,
                    Some(wind_landing_tolerance(s.x, candidate.x, boundary)),
                    |st| Ok(boundary - st.x),
                )?;
                if earliest.as_ref().is_none_or(|(h_r, _)| h_star < *h_r) {
                    let scale = libm::fmax(
                        libm::fabs(s.x - boundary),
                        libm::fabs(candidate.x - boundary),
                    );
                    earliest = Some((
                        h_star,
                        Event::Wind {
                            boundary,
                            resolution: event_tolerance(scale),
                        },
                    ));
                }
            }

            let Some((h_star, event)) = earliest else {
                if turned {
                    return Err(Error::NotMovingDownrange {
                        range_m: self.frame.range(&candidate),
                    });
                }
                s = candidate;
                switched = false;
                #[cfg(feature = "six-dof")]
                self.track(&s);
                t += h_taken;
                h = h_next;
                continue;
            };
            s = self.propagate(&s, h_star, &regime)?;
            switched = false;
            #[cfg(feature = "six-dof")]
            self.track(&s);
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
                Event::Wind {
                    boundary,
                    resolution,
                } => {
                    // Land exactly on the boundary; the interval is changed
                    // at the top of the loop, in the direction of motion.
                    s.x = boundary;
                    self.check_not_held(&s, t, &regime, resolution)?;
                }
            }
            h = h_next;
        }
        Ok(out)
    }

    /// Direction of horizontal motion (+1 downrange, −1 back, 0 none) at
    /// the start of a step in the wind interval of `regime`: the sign of
    /// V_x, or, when V_x is exactly zero, the sign of dV_x/dt, which then
    /// gives the sign of V_x over the start of the step
    /// (V_x(h) = h dV_x/dt + O(h²)). Used to decide which wind boundary the
    /// step can reach. When both vanish (no horizontal motion to first
    /// order) it returns 0, and the step's displacement decides instead.
    fn horizontal_direction(&self, s: &State, regime: &Regime) -> Result<f64, Error> {
        if s.vx != 0.0 {
            return Ok(direction_of_motion(s.vx, 0.0));
        }
        let acceleration = self.derivative(s, regime)?.vx;
        Ok(direction_of_motion(s.vx, acceleration))
    }

    /// The wind interval to continue in, and the direction of horizontal
    /// motion in it, for a state exactly on the wind discontinuity
    /// b = x that bounds `regime`, with V_x exactly zero. The direction is
    /// that of dV_x/dt, which depends on the wind, so it is found with the
    /// wind on each side: d₋ behind b (x < b) and d₊ ahead of it (x ≥ b).
    /// A side is consistent if its own dynamics keep the projectile in it
    /// (d₋ < 0, d₊ > 0).
    ///
    /// - d₋ > 0 and d₊ < 0 (each side pushes the projectile into the
    ///   other): the motion would slide along the discontinuity, which the
    ///   piecewise wind does not define; [`Error::WindBoundarySliding`].
    /// - d₋ < 0 and d₊ > 0 (each side consistent): the equations then have
    ///   more than one solution (the projectile may leave on either side).
    ///   It stays in the interval it is in, which is consistent and keeps
    ///   the wind it has been integrated with; at the muzzle that is the
    ///   interval the wind model assigns to the muzzle's range (the one
    ///   ahead of a discontinuity there).
    /// - Otherwise not both signs are present: it leaves toward the side
    ///   given by the nonzero direction (both, if both are nonzero). The
    ///   other side has the same direction (and so is left at once) or none
    ///   to first order.
    /// - d₋ = d₊ = 0: it stays in its interval.
    ///
    /// The returned direction is the chosen side's own, so the interval
    /// checks at the top of the step loop leave the choice unchanged.
    fn interval_on_boundary(
        &self,
        s: &State,
        t: f64,
        regime: &Regime,
    ) -> Result<(Regime, f64), Error> {
        let b = s.x;
        let current_is_behind = exactly_at(b, regime.wind_to);
        let other = self.across(s, regime)?;
        let (behind, ahead) = if current_is_behind {
            (*regime, other)
        } else {
            (other, *regime)
        };
        let d_behind = self.horizontal_direction(s, &behind)?;
        let d_ahead = self.horizontal_direction(s, &ahead)?;
        if d_behind > 0.0 && d_ahead < 0.0 {
            return Err(Error::WindBoundarySliding {
                horizontal_range_m: b,
                time_s: t,
            });
        }
        // Diverging, or no first-order motion on either side: stay.
        // Otherwise the nonzero direction(s) agree and give the side.
        let stay = (d_behind < 0.0 && d_ahead > 0.0) || (d_behind == 0.0 && d_ahead == 0.0);
        let go_ahead = if stay {
            !current_is_behind
        } else {
            d_behind > 0.0 || d_ahead > 0.0
        };
        Ok(if go_ahead {
            (ahead, d_ahead)
        } else {
            (behind, d_behind)
        })
    }

    /// After landing on the wind discontinuity b = x that bounds `regime`
    /// (the interval being left), returns [`Error::WindBoundarySliding`]
    /// if the projectile is held on b at the resolution of events,
    /// `resolution` ([`event_tolerance`]: 1e-13 m, or 1e-13 of the step's
    /// distance from b beyond 1 m, as for requested ranges): the wind of
    /// the interval entered turns it back within that distance and the wind
    /// of the interval left pushes it toward b again.
    ///
    /// Derivation: entering with horizontal speed v against a deceleration
    /// of magnitude a (the entered side's dV_x/dt at b), the projectile
    /// stops after d = v²/(2a) and returns to b after 2v/a = 2√(2d/a). If
    /// the other side pushes it back across, it oscillates about b, and
    /// following that takes steps of order √(d/a), whose number per unit
    /// time grows without limit as d → 0 while the excursions vanish: the
    /// limit is the sliding motion of the zero-speed case (see
    /// `interval_on_boundary`), which the piecewise wind does not define.
    /// Excursions no larger than the resolution are treated as that limit;
    /// larger ones are integrated.
    fn check_not_held(
        &self,
        s: &State,
        t: f64,
        regime: &Regime,
        resolution: f64,
    ) -> Result<(), Error> {
        // +1 if the interval entered lies ahead of b, −1 if behind. The
        // signs are compared as products of ±1 and 0.
        let into = if exactly_at(s.x, regime.wind_to) {
            1.0
        } else {
            -1.0
        };
        if direction_of_motion(s.vx, 0.0) * into <= 0.0 {
            return Ok(());
        }
        let entered = self.across(s, regime)?;
        let a_in = self.derivative(s, &entered)?.vx;
        let a_out = self.derivative(s, regime)?.vx;
        let held = direction_of_motion(a_in, 0.0) * into < 0.0
            && direction_of_motion(a_out, 0.0) * into > 0.0
            && s.vx * s.vx <= 2.0 * libm::fabs(a_in) * resolution;
        if held {
            return Err(Error::WindBoundarySliding {
                horizontal_range_m: s.x,
                time_s: t,
            });
        }
        Ok(())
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
            Integrator::AdaptiveRungeKutta4(_) => {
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
            Integrator::AdaptiveRungeKutta4(tolerances) => {
                let relative_tolerance = tolerances.relative;
                let atol_p = tolerances.position.meters();
                let atol_v = tolerances.velocity.meters_per_second();
                let atol_s = tolerances.spin.radians_per_second();
                #[cfg(feature = "six-dof")]
                let (atol_axis, atol_momentum) = (
                    tolerances.axis,
                    tolerances.angular_momentum.radians_per_second(),
                );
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
                    let tolerances = [atol_p, atol_p, atol_p, atol_v, atol_v, atol_v, atol_s];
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
                    #[cfg(feature = "six-dof")]
                    if self.rigid.is_some() {
                        let pairs = half
                            .axis
                            .iter()
                            .zip(full.axis.iter())
                            .zip(s.axis.iter())
                            .map(|((a, b), y0)| (*a, *b, *y0, atol_axis))
                            .chain(
                                half.momentum
                                    .iter()
                                    .zip(full.momentum.iter())
                                    .zip(s.momentum.iter())
                                    .map(|((a, b), y0)| (*a, *b, *y0, atol_momentum)),
                            );
                        for (a, b, y0, atol) in pairs {
                            let scale = atol
                                + relative_tolerance * libm::fmax(libm::fabs(a), libm::fabs(y0));
                            let e = libm::fabs(a - b) / 15.0 / scale;
                            norm = libm::fmax(norm, e);
                        }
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
    ///
    /// The iteration stops when |g| is within [`event_tolerance`] of zero
    /// for the bracket's scale, or when the bracket has shrunk to a few
    /// rounding units of the step length.
    fn locate(
        &self,
        s: &State,
        t: f64,
        a0: f64,
        b0: f64,
        regime: &Regime,
        g: impl Fn(&State) -> Result<f64, Error>,
    ) -> Result<f64, Error> {
        self.locate_to(s, t, a0, b0, regime, None, g)
    }

    /// As [`Self::locate`], but stopping when |g| ≤ `tolerance` if one is
    /// given (instead of [`event_tolerance`] of the bracket's scale, the
    /// larger |g| at its ends).
    #[allow(clippy::too_many_arguments)]
    fn locate_to(
        &self,
        s: &State,
        t: f64,
        a0: f64,
        b0: f64,
        regime: &Regime,
        tolerance: Option<f64>,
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
        let tolerance = tolerance
            .unwrap_or_else(|| event_tolerance(libm::fmax(libm::fabs(ga), libm::fabs(gb))));
        let mut side = 0_i8;
        for _ in 0..200 {
            let c = ((a * gb - b * ga) / (gb - ga)).clamp(a, b);
            let gc = eval(c)?;
            if !gc.is_finite() {
                return Err(Error::EventNotConverged { time_s: t });
            }
            if libm::fabs(gc) <= tolerance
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

/// The tolerance on |g| to which `locate` finds an event, for a bracket
/// whose larger |g| is `scale`: 1e-13 in the unit of g (m for ranges and
/// wind discontinuities), or 1e-13 of the bracket's scale when that exceeds
/// one unit. It is far below any physically meaningful length or speed and
/// a few hundred ulps of x at 1 km.
fn event_tolerance(scale: f64) -> f64 {
    1e-13 * libm::fmax(scale, 1.0)
}

/// The tolerance on |x − b| to which a wind discontinuity b is landed on
/// by a step from horizontal range `start` whose end is `end`: 1e-13 of
/// the distance |start − b| still to go, but at least four rounding units
/// of b and at least 1e-26 m (1e-13 of the 1e-13 m resolution below which
/// an oscillation about b is not followed, see `check_not_held`), and
/// never more than [`event_tolerance`] of the step (the tolerance of other
/// events). Landing moves x onto b; with a tolerance
/// relative to the distance to go, a projectile oscillating about b with
/// excursions far smaller than 1e-13 m (or crossing discontinuities that
/// close together) is moved by a negligible fraction of each excursion.
/// With the absolute 1e-13 m of other events, or a tolerance relative to
/// a long step's overshoot, each landing could move x by a sizable part
/// of an excursion, and over thousands of crossings that can carry the
/// projectile across a discontinuity it does not reach.
fn wind_landing_tolerance(start: f64, end: f64, boundary: f64) -> f64 {
    let relative = libm::fmax(
        libm::fmax(1e-13 * libm::fabs(start - boundary), 1e-26),
        4.0 * f64::EPSILON * libm::fabs(boundary),
    );
    let scale = libm::fmax(libm::fabs(start - boundary), libm::fabs(end - boundary));
    libm::fmin(relative, event_tolerance(scale))
}

/// Whether `x` is exactly the wind discontinuity `boundary`. Exact
/// equality is intended: the solver lands on a discontinuity by assigning
/// it to x, and only a state placed there exactly is treated as on it.
#[allow(clippy::float_cmp)]
fn exactly_at(x: f64, boundary: f64) -> bool {
    x == boundary
}

/// Sign of a coordinate's motion over the start of a step from its rate
/// `velocity` and the rate of that rate `acceleration`: the sign of the
/// velocity, or, when it is exactly zero, the sign of the acceleration
/// (x(h) − x(0) = v h + a h²/2 + O(h³)); 0 when both are zero.
fn direction_of_motion(velocity: f64, acceleration: f64) -> f64 {
    let leading = if velocity != 0.0 {
        velocity
    } else {
        acceleration
    };
    if leading > 0.0 {
        1.0
    } else if leading < 0.0 {
        -1.0
    } else {
        0.0
    }
}

#[cfg(test)]
mod direction_tests {
    use super::direction_of_motion;

    #[test]
    fn velocity_decides_unless_it_is_exactly_zero() {
        assert_eq!(direction_of_motion(3.0, -100.0), 1.0);
        assert_eq!(direction_of_motion(-1e-300, 100.0), -1.0);
        assert_eq!(direction_of_motion(0.0, -2.0), -1.0);
        assert_eq!(direction_of_motion(0.0, 5e-300), 1.0);
        assert_eq!(direction_of_motion(-0.0, 0.0), 0.0);
        assert_eq!(direction_of_motion(0.0, f64::NAN), 0.0);
    }
}
