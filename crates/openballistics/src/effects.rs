// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Secondary effects that can be switched on for a shot: the rotation of
//! the earth (Coriolis acceleration) and the aerodynamic jump due to a
//! crosswind at the muzzle.
//!
//! Each is off by default and independent of the others; see
//! [`Shot::with_earth_rotation`](crate::trajectory::Shot::with_earth_rotation)
//! and
//! [`Shot::with_aerodynamic_jump`](crate::trajectory::Shot::with_aerodynamic_jump).

use core::f64::consts::FRAC_PI_2;

use crate::error::Error;
use crate::stability::SpinProperties;
use crate::units::{Angle, AngularVelocity, Density, Velocity};

/// The rotation of the earth for a shot: the latitude of the firing point
/// and the azimuth of the line of sight.
///
/// In the trajectory frame (x downrange along the azimuth of fire,
/// horizontal; y up; z to the right) the earth's angular velocity is
///
/// Ω = ω (cos L cos AZ, sin L, −cos L sin AZ),
///
/// with L the latitude (positive north) and AZ the azimuth of the line of
/// sight (its horizontal projection, the x axis), measured clockwise from
/// true north (the same convention as
/// [`Wind::from_compass`](crate::trajectory::Wind::from_compass)). The
/// trajectory adds the Coriolis acceleration Λ = −2 Ω × V, with V the
/// velocity relative to the ground; its components are McCoy, *Modern
/// Exterior Ballistics*, (8.27) term by term. The full rotation vector is
/// used at every elevation; no flat-fire approximation is made. The
/// centrifugal acceleration of the rotating earth is part of the local
/// effective gravity, which the caller supplies with
/// [`Shot::with_gravity`](crate::trajectory::Shot::with_gravity), as in
/// McCoy Ch. 8, or which is included in the WGS 84 normal gravity of
/// [`Shot::with_normal_gravity`](crate::trajectory::Shot::with_normal_gravity).
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "EarthRotationData", into = "EarthRotationData")
)]
pub struct EarthRotation {
    latitude: Angle,
    azimuth: Angle,
}

impl EarthRotation {
    /// The rotation rate of the earth, ω = 7.292 115 × 10⁻⁵ rad/s (a
    /// defining parameter of WGS 84: NIMA TR8350.2, 3rd ed., Table 3.1).
    /// The same constant is used by [`crate::gravity`].
    pub const ANGULAR_VELOCITY: AngularVelocity =
        AngularVelocity::from_radians_per_second(7.292_115e-5);

    /// The rotation of the earth at latitude `latitude` (positive north,
    /// from −90° to +90°) for a shot whose line of sight points toward
    /// `azimuth`: the azimuth of the line of sight (its horizontal
    /// projection, which is the x axis of the trajectory frame), clockwise
    /// from true north; any finite angle.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the latitude is not finite or
    /// beyond ±90°, or the azimuth is not finite.
    pub fn new(latitude: Angle, azimuth: Angle) -> Result<Self, Error> {
        let l = latitude.radians();
        if !(l.is_finite() && libm::fabs(l) <= FRAC_PI_2) {
            return Err(Error::InvalidParameter {
                parameter: "latitude",
                value: l,
                expected: "an angle from −90° to +90°, in radians",
            });
        }
        if !azimuth.is_finite() {
            return Err(Error::InvalidParameter {
                parameter: "azimuth",
                value: azimuth.radians(),
                expected: "a finite angle, in radians",
            });
        }
        Ok(Self { latitude, azimuth })
    }

    /// The latitude of the firing point.
    #[must_use]
    pub fn latitude(&self) -> Angle {
        self.latitude
    }

    /// The azimuth of the line of sight (horizontal projection), clockwise
    /// from true north.
    #[must_use]
    pub fn azimuth(&self) -> Angle {
        self.azimuth
    }

    /// Ω in the trajectory frame (x, y, z), rad/s.
    pub(crate) fn vector(&self) -> [f64; 3] {
        let w = Self::ANGULAR_VELOCITY.radians_per_second();
        let (sl, cl) = (self.latitude.sin(), self.latitude.cos());
        let (sa, ca) = (self.azimuth.sin(), self.azimuth.cos());
        [w * cl * ca, w * sl, -w * cl * sa]
    }
}

/// Serialized form of an [`EarthRotation`]; validated on deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct EarthRotationData {
    latitude: Angle,
    azimuth: Angle,
}

#[cfg(feature = "serde")]
impl TryFrom<EarthRotationData> for EarthRotation {
    type Error = Error;
    fn try_from(d: EarthRotationData) -> Result<Self, Error> {
        Self::new(d.latitude, d.azimuth)
    }
}

#[cfg(feature = "serde")]
impl From<EarthRotation> for EarthRotationData {
    fn from(r: EarthRotation) -> Self {
        Self {
            latitude: r.latitude,
            azimuth: r.azimuth,
        }
    }
}

/// The conditions at the muzzle that determine the aerodynamic jump.
///
/// Build it with [`MuzzleConditions::new`] and the `with_*` methods; more
/// conditions may be added in later versions.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct MuzzleConditions {
    /// Muzzle velocity V₀ (relative to the ground, along the bore).
    pub muzzle_velocity: Velocity,
    /// Mach number at the muzzle (airspeed over the speed of sound), at
    /// which the coefficients are taken.
    pub mach: f64,
    /// Air density at the muzzle.
    pub density: Density,
    /// Wind component perpendicular to the bore toward the rifle's right
    /// (positive: blowing from left to right).
    pub crosswind: Velocity,
    /// Wind component perpendicular to the bore toward the rifle's top
    /// (positive: blowing upward).
    pub vertical_wind: Velocity,
}

impl MuzzleConditions {
    /// Conditions with the given muzzle velocity, Mach number at the muzzle
    /// and air density, and no wind across the bore.
    #[must_use]
    pub fn new(muzzle_velocity: Velocity, mach: f64, density: Density) -> Self {
        Self {
            muzzle_velocity,
            mach,
            density,
            crosswind: Velocity::from_meters_per_second(0.0),
            vertical_wind: Velocity::from_meters_per_second(0.0),
        }
    }

    /// Sets the wind across the bore toward the rifle's right.
    #[must_use]
    pub fn with_crosswind(mut self, crosswind: Velocity) -> Self {
        self.crosswind = crosswind;
        self
    }

    /// Sets the wind across the bore toward the rifle's top.
    #[must_use]
    pub fn with_vertical_wind(mut self, vertical_wind: Velocity) -> Self {
        self.vertical_wind = vertical_wind;
        self
    }
}

/// The aerodynamic jump: the deflection of the line of departure.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct AerodynamicJump {
    /// Deflection toward the rifle's top (positive up).
    pub vertical: Angle,
    /// Deflection toward the rifle's right (positive right).
    pub horizontal: Angle,
}

/// The aerodynamic jump due to the wind at the muzzle, from the linear
/// theory of McCoy, *Modern Exterior Ballistics*, Ch. 12, §12.9.
///
/// A wind across the bore yaws the projectile relative to the air at the
/// muzzle by ξ₀ = (W_up + i W_z)/V₀ (complex yaw: real part up, imaginary
/// part right; McCoy (12.94), (12.95), where the vertical part is the same
/// relation turned through 90°). The resulting jump is (12.93),
/// J_A = i k_y² (C_Lα/C_Mα) P ξ₀, with P = (I_x/I_y)(2π/n) at the muzzle
/// (12.97) and n the twist in calibers per turn (negative for a left-hand
/// twist). Since k_y² I_x/I_y = k_x², this is
/// J_A = i k_x² (C_Lα/C_Mα)(2π/n) ξ₀, which for a pure crosswind is
/// (12.98), J_A = −k_x² (C_Lα/C_Mα)(2π/n)(W_z/V₀): downward for a
/// right-hand twist and a wind from the left. J_A is the tangent of the
/// deflection angle; the angles returned are atan(Re J_A) and
/// atan(Im J_A).
///
/// This is a result of the linear theory (small yaw, coefficients constant
/// near the muzzle, initial yaw rate from the wind neglected, as in
/// (12.93)). It needs a gyroscopically stable projectile.
///
/// The lag drift that the crosswind also causes, Z = W_z (t − X/V₀)
/// (12.99), is part of the point-mass trajectory with wind and is not
/// included here.
///
/// # Errors
///
/// Returns [`Error::MissingProjectileData`] unless the spin properties
/// include the lift force and overturning moment tables,
/// [`Error::MachOutOfRange`] outside them, [`Error::InvalidParameter`] for
/// a non-finite or non-positive muzzle velocity or density, non-finite
/// wind or a zero overturning moment coefficient, and
/// [`Error::GyroscopicallyUnstable`] if the overturning moment is
/// destabilizing and the gyroscopic stability factor at the muzzle,
/// P²/(4M) with M = k_y⁻² (ρSd/2m) C_Mα, is at most 1.
pub fn aerodynamic_jump(
    spin: &SpinProperties,
    conditions: &MuzzleConditions,
) -> Result<AerodynamicJump, Error> {
    let lift = spin
        .lift_force()
        .ok_or(Error::MissingProjectileData {
            data: "a lift force coefficient table",
        })?
        .coefficient(conditions.mach)?;
    let overturning = spin
        .overturning_moment()
        .ok_or(Error::MissingProjectileData {
            data: "an overturning moment coefficient table",
        })?
        .coefficient(conditions.mach)?;
    let v0 = conditions.muzzle_velocity.meters_per_second();
    if !(v0.is_finite() && v0 > 0.0) {
        return Err(Error::InvalidParameter {
            parameter: "muzzle velocity",
            value: v0,
            expected: "a finite, positive speed (m/s)",
        });
    }
    let rho = conditions.density.kilograms_per_cubic_meter();
    if !(rho.is_finite() && rho > 0.0) {
        return Err(Error::InvalidParameter {
            parameter: "density",
            value: rho,
            expected: "a finite, positive density (kg/m³)",
        });
    }
    for (name, w) in [
        ("crosswind", conditions.crosswind),
        ("vertical wind", conditions.vertical_wind),
    ] {
        if !w.is_finite() {
            return Err(Error::InvalidParameter {
                parameter: name,
                value: w.meters_per_second(),
                expected: "a finite speed (m/s)",
            });
        }
    }
    if overturning == 0.0 {
        return Err(Error::InvalidParameter {
            parameter: "overturning moment coefficient",
            value: overturning,
            expected: "a nonzero coefficient at the muzzle Mach number",
        });
    }
    let (axial_factor, transverse_factor) = spin.inertia_factors();
    // (pd/V)₀ = 2π/n, n = (length per turn)/d, signed by the twist (12.97).
    let spin_ratio = 2.0 * core::f64::consts::PI / spin.twist().calibers_per_turn(spin.diameter());
    let p = (transverse_factor / axial_factor) * spin_ratio;
    let m = transverse_factor * spin.density_factor(conditions.density) * overturning;
    if m > 0.0 && p * p <= 4.0 * m {
        return Err(Error::GyroscopicallyUnstable {
            stability_factor: p * p / (4.0 * m),
        });
    }
    // J_A = i F ξ₀ with F = k_x² (C_Lα/C_Mα)(2π/n) and
    // ξ₀ = (a + i b) = (W_up + i W_z)/V₀: J_A = F (−b + i a).
    let factor = (lift / overturning) * spin_ratio / axial_factor;
    let a = conditions.vertical_wind.meters_per_second() / v0;
    let b = conditions.crosswind.meters_per_second() / v0;
    Ok(AerodynamicJump {
        vertical: Angle::from_radians(libm::atan(-(factor * b))),
        horizontal: Angle::from_radians(libm::atan(factor * a)),
    })
}
