// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Drag laws given in closed form by public US government sources.
//!
//! Both laws are stated in their sources as functions of the velocity in a
//! standard atmosphere, in feet per second. They are evaluated here exactly
//! as printed, as functions of Mach number through the velocity v = M · a_s,
//! with the reference speed of sound a_s = 1120.27 ft/s of the Army Standard
//! Metro atmosphere. Nothing is tabulated, thinned or smoothed.
//!
//! # From a retardation law to a drag coefficient
//!
//! The retardation (deceleration) of a projectile of mass m and diameter d
//! is r = ρ S C_D v² / (2m) with S = π d²/4 (McCoy, *Modern Exterior
//! Ballistics*, (5.2)–(5.3)), so r = (π/8) ρ C_D v² / (m/d²). The classic
//! ballistic coefficient is C = m/d² in lb/in²; in consistent English units
//! (m/d² in lb/ft², ρ in lb/ft³ as a mass density) m/d² = 144 C, hence
//!
//!   R ≡ C r = π ρ C_D v² / 1152,   C_D = (1152 / (π ρ)) · R / v²,
//!
//! where R is the retardation of a projectile with C = 1 lb/in². This is
//! D. G. Miller's (A11) and (19) (UCRL-52755, App. A and p. 9), with
//! K = 1152/(π ρ₀). A retardation law R(v) for the standard projectile
//! therefore defines C_D(v) once the standard density ρ₀ is fixed.

use core::f64::consts::PI;

use crate::error::Error;
use crate::units::{Density, Velocity};

use super::DragModel;

/// Reference speed of sound a_s of the Army Standard Metro atmosphere, ft/s,
/// as printed by Miller (the atmosphere module computes 1120.2692 ft/s from
/// McCoy (8.13); the difference is 7e-7 relative)
/// (D. G. Miller, *Ballistics Tables for Spheres 7.5 to 25 mm (0.3 to 1 in.)
/// in Diameter*, UCRL-52755, Lawrence Livermore Laboratory, 1979, p. 6).
/// Mach number M = v / a_s (Miller, eq. (1)).
const REFERENCE_SPEED_OF_SOUND_FPS: f64 = 1120.27;

/// Air density ρ₀ of the Army Standard Metro atmosphere, lb/ft³ (Miller,
/// UCRL-52755, p. 6: 15 °C, 750 torr, 78 % relative humidity,
/// 0.075126 lb/ft³ = 1.2034 kg/m³). Not the atmosphere module's
/// `METRO_DENSITY_LB_PER_FT3` (McCoy (8.16), 0.0751265): this is the
/// defining constant of the drag functions here; the two differ by 6.7e-6.
const STANDARD_DENSITY_LB_PER_FT3: f64 = 0.075126;

/// K = 8·144 / (π ρ₀) in the units above (Miller, UCRL-52755, eq. (19)).
/// C_D = K · R / v² with R in ft/s² for C = 1 lb/in² and v in ft/s.
const DRAG_SCALE: f64 = 1152.0 / (PI * STANDARD_DENSITY_LB_PER_FT3);

/// One velocity zone of the Mayevski–Ingalls retardation law R = A vⁿ.
struct PowerZone {
    /// Lower velocity limit of the zone, ft/s.
    lower_fps: f64,
    /// log₁₀ A, decoded from the printed "x − 10" (or "x − 20") form.
    log10_coefficient: f64,
    /// Exponent n.
    exponent: f64,
}

/// The slowest Ingalls zone, 790 > v > 0 ft/s; it also takes v = 0, where
/// its C_D (constant, n = 2) is the limit of the law.
const INGALLS_SLOWEST_ZONE: PowerZone = PowerZone {
    lower_fps: 0.0,
    log10_coefficient: 5.669_891_4 - 10.0,
    exponent: 2.0,
};

/// The Mayevski–Zaboudski retardation law in English units, R = A vⁿ, in
/// seven zones from 3600 ft/s down to 0, fastest first (J. M. Ingalls,
/// *Ingalls' Ballistic Tables*, Artillery Circular M, revised 1917,
/// Government Printing Office, 1918, p. IV). Each zone's coefficient is
/// printed as its common logarithm in the "−10" form (zone 5: "−20"); for
/// example "7.6090480 − 10" is log₁₀ A = −2.3909520.
const INGALLS_ZONES: [PowerZone; 7] = [
    // 3600 > v > 2600
    PowerZone {
        lower_fps: 2600.0,
        log10_coefficient: 7.609_048_0 - 10.0,
        exponent: 1.55,
    },
    // 2600 > v > 1800
    PowerZone {
        lower_fps: 1800.0,
        log10_coefficient: 7.096_197_8 - 10.0,
        exponent: 1.7,
    },
    // 1800 > v > 1370
    PowerZone {
        lower_fps: 1370.0,
        log10_coefficient: 6.119_259_6 - 10.0,
        exponent: 2.0,
    },
    // 1370 > v > 1230
    PowerZone {
        lower_fps: 1230.0,
        log10_coefficient: 2.980_902_3 - 10.0,
        exponent: 3.0,
    },
    // 1230 > v > 970
    PowerZone {
        lower_fps: 970.0,
        log10_coefficient: 6.801_871_2 - 20.0,
        exponent: 5.0,
    },
    // 970 > v > 790
    PowerZone {
        lower_fps: 790.0,
        log10_coefficient: 2.773_443_0 - 10.0,
        exponent: 3.0,
    },
    // 790 > v > 0
    INGALLS_SLOWEST_ZONE,
];

/// Highest velocity of the Ingalls law, ft/s (Ingalls, p. IV).
const INGALLS_MAX_FPS: f64 = 3600.0;

/// The Ingalls (Mayevski) drag function: the drag coefficient of the
/// standard projectile of the Ingalls ballistic tables.
///
/// The standard projectile is about three calibres long with an ogival
/// head of two calibres radius (J. M. Ingalls, *Ingalls' Ballistic
/// Tables*, Artillery Circular M, revised 1917, Government Printing Office,
/// 1918, pp. III–IV). Its retardation for a ballistic coefficient of
/// 1 lb/in² is the Mayevski–Zaboudski law R = A vⁿ of that circular
/// (p. IV), in seven velocity zones between 3600 ft/s and 0 with
/// n = 1.55, 1.7, 2, 3, 5, 3, 2. The drag coefficient is
///
///   C_D(M) = (1152 / (π ρ₀)) · A · vⁿ⁻², with v = M · a_s in ft/s,
///
/// since the retardation of a projectile with ballistic coefficient
/// C = m/d² = 1 lb/in² is R = π ρ C_D v² / 1152 in ft/s² (with ρ in lb/ft³
/// and v in ft/s; D. G. Miller, UCRL-52755, 1979, eqs. (A11) and (19)).
///
/// # Model-defining constants
///
/// The circular states no standard air density, and the choice is not
/// settled by the sources. This library uses the density
/// ρ₀ = 0.075126 lb/ft³ ([`IngallsDrag::standard_density`]) and the speed
/// of sound a_s = 1120.27 ft/s ([`IngallsDrag::reference_speed_of_sound`])
/// of the Army Standard Metro atmosphere as printed by D. G. Miller
/// (UCRL-52755, 1979, p. 6), who identifies that atmosphere with the one of
/// the Ingalls tables. The same report (p. 14) also gives 0.075283 lb/ft³
/// as "the Ingalls standard density"; with that value the function would
/// miss the "Ingalls" column of R. L. McCoy, *Modern Exterior Ballistics*,
/// Table 6.1, by up to 0.0016 (at 16 of its 20 rows up to Mach 3.0). With
/// the Standard Metro values it reproduces every one of those 20 rows to
/// the printed three decimals. Table 6.1 is consistent with Standard Metro
/// rather than determining it: it confines ρ₀ to about 0.07511 to
/// 0.07513 lb/ft³ (with a_s = 1120.27 ft/s) and a_s to about 1120.0 to
/// 1120.3 ft/s (with ρ₀ = 0.075126). The tests that integrate the law into
/// the published Ingalls Table I cannot detect ρ₀, which cancels there.
///
/// These are Miller's printed values, the definition of this function.
/// [`ArmyStandardMetro::standard`](crate::atmosphere::ArmyStandardMetro::standard)
/// uses McCoy's 0.0751265 lb/ft³ and 49.19 √518.67 = 1120.2692 ft/s
/// instead. In that atmosphere at its standard point the retardation is
/// therefore (0.0751265/0.075126) = 1 + 6.7 × 10⁻⁶ times the law's, and the
/// Mach number maps to a velocity 7 × 10⁻⁷ lower: both under 1 × 10⁻⁵ in
/// drag.
///
/// # Valid range
///
/// Mach 0 to 3600/1120.27 ≈ 3.2135 (v from 0 to 3600 ft/s), the range of
/// the printed law. Outside it, [`DragModel::drag_coefficient`] returns
/// [`Error::MachOutOfRange`]. (McCoy's Table 6.1 also lists values at
/// Mach 3.5 and 4.0; they lie beyond the circular's law, which is not
/// extrapolated here.)
///
/// # Zone boundaries
///
/// The law is discontinuous at the zone boundaries, as printed: the two
/// adjacent zones disagree there by 0.08 % to 0.46 % (at 970 ft/s). The
/// circular prints strict inequalities on both sides of each boundary; here
/// a velocity exactly on a boundary belongs to the slower zone. The
/// adaptive integrator shortens its steps where the drag jumps (about 14
/// extra steps per boundary crossed) and keeps its error control: in the
/// tested 1500 yd trajectory the jumps raise the default-tolerance error
/// about threefold over a smooth curve, to 4 × 10⁻⁷ m in height, still
/// some 10⁵ times below the effect of a 1 ft/s change in muzzle velocity.
///
/// # Mach similarity
///
/// When used in a trajectory, the Mach number is the airspeed divided by
/// the local speed of sound, so the law is applied in Mach similarity at any
/// temperature, as McCoy's Table 6.1 tabulates it. Classical practice with
/// the Ingalls and Siacci tables applied the law in velocity, correcting
/// only for air density. At a temperature other than the standard one the
/// results therefore differ from hand computations with the Ingalls tables,
/// noticeably in the transonic region, where the drag changes fastest with
/// velocity.
///
/// # Example
///
/// ```
/// use openballistics::drag::{DragModel, IngallsDrag};
///
/// let ingalls = IngallsDrag::new();
/// // McCoy, Modern Exterior Ballistics, Table 6.1: 0.642 at Mach 1.5.
/// assert!((ingalls.drag_coefficient(1.5)? - 0.642).abs() < 5e-4);
/// # Ok::<(), openballistics::Error>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct IngallsDrag {}

impl IngallsDrag {
    /// The Ingalls drag function.
    #[must_use]
    pub const fn new() -> Self {
        Self {}
    }

    /// The standard air density ρ₀ = 0.075126 lb/ft³ that relates the
    /// Ingalls retardation law to a drag coefficient (Army Standard Metro;
    /// D. G. Miller, UCRL-52755, 1979, p. 6).
    #[must_use]
    pub fn standard_density() -> Density {
        Density::from_pounds_per_cubic_foot(STANDARD_DENSITY_LB_PER_FT3)
    }

    /// The speed of sound a_s = 1120.27 ft/s that converts Mach number to
    /// the velocity of the Ingalls law (Army Standard Metro; D. G. Miller,
    /// UCRL-52755, 1979, p. 6).
    #[must_use]
    pub fn reference_speed_of_sound() -> Velocity {
        Velocity::from_feet_per_second(REFERENCE_SPEED_OF_SOUND_FPS)
    }
}

impl DragModel for IngallsDrag {
    fn drag_coefficient(&self, mach: f64) -> Result<f64, Error> {
        let (min, max) = self.mach_range();
        if !(mach.is_finite() && mach >= min && mach <= max) {
            return Err(Error::MachOutOfRange { mach, min, max });
        }
        let v = mach * REFERENCE_SPEED_OF_SOUND_FPS;
        // A velocity on a boundary is not above that zone's lower limit, so
        // it falls through to the next (slower) zone.
        let zone = INGALLS_ZONES
            .iter()
            .find(|z| v > z.lower_fps)
            .unwrap_or(&INGALLS_SLOWEST_ZONE);
        // C_D = K · A · v^(n−2). For n = 2 the power is v⁰ = 1, also at v = 0.
        // Each factor is computed to within a few ulps, so the result is
        // accurate to about 1e-15 relative.
        Ok(
            DRAG_SCALE
                * libm::pow(10.0, zone.log10_coefficient)
                * libm::pow(v, zone.exponent - 2.0),
        )
    }

    fn mach_range(&self) -> (f64, f64) {
        (0.0, INGALLS_MAX_FPS / REFERENCE_SPEED_OF_SOUND_FPS)
    }
}

/// One velocity zone of Miller's linear law C_D = a + b v.
struct LinearZone {
    /// Lower velocity limit of the zone, ft/s.
    lower_fps: f64,
    /// a (dimensionless).
    a: f64,
    /// b, s/ft (printed as b × 10⁴).
    b: f64,
}

/// The slowest small-sphere zone, 44.8 to 1.0 ft/s.
const SPHERE_SLOWEST_ZONE: LinearZone = LinearZone {
    lower_fps: 1.0,
    a: 0.34000,
    b: 13.3900e-4,
};

/// Miller's Table 1, "Coefficients for C_D = a + bv", fastest zone first
/// (D. G. Miller, UCRL-52755, 1979, p. 6, eq. (4); repeated with the same
/// values at the head of Table M, p. 29).
const SPHERE_ZONES: [LinearZone; 10] = [
    // 4481.1 to 1848.4
    LinearZone {
        lower_fps: 1848.4,
        a: 1.06968,
        b: -0.32287e-4,
    },
    // 1848.4 to 1568.4
    LinearZone {
        lower_fps: 1568.4,
        a: 0.86480,
        b: 0.78552e-4,
    },
    // 1568.4 to 1400.3
    LinearZone {
        lower_fps: 1400.3,
        a: 0.68011,
        b: 1.9631e-4,
    },
    // 1400.3 to 1232.3
    LinearZone {
        lower_fps: 1232.3,
        a: 0.34654,
        b: 4.3452e-4,
    },
    // 1232.3 to 1120.3
    LinearZone {
        lower_fps: 1120.3,
        a: 0.17783,
        b: 5.7143e-4,
    },
    // 1120.3 to 829.0
    LinearZone {
        lower_fps: 829.0,
        a: -0.09732,
        b: 8.1703e-4,
    },
    // 829.0 to 739.4
    LinearZone {
        lower_fps: 739.4,
        a: 0.14515,
        b: 5.2455e-4,
    },
    // 739.4 to 112.0
    LinearZone {
        lower_fps: 112.0,
        a: 0.43518,
        b: 1.3230e-4,
    },
    // 112.0 to 44.8
    LinearZone {
        lower_fps: 44.8,
        a: 0.36667,
        b: 7.4405e-4,
    },
    // 44.8 to 1.0
    SPHERE_SLOWEST_ZONE,
];

/// Highest velocity of Miller's Table 1, ft/s.
const SPHERE_MAX_FPS: f64 = 4481.1;

/// Miller's small-sphere drag function: the drag coefficient of
/// spheres 0.3 to 1 in. (7.5 to 25 mm) in diameter.
///
/// Source: D. G. Miller, *Ballistics Tables for Spheres 7.5 to 25 mm (0.3
/// to 1 in.) in Diameter*, UCRL-52755, Lawrence Livermore Laboratory, 1979.
/// Miller fitted a smooth curve through the measured drag of 0.5 to 0.75 in.
/// spheres (Charters and Thomas, 1945; May and Witt, 1953; Vlajinac and
/// Covert, 1972) with ten straight-line segments C_D = a + b v, v in ft/s
/// in the standard atmosphere, which deviate from that curve by at most
/// 0.5 % (eq. (4) and Table 1, p. 6). Over this size range the drag is
/// essentially independent of size (Reynolds number). The Mach number is
/// M = v / a_s with a_s = 1120.27 ft/s, the speed of sound of the Army
/// Standard Metro atmosphere stated there
/// ([`SmallSphereDrag::reference_speed_of_sound`]). As for
/// [`IngallsDrag`], these are Miller's printed values; the
/// [`ArmyStandardMetro`](crate::atmosphere::ArmyStandardMetro) atmosphere's
/// 1120.2692 ft/s differs from them by 7 × 10⁻⁷, which changes C_D by less
/// than 1 × 10⁻⁶.
///
/// This is not the sphere function G_SP of R. L. McCoy, *Modern Exterior
/// Ballistics*, Table 6.1: at the Mach numbers of that table the two
/// differ by up to 0.036 (at Mach 0.7). They agree within 0.005 at Mach
/// 0.6, from Mach 0.95 to 1.1 (marginally at 1.1, where the difference is
/// −0.0049985) and from 1.6 to 4. Use this function for small spheres in
/// the size range above.
///
/// # Valid range
///
/// v from 1.0 to 4481.1 ft/s (Table 1), that is Mach 1.0/1120.27 to
/// 4481.1/1120.27 ≈ 4.0000. Outside it, [`DragModel::drag_coefficient`]
/// returns [`Error::MachOutOfRange`].
///
/// # Zone boundaries
///
/// The segments join continuously to within the rounding of the printed
/// coefficients (at most 2 × 10⁻⁵ in C_D). A velocity exactly on a
/// boundary belongs to the slower zone.
///
/// # Example
///
/// ```
/// use openballistics::drag::{DragModel, SmallSphereDrag};
///
/// let sphere = SmallSphereDrag::new();
/// // Table 1 of UCRL-52755: C_D = 0.43518 + 1.3230e-4 v between 112 and
/// // 739.4 ft/s; at 560.135 ft/s (Mach 0.5) that is 0.50929.
/// assert!((sphere.drag_coefficient(0.5)? - 0.50929).abs() < 1e-5);
/// # Ok::<(), openballistics::Error>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct SmallSphereDrag {}

impl SmallSphereDrag {
    /// Miller's small-sphere drag function.
    #[must_use]
    pub const fn new() -> Self {
        Self {}
    }

    /// The speed of sound a_s = 1120.27 ft/s that converts Mach number to
    /// the velocity of Miller's law (Army Standard Metro; UCRL-52755, p. 6).
    #[must_use]
    pub fn reference_speed_of_sound() -> Velocity {
        Velocity::from_feet_per_second(REFERENCE_SPEED_OF_SOUND_FPS)
    }

    /// The standard air density ρ₀ = 0.075126 lb/ft³ of Miller's tables
    /// (Army Standard Metro; UCRL-52755, p. 6). It does not enter the drag
    /// coefficient, which Table 1 gives directly; it relates the drag
    /// coefficient to the retardation of Miller's Table M.
    #[must_use]
    pub fn standard_density() -> Density {
        Density::from_pounds_per_cubic_foot(STANDARD_DENSITY_LB_PER_FT3)
    }
}

impl DragModel for SmallSphereDrag {
    fn drag_coefficient(&self, mach: f64) -> Result<f64, Error> {
        let (min, max) = self.mach_range();
        if !(mach.is_finite() && mach >= min && mach <= max) {
            return Err(Error::MachOutOfRange { mach, min, max });
        }
        let v = mach * REFERENCE_SPEED_OF_SOUND_FPS;
        let zone = SPHERE_ZONES
            .iter()
            .find(|z| v > z.lower_fps)
            .unwrap_or(&SPHERE_SLOWEST_ZONE);
        // Only zone 6 has a < 0; there |a| < 0.17 (a + b v), so the sum
        // loses less than one bit and is accurate to a few ulps.
        Ok(zone.a + zone.b * v)
    }

    fn mach_range(&self) -> (f64, f64) {
        (
            1.0 / REFERENCE_SPEED_OF_SOUND_FPS,
            SPHERE_MAX_FPS / REFERENCE_SPEED_OF_SOUND_FPS,
        )
    }
}
