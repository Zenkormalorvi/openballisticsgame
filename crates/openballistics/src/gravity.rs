// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The normal gravity of the WGS 84 ellipsoid, as a function of position.
//!
//! # Model
//!
//! Normal gravity is the gravity of the WGS 84 level ellipsoid: the
//! attraction of a body whose outer surface is the ellipsoid, rotating with
//! the earth, plus the centrifugal acceleration of that rotation. It is the
//! effective gravity of the rotating, earth-fixed frame in which a
//! trajectory is integrated, so the Coriolis acceleration −2 Ω × V of
//! [`EarthRotation`] is the only other
//! effect of the earth's rotation; nothing is counted twice. It does not
//! include the anomalies of the real earth's gravity field (typically a few
//! parts in 10⁵) or the deflection of the vertical.
//!
//! The source is NIMA TR8350.2, *Department of Defense World Geodetic
//! System 1984, Its Definition and Relationships with Local Geodetic
//! Systems*, 3rd ed. (1997) with Amendment 1 (2000), cited below as
//! "TR8350.2". The four defining parameters a, 1/f, GM and ω are those of
//! its Table 3.1; the derived constants b, e², E and q_o are computed from
//! them here (the printed values of Tables 3.3 and 3.4 are used only as
//! test values).
//!
//! The magnitude at a point is the exact magnitude of the normal gravity
//! vector in the ellipsoidal coordinates (u, β) of TR8350.2 §4,
//! |γ| = √(γ_u² + γ_β²) (γ_λ = 0 by symmetry), with γ_u, γ_β from the
//! closed expressions (4-5), (4-6) and the auxiliary quantities
//! (4-7)–(4-13). The report calls these expressions exact; the only
//! approximation in its (4-4) is to take the component γ_h along the
//! geodetic normal equal to this magnitude, which is not done here because
//! the magnitude itself is what is used.
//!
//! # Valid range
//!
//! Heights above the ellipsoid from
//! [`NormalGravity::MIN_ELLIPSOIDAL_HEIGHT`] (−1 km) to
//! [`NormalGravity::MAX_ELLIPSOIDAL_HEIGHT`] (100 km). Outside them the
//! result is [`Error::GravityHeightOutOfRange`], never an extrapolation.
//!
//! # Heights
//!
//! The height here is the ellipsoidal (geodetic) height h of TR8350.2
//! (4-14): the distance above the WGS 84 ellipsoid along its normal. It is
//! not the altitude above mean sea level used by the atmosphere models;
//! the two differ by the geoid undulation, up to about ±100 m. A GNSS
//! receiver reports the ellipsoidal height; otherwise add the geoid
//! undulation at the site to the altitude above mean sea level.
//!
//! # Numerical method
//!
//! The closed forms (4-11) and (4-13) of q and q′ subtract nearly equal
//! terms: with t = E/u ≈ 0.082, q ≈ (2/15) t³ ≈ 7 × 10⁻⁵ is the
//! difference of terms of size 3/t ≈ 37, so about 6 significant digits
//! cancel; evaluated in `f64` they are in error by up to 5 × 10⁻¹¹
//! relative, which changes |γ| by up to 1 × 10⁻¹³ relative. They are
//! evaluated instead by their convergent power series in t (derived in
//! the source of this module), whose terms decrease by the
//! factor t² < 0.007, with no cancellation: their error is a few units in
//! the last place. The rest of the evaluation has no cancellation, so |γ|
//! is accurate to a few parts in 10¹⁶.

use core::f64::consts::FRAC_PI_2;

use crate::effects::EarthRotation;
use crate::error::Error;
use crate::units::{Acceleration, Angle, Length};

/// Semi-major axis a of the WGS 84 ellipsoid, m (TR8350.2 Table 3.1).
const SEMI_MAJOR_AXIS_M: f64 = 6_378_137.0;
/// Reciprocal of the flattening 1/f of the WGS 84 ellipsoid (TR8350.2
/// Table 3.1).
const INVERSE_FLATTENING: f64 = 298.257_223_563;
/// Earth's gravitational constant GM, atmosphere included, m³/s²
/// (TR8350.2 Table 3.1). The angular velocity ω, the fourth defining
/// parameter, is [`EarthRotation::ANGULAR_VELOCITY`].
const GRAVITATIONAL_CONSTANT_M3_S2: f64 = 3_986_004.418e8;

/// Number of terms kept in the series for q and q′. With t = E/u ≤ 0.083
/// (u at least the semi-minor axis of the ellipsoid through the lowest
/// valid point) the first omitted term (n = 13) is t²⁴ c₁₃/c₁ ≈ 10⁻²⁶ of
/// the first, with c_n the coefficient of the n-th term (c₁₃/c₁ ≈ 0.23
/// for q, 0.026 for q′), far below the rounding of `f64`.
const SERIES_TERMS: u32 = 12;

/// The WGS 84 ellipsoid: the defining parameters and the derived constants
/// computed from them.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Ellipsoid {
    /// a, m.
    a: f64,
    /// b = a(1 − f), m (TR8350.2 Table 3.3).
    b: f64,
    /// e² = f(2 − f) = (a² − b²)/a² (TR8350.2 Table 3.3; 1 − e² = b²/a²).
    e2: f64,
    /// Linear eccentricity E = √(a² − b²) = a √(f(2 − f)), m (4-7),
    /// written without the difference of the squares of nearly equal axes.
    linear_eccentricity: f64,
    /// GM, m³/s².
    gm: f64,
    /// ω², 1/s².
    omega2: f64,
    /// q_o (4-12): q at u = b.
    q0: f64,
}

impl Ellipsoid {
    fn wgs84() -> Self {
        let a = SEMI_MAJOR_AXIS_M;
        let f = 1.0 / INVERSE_FLATTENING;
        let b = a * (1.0 - f);
        let e2 = f * (2.0 - f);
        let linear_eccentricity = a * libm::sqrt(e2);
        let omega = EarthRotation::ANGULAR_VELOCITY.radians_per_second();
        Self {
            a,
            b,
            e2,
            linear_eccentricity,
            gm: GRAVITATIONAL_CONSTANT_M3_S2,
            omega2: omega * omega,
            q0: q_series(linear_eccentricity / b),
        }
    }

    /// Earth-centred rectangular coordinates of the point at geodetic
    /// latitude φ (sine and cosine given), longitude 0 and ellipsoidal
    /// height h, TR8350.2 (4-14), (4-15): x = (N + h) cos φ, y = 0,
    /// z = ((b²/a²) N + h) sin φ with N = a/√(1 − e² sin²φ).
    fn rectangular(&self, sin_lat: f64, cos_lat: f64, height: f64) -> (f64, f64) {
        let n = self.a / libm::sqrt(1.0 - self.e2 * sin_lat * sin_lat);
        (
            (n + height) * cos_lat,
            ((1.0 - self.e2) * n + height) * sin_lat,
        )
    }

    /// The ellipsoidal height of the point at distance `p` from the
    /// rotation axis and `z` along it.
    ///
    /// Derived from (4-14): p = (N + h) cos φ and z = ((1 − e²) N + h) sin φ
    /// give z + e² N sin φ = (N + h) sin φ, so the geodetic latitude
    /// satisfies tan φ = (z + e² N(φ) sin φ)/p, which is iterated as a fixed
    /// point from the latitude of the surface point (h = 0),
    /// tan φ₀ = z/((1 − e²) p). The iteration contracts by about e² ≈ 0.007
    /// per step; it stops when φ changes by at most 10⁻¹⁴ rad. Then
    /// p cos φ + z sin φ = N + h − e² N sin²φ gives
    /// h = p cos φ + z sin φ − a √(1 − e² sin²φ), which is stationary in φ
    /// at the solution, so its error is of second order in that of φ. The
    /// height is accurate to about 10⁻⁹ m (the rounding of coordinates of
    /// size 6 × 10⁶ m).
    fn height(&self, p: f64, z: f64) -> Result<f64, Error> {
        let mut lat = libm::atan2(z, (1.0 - self.e2) * p);
        for _ in 0..50 {
            let s = libm::sin(lat);
            let n = self.a / libm::sqrt(1.0 - self.e2 * s * s);
            let next = libm::atan2(z + self.e2 * n * s, p);
            let change = libm::fabs(next - lat);
            lat = next;
            if change <= 1e-14 {
                let (s, c) = (libm::sin(lat), libm::cos(lat));
                return Ok(p * c + z * s - self.a * libm::sqrt(1.0 - self.e2 * s * s));
            }
        }
        Err(Error::SpecialFunctionNotConverged {
            function: "geodetic latitude from earth-centred coordinates",
        })
    }

    /// The magnitude of normal gravity, m/s², at the point at distance `p`
    /// from the rotation axis and `z` along it (any longitude), from
    /// TR8350.2 (4-5)–(4-13) and |γ| = √(γ_u² + γ_β²).
    fn magnitude(&self, p: f64, z: f64) -> f64 {
        let (u, beta) = self.ellipsoidal_coordinates(p, z);
        let (gamma_u, gamma_beta) = self.components(u, beta);
        libm::hypot(gamma_u, gamma_beta)
    }

    /// The ellipsoidal coordinates u (m) and β (rad) of a point, TR8350.2
    /// (4-8) and (4-9) as amended (y² under the root):
    ///
    /// u = [½ (r² − E²)(1 + √(1 + 4E²z²/(r² − E²)²))]^½, r² = x² + y² + z²,
    /// β = arctan(z √(u² + E²) / (u √(x² + y²))),
    ///
    /// with √(x² + y²) = p. β is taken with `atan2`, which gives ±π/2 on
    /// the axis (p = 0) where the quotient is undefined; u > 0 and p ≥ 0,
    /// so the result lies in [−π/2, π/2] as the arctangent's does.
    fn ellipsoidal_coordinates(&self, p: f64, z: f64) -> (f64, f64) {
        let e = self.linear_eccentricity;
        let d = p * p + z * z - e * e;
        let ratio = 2.0 * e * z / d;
        let u = libm::sqrt(0.5 * d * (1.0 + libm::sqrt(1.0 + ratio * ratio)));
        let beta = libm::atan2(z * libm::sqrt(u * u + e * e), u * p);
        (u, beta)
    }

    /// The components γ_u and γ_β of normal gravity, m/s², at ellipsoidal
    /// coordinates (u, β), TR8350.2 (4-5), (4-6), with w from (4-10) and
    /// q, q′ from the series equal to (4-11), (4-13):
    ///
    /// γ_u = −(1/w)[GM/(u² + E²) + (ω²a²E/(u² + E²))(q′/q_o)(½ sin²β − ⅙)]
    ///       + (1/w) ω² u cos²β,
    /// γ_β = (1/w)(ω²a²/√(u² + E²))(q/q_o) sin β cos β
    ///       − (1/w) ω² √(u² + E²) sin β cos β,
    /// w = √((u² + E² sin²β)/(u² + E²)).
    ///
    /// The last term of each is the centrifugal acceleration (TR8350.2
    /// p. 4-6).
    fn components(&self, u: f64, beta: f64) -> (f64, f64) {
        let e = self.linear_eccentricity;
        let (sb, cb) = (libm::sin(beta), libm::cos(beta));
        let big_a2 = u * u + e * e;
        let big_a = libm::sqrt(big_a2);
        let w = libm::sqrt((u * u + e * e * sb * sb) / big_a2);
        let t = e / u;
        let q = q_series(t);
        let q_prime = q_prime_series(t);
        let a2_omega2 = self.omega2 * self.a * self.a;
        let gamma_u = -(self.gm / big_a2
            + a2_omega2 * e / big_a2 * (q_prime / self.q0) * (0.5 * sb * sb - 1.0 / 6.0))
            / w
            + self.omega2 * u * cb * cb / w;
        let gamma_beta =
            a2_omega2 / big_a * (q / self.q0) * sb * cb / w - self.omega2 * big_a * sb * cb / w;
        (gamma_u, gamma_beta)
    }
}

/// q of TR8350.2 (4-11) as a function of t = E/u, by its power series.
///
/// Derivation: (4-11) is q = ½[(1 + 3/t²) arctan t − 3/t]. With
/// arctan t = Σₙ₌₀ (−1)ⁿ t²ⁿ⁺¹/(2n+1) (|t| < 1), the n = 0 term of
/// (3/t²) arctan t is 3/t, which cancels −3/t, and shifting the index of
/// the rest by one,
///
/// (1 + 3/t²) arctan t − 3/t
///   = Σₙ₌₀ (−1)ⁿ t²ⁿ⁺¹ [1/(2n+1) − 3/(2n+3)]
///   = Σₙ₌₁ (−1)ⁿ⁺¹ 4n t²ⁿ⁺¹ / ((2n+1)(2n+3)),
///
/// so q = Σₙ₌₁ (−1)ⁿ⁺¹ 2n t²ⁿ⁺¹ / ((2n+1)(2n+3)) = (2/15) t³ − (4/35) t⁵ + …
/// The series is alternating with terms decreasing by about t²; it is
/// summed in nested (Horner) form, smallest terms first.
fn q_series(t: f64) -> f64 {
    let s = t * t;
    let mut sum = 0.0;
    for n in (1..=SERIES_TERMS).rev() {
        let n = f64::from(n);
        sum = 2.0 * n / ((2.0 * n + 1.0) * (2.0 * n + 3.0)) - s * sum;
    }
    t * s * sum
}

/// q′ of TR8350.2 (4-13) as a function of t = E/u, by its power series.
///
/// Derivation: (4-13) is q′ = 3(1 + 1/t²)(1 − arctan(t)/t) − 1. From the
/// arctangent series, 1 − arctan(t)/t = Σₙ₌₁ (−1)ⁿ⁺¹ t²ⁿ/(2n+1). The
/// n = 1 term of (3/t²)(1 − arctan(t)/t) is 1, which cancels −1, and
/// shifting the index of the rest by one,
///
/// q′ = Σₙ₌₁ (−1)ⁿ⁺¹ 3 t²ⁿ [1/(2n+1) − 1/(2n+3)]
///    = Σₙ₌₁ (−1)ⁿ⁺¹ 6 t²ⁿ / ((2n+1)(2n+3)) = (2/5) t² − (6/35) t⁴ + …,
///
/// summed in nested form as [`q_series`].
fn q_prime_series(t: f64) -> f64 {
    let s = t * t;
    let mut sum = 0.0;
    for n in (1..=SERIES_TERMS).rev() {
        let n = f64::from(n);
        sum = 6.0 / ((2.0 * n + 1.0) * (2.0 * n + 3.0)) - s * sum;
    }
    s * sum
}

fn check_latitude(latitude: Angle) -> Result<(), Error> {
    let l = latitude.radians();
    if !(l.is_finite() && libm::fabs(l) <= FRAC_PI_2) {
        return Err(Error::InvalidParameter {
            parameter: "latitude",
            value: l,
            expected: "a geodetic latitude from −90° to +90°, in radians",
        });
    }
    Ok(())
}

fn check_height(height: f64) -> Result<(), Error> {
    if !height.is_finite() {
        return Err(Error::InvalidParameter {
            parameter: "ellipsoidal height",
            value: height,
            expected: "a finite height above the WGS 84 ellipsoid (m)",
        });
    }
    let (min, max) = (
        NormalGravity::MIN_ELLIPSOIDAL_HEIGHT.meters(),
        NormalGravity::MAX_ELLIPSOIDAL_HEIGHT.meters(),
    );
    if !(min..=max).contains(&height) {
        return Err(Error::GravityHeightOutOfRange {
            height_m: height,
            min_m: min,
            max_m: max,
        });
    }
    Ok(())
}

/// The magnitude of WGS 84 normal gravity at geodetic latitude `latitude`
/// (positive north, −90° to +90°) and ellipsoidal height
/// `ellipsoidal_height` (the height above the WGS 84 ellipsoid along its
/// normal, from −1 km to 100 km; see the [module documentation](self)).
///
/// It includes the centrifugal acceleration of the earth's rotation. The
/// point is placed by NIMA TR8350.2 (4-14), (4-15) and the magnitude is
/// that of the vector of (4-5), (4-6).
///
/// # Errors
///
/// Returns [`Error::InvalidParameter`] for a latitude that is not finite or
/// beyond ±90° or a height that is not finite, and
/// [`Error::GravityHeightOutOfRange`] for a height outside −1 km to 100 km.
///
/// # Example
///
/// ```
/// use openballistics::gravity::normal_gravity;
/// use openballistics::units::{Angle, Length};
///
/// let g = normal_gravity(Angle::from_degrees(0.0), Length::from_meters(0.0)).unwrap();
/// // Normal gravity at the equator, TR8350.2 Table 3.4: 9.7803253359 m/s².
/// assert!((g.meters_per_second_squared() - 9.780_325_335_9).abs() < 1e-10);
/// ```
pub fn normal_gravity(latitude: Angle, ellipsoidal_height: Length) -> Result<Acceleration, Error> {
    check_latitude(latitude)?;
    let h = ellipsoidal_height.meters();
    check_height(h)?;
    let ellipsoid = Ellipsoid::wgs84();
    let (p, z) = ellipsoid.rectangular(latitude.sin(), latitude.cos(), h);
    Ok(Acceleration::from_meters_per_second_squared(
        ellipsoid.magnitude(p, z),
    ))
}

/// WGS 84 normal gravity along a trajectory: the geodetic latitude and
/// ellipsoidal height of the muzzle and the azimuth of fire, which fix
/// where each point of the trajectory frame lies on the earth.
///
/// Set it on a shot with
/// [`Shot::with_normal_gravity`](crate::trajectory::Shot::with_normal_gravity).
/// The magnitude of gravity is then evaluated at the projectile's position
/// at every evaluation of the equations of motion, in every trajectory
/// model, and the atmosphere at the true height of that position: the
/// shot's muzzle altitude above mean sea level plus the change in
/// ellipsoidal height from the muzzle. The geoid is taken parallel to the
/// ellipsoid over the trajectory, so that altitude is off by the change in
/// geoid undulation between the muzzle and the projectile, which is not
/// modelled (it can be bounded from a geoid model for the site).
///
/// A point at offset (X, Y, Z) in the trajectory frame (X downrange along
/// the azimuth of fire AZ, clockwise from true north; Y up along the
/// geodetic normal at the muzzle; Z to the right) is at
/// east = X sin AZ + Z cos AZ, north = X cos AZ − Z sin AZ, up = Y in the
/// local frame of the muzzle. With the muzzle at geodetic latitude φ₀ and
/// longitude 0 (the field does not depend on longitude), the unit vectors
/// east, north and up are (0, 1, 0), (−sin φ₀, 0, cos φ₀) and
/// (cos φ₀, 0, sin φ₀) in earth-centred coordinates: up is the derivative
/// of the position (4-14) with respect to h, east and north the normalised
/// derivatives with respect to longitude and latitude. The point's
/// earth-centred coordinates are those of the muzzle, from (4-14), plus the
/// offset along these unit vectors, and the magnitude is that of (4-5),
/// (4-6) there; no approximation is made in placing the point.
///
/// The direction of gravity stays along −Y, the geodetic vertical at the
/// muzzle, as in the flat-earth frame of every trajectory model of this
/// library; only the magnitude varies. The true direction of normal
/// gravity departs from −Y in two ways, neither modelled: (i) it turns
/// with the earth's curvature by the angle subtended at the centre of the
/// earth, about 1.6 × 10⁻⁴ rad per kilometre of horizontal distance; (ii)
/// above the ellipsoid normal gravity is not parallel to the geodetic
/// normal (the plumb line is curved): the angle between them, |γ_φ|/|γ|
/// from TR8350.2 (4-16), (4-23), grows about linearly with height, by
/// about 8.3 × 10⁻⁷ rad per kilometre at 45° latitude (2.9 × 10⁻⁷ at 10°
/// and 80°), so it is not zero even at a muzzle above the ellipsoid.
///
/// Every point evaluated must lie between
/// [`MIN_ELLIPSOIDAL_HEIGHT`](Self::MIN_ELLIPSOIDAL_HEIGHT) and
/// [`MAX_ELLIPSOIDAL_HEIGHT`](Self::MAX_ELLIPSOIDAL_HEIGHT) above the
/// ellipsoid; a trajectory that leaves that range ends with
/// [`Error::GravityHeightOutOfRange`].
///
/// The latitude and azimuth are independent of those of an
/// [`EarthRotation`]; for a consistent model give both the same values.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "NormalGravityData", into = "NormalGravityData")
)]
#[non_exhaustive]
pub struct NormalGravity {
    latitude: Angle,
    ellipsoidal_height: Length,
    azimuth: Angle,
}

impl NormalGravity {
    /// The lowest valid ellipsoidal height, −1 km.
    pub const MIN_ELLIPSOIDAL_HEIGHT: Length = Length::from_meters(-1_000.0);
    /// The highest valid ellipsoidal height, 100 km.
    pub const MAX_ELLIPSOIDAL_HEIGHT: Length = Length::from_meters(100_000.0);

    /// Normal gravity for a muzzle at geodetic latitude `latitude`
    /// (positive north, from −90° to +90°) and ellipsoidal height
    /// `ellipsoidal_height` (above the WGS 84 ellipsoid along its normal,
    /// from −1 km to 100 km; not the altitude above mean sea level, see the
    /// [module documentation](self)), firing toward `azimuth`: the azimuth
    /// of the x axis of the trajectory frame (the horizontal projection of
    /// the line of sight), clockwise from true north; any finite angle. The
    /// same convention as [`EarthRotation::new`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the latitude is not finite or
    /// beyond ±90°, or the height or the azimuth is not finite, and
    /// [`Error::GravityHeightOutOfRange`] for a height outside −1 km to
    /// 100 km.
    pub fn new(latitude: Angle, ellipsoidal_height: Length, azimuth: Angle) -> Result<Self, Error> {
        check_latitude(latitude)?;
        check_height(ellipsoidal_height.meters())?;
        if !azimuth.is_finite() {
            return Err(Error::InvalidParameter {
                parameter: "azimuth",
                value: azimuth.radians(),
                expected: "a finite angle, in radians",
            });
        }
        Ok(Self {
            latitude,
            ellipsoidal_height,
            azimuth,
        })
    }

    /// The geodetic latitude of the muzzle.
    #[must_use]
    pub fn latitude(&self) -> Angle {
        self.latitude
    }

    /// The ellipsoidal height of the muzzle.
    #[must_use]
    pub fn ellipsoidal_height(&self) -> Length {
        self.ellipsoidal_height
    }

    /// The azimuth of fire (of the x axis of the trajectory frame),
    /// clockwise from true north.
    #[must_use]
    pub fn azimuth(&self) -> Angle {
        self.azimuth
    }

    /// The magnitude of normal gravity at the point `downrange` along the
    /// azimuth of fire, `height` up along the vertical at the muzzle and
    /// `crossrange` to the right of the muzzle (the trajectory frame; see
    /// the type documentation).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] for a non-finite offset and
    /// [`Error::GravityHeightOutOfRange`] if the point is outside −1 km to
    /// 100 km above the ellipsoid.
    pub fn magnitude_at(
        &self,
        downrange: Length,
        height: Length,
        crossrange: Length,
    ) -> Result<Acceleration, Error> {
        for (name, v) in [
            ("downrange offset", downrange),
            ("height offset", height),
            ("crossrange offset", crossrange),
        ] {
            if !v.is_finite() {
                return Err(Error::InvalidParameter {
                    parameter: name,
                    value: v.meters(),
                    expected: "a finite length (m)",
                });
            }
        }
        self.field()
            .magnitude(downrange.meters(), height.meters(), crossrange.meters())
            .map(Acceleration::from_meters_per_second_squared)
    }

    /// The quantities fixed for a trajectory.
    pub(crate) fn field(&self) -> GravityField {
        let ellipsoid = Ellipsoid::wgs84();
        let (sin_lat, cos_lat) = (self.latitude.sin(), self.latitude.cos());
        let (x0, z0) = ellipsoid.rectangular(sin_lat, cos_lat, self.ellipsoidal_height.meters());
        GravityField {
            ellipsoid,
            muzzle: (x0, z0),
            muzzle_height: self.ellipsoidal_height.meters(),
            sin_lat,
            cos_lat,
            sin_azimuth: self.azimuth.sin(),
            cos_azimuth: self.azimuth.cos(),
        }
    }
}

/// Normal gravity prepared for evaluation along a trajectory: the ellipsoid
/// constants, the muzzle's earth-centred position (longitude 0) and the
/// orientation of the trajectory frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct GravityField {
    ellipsoid: Ellipsoid,
    /// (x, z) of the muzzle, m (y = 0).
    muzzle: (f64, f64),
    /// h of the muzzle, m.
    muzzle_height: f64,
    sin_lat: f64,
    cos_lat: f64,
    sin_azimuth: f64,
    cos_azimuth: f64,
}

/// Normal gravity and the height above the ellipsoid at one point of a
/// trajectory.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct FieldPoint {
    /// The magnitude of normal gravity, m/s².
    pub(crate) magnitude: f64,
    /// The ellipsoidal height of the point minus that of the muzzle, m:
    /// exactly zero at the muzzle.
    pub(crate) height_change: f64,
}

impl GravityField {
    /// The magnitude of normal gravity, m/s², at offset (x downrange, y up,
    /// z right) from the muzzle in the trajectory frame (see
    /// [`NormalGravity`] for the mapping).
    pub(crate) fn magnitude(&self, x: f64, y: f64, z: f64) -> Result<f64, Error> {
        self.at(x, y, z).map(|point| point.magnitude)
    }

    /// The magnitude of normal gravity and the change in ellipsoidal height
    /// from the muzzle at offset (x downrange, y up, z right) from the
    /// muzzle in the trajectory frame (see [`NormalGravity`] for the
    /// mapping). The height is found once and serves both the range check
    /// and the atmosphere.
    ///
    /// The height change is the height of the point from
    /// [`Ellipsoid::height`] minus the muzzle's height as given. It carries
    /// the rounding of the earth-centred coordinates, about 10⁻⁹ m (half a
    /// unit in the last place of coordinates of size 6.4 × 10⁶ m is
    /// 4.7 × 10⁻¹⁰ m), as an irregular error; it is exactly zero at the
    /// muzzle, where the height is not recomputed.
    pub(crate) fn at(&self, x: f64, y: f64, z: f64) -> Result<FieldPoint, Error> {
        let east = x * self.sin_azimuth + z * self.cos_azimuth;
        let north = x * self.cos_azimuth - z * self.sin_azimuth;
        let (x0, z0) = self.muzzle;
        // muzzle + east (0, 1, 0) + north (−sin φ₀, 0, cos φ₀)
        //        + up (cos φ₀, 0, sin φ₀)
        let px = x0 - north * self.sin_lat + y * self.cos_lat;
        let py = east;
        let pz = z0 + north * self.cos_lat + y * self.sin_lat;
        let p = libm::hypot(px, py);
        // At the muzzle itself the height is known exactly; elsewhere it is
        // recovered from the coordinates.
        let (height, height_change) = if x == 0.0 && y == 0.0 && z == 0.0 {
            (self.muzzle_height, 0.0)
        } else {
            let height = self.ellipsoid.height(p, pz)?;
            (height, height - self.muzzle_height)
        };
        check_height(height)?;
        Ok(FieldPoint {
            magnitude: self.ellipsoid.magnitude(p, pz),
            height_change,
        })
    }
}

/// Serialized form of a [`NormalGravity`]; validated on deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct NormalGravityData {
    latitude: Angle,
    ellipsoidal_height: Length,
    azimuth: Angle,
}

#[cfg(feature = "serde")]
impl TryFrom<NormalGravityData> for NormalGravity {
    type Error = Error;
    fn try_from(d: NormalGravityData) -> Result<Self, Error> {
        Self::new(d.latitude, d.ellipsoidal_height, d.azimuth)
    }
}

#[cfg(feature = "serde")]
impl From<NormalGravity> for NormalGravityData {
    fn from(g: NormalGravity) -> Self {
        Self {
            latitude: g.latitude,
            ellipsoidal_height: g.ellipsoidal_height,
            azimuth: g.azimuth,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp, clippy::excessive_precision)]

    use super::*;

    /// q (4-11) by its closed form, in f64.
    fn q_closed(u: f64, e: f64) -> f64 {
        0.5 * ((1.0 + 3.0 * u * u / (e * e)) * libm::atan(e / u) - 3.0 * u / e)
    }

    /// q′ (4-13) by its closed form, in f64.
    fn q_prime_closed(u: f64, e: f64) -> f64 {
        3.0 * (1.0 + u * u / (e * e)) * (1.0 - u / e * libm::atan(e / u)) - 1.0
    }

    fn rel(a: f64, b: f64) -> f64 {
        libm::fabs((a - b) / b)
    }

    #[test]
    fn derived_constants_match_the_printed_values() {
        // TR8350.2 Table 3.3 (b, e, e², e′², E, b/a) and Table 3.4 (m), each
        // to the half unit of its last printed digit.
        let el = Ellipsoid::wgs84();
        assert!(libm::fabs(el.b - 6_356_752.314_2) <= 0.5e-4);
        assert!(libm::fabs(el.e2 - 6.694_379_990_14e-3) <= 0.5e-14);
        // e: f(2 − f) to 40 digits gives e = 8.181 919 084 262 149 × 10⁻²,
        // which rounds to …621 at the printed 14 digits; the table prints
        // …622 (the 15-digit …6215 rounded again), so one unit of the last
        // printed digit is allowed here.
        assert!(libm::fabs(libm::sqrt(el.e2) - 8.181_919_084_262_2e-2) <= 1.0e-15);
        let e2_second = el.e2 / (1.0 - el.e2);
        assert!(libm::fabs(e2_second - 6.739_496_742_28e-3) <= 0.5e-14);
        assert!(libm::fabs(libm::sqrt(e2_second) - 8.209_443_794_969_6e-2) <= 0.5e-15);
        assert!(libm::fabs(el.linear_eccentricity - 5.218_540_084_233_9e5) <= 0.5e-8);
        assert!(libm::fabs(el.b / el.a - 0.996_647_189_335) <= 0.5e-12);
        let m = el.omega2 * el.a * el.a * el.b / el.gm;
        assert!(libm::fabs(m - 0.003_449_786_506_84) <= 0.5e-14);
    }

    #[test]
    fn q_series_match_high_precision_values() {
        // q (4-11) and q′ (4-13) from their closed forms at 60 significant
        // digits (Python `decimal`, arctangent by its Maclaurin series),
        // with a = 6378137, 1/f = 298.257223563, b = a(1 − f) and
        // E = √(a² − b²) at that precision, at u = b + Δ.
        let el = Ellipsoid::wgs84();
        let e = el.linear_eccentricity;
        for (delta, q, q_prime) in [
            (
                -1000.0,
                7.338_075_105_399_941_4e-5,
                2.688_884_795_018_500_4e-3,
            ),
            (0.0, 7.334_625_787_083_451_6e-5, 2.688_041_300_460_888_4e-3),
            (
                2000.0,
                7.327_733_627_050_832_2e-5,
                2.686_355_500_477_869_7e-3,
            ),
            (
                20000.0,
                7.266_090_665_339_403_0e-5,
                2.671_254_337_010_172_9e-3,
            ),
            (
                100_000.0,
                7.000_324_093_702_672_0e-5,
                2.605_653_386_590_847_1e-3,
            ),
        ] {
            let u = el.b + delta;
            assert!(rel(q_series(e / u), q) < 2e-15, "q at {delta}");
            assert!(rel(q_prime_series(e / u), q_prime) < 2e-15, "q′ at {delta}");
            // The closed forms in f64 agree to the accuracy their
            // cancellation leaves (about 6 digits lost).
            assert!(rel(q_closed(u, e), q) < 1e-9, "closed q at {delta}");
            assert!(
                rel(q_prime_closed(u, e), q_prime) < 1e-9,
                "closed q′ at {delta}"
            );
        }
        assert_eq!(el.q0, q_series(e / el.b));
    }

    #[test]
    fn height_is_recovered_from_rectangular_coordinates() {
        // Points placed by (4-14) at known (φ, h); the iteration must give
        // back h.
        let el = Ellipsoid::wgs84();
        for lat_deg in [-90.0, -60.0, -1.0, 0.0, 12.5, 45.0, 89.9, 90.0] {
            for h in [-1000.0, 0.0, 3.0, 5000.0, 100_000.0] {
                let lat = Angle::from_degrees(lat_deg);
                let (p, z) = el.rectangular(lat.sin(), lat.cos(), h);
                let back = el.height(p, z).unwrap();
                assert!(libm::fabs(back - h) < 1e-8, "{lat_deg}° {h} m: {back}");
            }
        }
    }

    #[test]
    fn height_change_along_the_tangent_plane_follows_the_curvature() {
        // A point at distance x from the muzzle along the horizontal
        // (tangent) plane, in the direction of azimuth AZ, lies in the
        // normal section of that azimuth. Its height above the surface
        // h = h₀ through the muzzle (the parallel surface whose normals are
        // those of the ellipsoid) is, for a section of constant radius r,
        // exactly √(r² + x²) − r = x²/(2r) − x⁴/(8r³) + …
        //
        // r from first principles, with a and f of TR8350.2 Table 3.1,
        // e² = f(2 − f) and W = √(1 − e² sin²φ):
        // - Prime vertical, N: the meridian point at latitude φ is at
        //   distance p = N cos φ from the axis ((4-14) at h = 0), and its
        //   normal meets the axis at distance p/cos φ = N. The parallel
        //   circle (radius p) lies in a plane at angle φ to the normal, so
        //   by Meusnier's theorem the normal section east-west has radius
        //   p/cos φ = N = a/W ((4-15)).
        // - Meridian, M = ds/dφ along the meridian. Moving along it by ds
        //   changes p by dp = −sin φ ds, so M = −(dp/dφ)/sin φ. With
        //   p = a cos φ/W, dp/dφ = −a sin φ/W + a cos φ e² sin φ cos φ/W³
        //   = −a sin φ (W² − e² cos²φ)/W³ = −a sin φ (1 − e²)/W³, so
        //   M = a(1 − e²)/W³.
        // - Euler's theorem (meridian and prime vertical are the principal
        //   directions of a surface of revolution):
        //   1/r_AZ = cos²AZ/M + sin²AZ/N. On the parallel surface at height
        //   h₀ the centres of curvature are the same, so the radii are
        //   M + h₀ and N + h₀.
        //
        // Neglected: the change of the section's curvature κ along it,
        // which adds κ′x³/6 to the height (κ′ = dκ/ds), a part κ′x/(3κ) of
        // it. M and N vary with latitude by d ln M/dφ = 3e² sin φ cos φ/W²
        // and d ln N/dφ = e² sin φ cos φ/W² (from the expressions above).
        // In the meridian κ′ = −(1/M²) d ln M/dφ, so the part is
        // −e² sin φ cos φ x/(W² M), at most about e² x/(2r) in magnitude;
        // the other sections are of the same order. 3e² x/r is allowed (a
        // margin of 6), plus 3 × 10⁻⁹ m for the rounding of the
        // earth-centred coordinates (see `GravityField::at`).
        let el = Ellipsoid::wgs84();
        let f = 1.0 / INVERSE_FLATTENING;
        let e2 = f * (2.0 - f);
        for (lat_deg, h0, az_deg) in [
            (45.0, 1000.0, 0.0),
            (45.0, 1000.0, 90.0),
            (45.0, 1000.0, 30.0),
            (0.0, 0.0, 90.0),
            (-60.0, 300.0, 135.0),
            (80.0, -200.0, 250.0),
        ] {
            let field = NormalGravity::new(
                Angle::from_degrees(lat_deg),
                Length::from_meters(h0),
                Angle::from_degrees(az_deg),
            )
            .unwrap()
            .field();
            let phi = Angle::from_degrees(lat_deg);
            let w = libm::sqrt(1.0 - e2 * phi.sin() * phi.sin());
            let m = SEMI_MAJOR_AXIS_M * (1.0 - e2) / (w * w * w);
            let n = SEMI_MAJOR_AXIS_M / w;
            let az = Angle::from_degrees(az_deg);
            let (s, c) = (az.sin(), az.cos());
            let r = 1.0 / (c * c / (m + h0) + s * s / (n + h0));
            for x in [10.0, 100.0, 500.0, 1000.0, 2000.0] {
                let got = field.at(x, 0.0, 0.0).unwrap().height_change;
                let expected = libm::sqrt(r * r + x * x) - r;
                let tolerance = 3.0 * e2 * x / r * expected + 3e-9;
                assert!(
                    libm::fabs(got - expected) <= tolerance,
                    "{lat_deg}° {h0} m {az_deg}° at {x} m: {got} vs {expected}"
                );
            }
            // Straight up the height changes by the offset itself, and at
            // the muzzle by exactly zero.
            for y in [-500.0, 1.0, 2000.0] {
                let got = field.at(0.0, y, 0.0).unwrap().height_change;
                assert!(libm::fabs(got - y) <= 3e-9, "{lat_deg}° up {y}: {got}");
            }
            assert_eq!(field.at(0.0, 0.0, 0.0).unwrap().height_change, 0.0);
        }
        // The ellipsoid constants used above are those of the model.
        assert_eq!(el.e2, e2);
    }
}
