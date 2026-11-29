// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The trajectory model and the yaw of repose of the modified point-mass
//! model (R. L. McCoy, *Modern Exterior Ballistics*, Ch. 9, §9.7; the model
//! is originally that of Lieske and Reiter, BRL Report No. 1314).
//!
//! # Equations
//!
//! With v⃗ = V⃗ − W⃗ the velocity relative to the air, v = |v⃗|, i = v⃗/v,
//! p the spin rate, S = π d²/4, and α⃗_R the yaw of repose (the component of
//! the unit axis vector perpendicular to i, McCoy (9.42), so that
//! |α⃗_R| = sin α_t), the acceleration is McCoy (9.59):
//!
//! dV⃗/dt = −(ρ S C_D / 2m) v v⃗ + (ρ S C_Lα / 2m) v² α⃗_R
//!         + (ρ S d C_Npα / 2m) p (v⃗ × α⃗_R) + g⃗ + Λ⃗,
//!
//! and the spin rate obeys McCoy (9.60) without the fin-cant term.
//!
//! The yaw of repose satisfies the quasi-steady moment balance from which
//! McCoy derives (9.56): with γ = cos α_t taken as 1 and the terms in
//! d²i/dt² and the pitch-damping moment dropped (as in (9.56)),
//!
//! C_M α⃗_R + C_Mp b⃗ = R⃗,   b⃗ = i × α⃗_R,   R⃗ = −2 I_x p_I (i × (di/dt)_I),
//!
//! with C_M = ρ v² S d C_Mα and C_Mp = ρ S d² C_Mpα p v. The gyroscopic
//! term is that of the angular momentum I_x p_I i in an inertial frame: p_I
//! is the inertial spin and (di/dt)_I the inertial rate of turn of
//! i = v⃗/v. In the earth frame, which turns with the earth's angular
//! velocity Ω⃗, (di/dt)_I = di/dt + Ω⃗ × i and p_I = p + Ω⃗·i (with the axis
//! along i, as the balance assumes; p is the spin relative to the earth).
//! Since i × di/dt = (v⃗ × dv⃗/dt)/v² and i × (Ω⃗ × i) = v⃗ × (Ω⃗ × v⃗)/v²
//! exactly, R⃗ = −2 I_x p_I (v⃗ × (dv⃗/dt + Ω⃗ × v⃗))/v². By (9.59), apart from
//! the drag (parallel to v⃗, so it drops out of the cross product exactly),
//! dv⃗/dt + Ω⃗ × v⃗ = L α⃗_R + N (v⃗ × α⃗_R) + G⃗ with L = ρ S C_Lα v²/(2m),
//! N = ρ S d C_Npα p/(2m) and G⃗ = g⃗ + Λ⃗ + Ω⃗ × v⃗ − dW⃗/dt, where
//! Λ⃗ = −2 Ω⃗ × V⃗ is the Coriolis acceleration. Since α⃗_R ⊥ v⃗:
//!
//! v⃗ × (L α⃗_R) = L v b⃗,   v⃗ × (N (v⃗ × α⃗_R)) = N [v⃗ (v⃗·α⃗_R) − v² α⃗_R] = −N v² α⃗_R,
//!
//! so R⃗ = −k₁ L b⃗ + k₁ N v α⃗_R + R⃗′ with k₁ = 2 I_x p_I/v and
//! R⃗′ = −(2 I_x p_I/v²)(v⃗ × G⃗). The balance becomes
//!
//! P α⃗_R + Q b⃗ = R⃗′,   P = C_M − k₁ N v,   Q = C_Mp + k₁ L,
//!
//! and crossing it with i (i × b⃗ = −α⃗_R, R⃗′ ⊥ i) gives
//! P b⃗ − Q α⃗_R = i × R⃗′, hence
//!
//! α⃗_R = [P R⃗′ − Q (i × R⃗′)] / (P² + Q²).
//!
//! This is exact for given coefficients. McCoy's (9.56) is the same balance
//! with b⃗ eliminated through the lift and Magnus force of (9.59) crossed
//! with i, so it has the same solution; the form above stays defined when
//! C_Lα = C_Npα = 0, where (9.56) is 0/0. The classical form (9.57) is the
//! case C_Mp = 0 and N = 0, and Bradley's (9.61) the case C_Mp = 0 (its
//! closed form). Only the dependence of C_Mα and C_Mpα on sin²α_t = |α⃗_R|²
//! is iterated, as a scalar equation solved by the secant method. The
//! dependence is weak at small yaw; where C_Mpα varies steeply with the yaw
//! (as near the summit of a high-angle trajectory) the plain iteration
//! would contract slowly or not at all, and if the secant method also fails
//! to converge in 50 iterations that is reported as an error.
//!
//! The book's derivation of (9.56), like that of Lieske and Reiter,
//! neglects the rotation of the earth in the moment balance and assumes a
//! constant wind. Both are kept here, as exact parts of the same balance:
//! the rate of change of the wind seen by the projectile, dv⃗/dt =
//! dV⃗/dt − dW⃗/dt, and the rotation of the earth frame, which enters
//! through the Coriolis acceleration Λ⃗ in dv⃗/dt, the frame term Ω⃗ × v⃗ of
//! the inertial rate of turn, and the inertial spin p_I. The two Ω⃗ terms
//! partly cancel: for V⃗ = v⃗, Λ⃗ + Ω⃗ × v⃗ = −Ω⃗ × v⃗, so the net turning rate
//! due to the earth's rotation is −Ω⃗ perpendicular to i, as a gyroscope
//! fixed in inertial space sees it. (Keeping Λ⃗ without the frame term
//! would double that coupling.) The drag
//! term of dv⃗/dt is parallel to v⃗ and drops out of v⃗ × dv⃗/dt exactly; it
//! is left out of that product rather than cancelled numerically.

use core::f64::consts::PI;

use crate::error::Error;
use crate::stability::SpinProperties;

/// The trajectory model of a [`Shot`](super::Shot).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Model {
    /// The point-mass model of McCoy Ch. 8 (the default): drag and gravity
    /// (and Coriolis when enabled) act on a point mass; the projectile's
    /// axis does not enter, so there is no spin drift.
    #[default]
    PointMass,
    /// The modified point-mass model of McCoy Ch. 9, §9.7: the point-mass
    /// equations plus the lift, Magnus force and yaw drag due to the yaw of
    /// repose, and the integrated spin rate. Spin drift is the deflection
    /// this produces; it is not added as a separate term.
    ///
    /// The projectile needs [`SpinProperties`] with spin damping, lift
    /// force and overturning moment tables, plus the data its
    /// [`YawOfRepose`] variant names.
    ModifiedPointMass {
        /// How the yaw of repose is computed.
        yaw_of_repose: YawOfRepose,
    },
    /// The six-degree-of-freedom rigid-body model of McCoy Ch. 9,
    /// §9.1–9.3 (research mode; feature `six-dof`): the position, velocity,
    /// axis direction and angular momentum of a symmetric projectile are
    /// integrated together under the full aerodynamic force and moment
    /// system of McCoy (9.8) and (9.9). The yawing motion (epicyclic
    /// transients from the launch, the yaw of repose, nonlinear coning) is
    /// computed rather than assumed, so spin drift and aerodynamic jump are
    /// outputs of the motion.
    ///
    /// The projectile needs [`SpinProperties`] with spin damping, lift
    /// force, Magnus force, pitch damping force, yaw drag, overturning
    /// moment, yaw term of the overturning moment, pitch damping moment and
    /// Magnus moment tables (the yaw-dependent Magnus moment is used when
    /// given). Each term is first order in the yawing motion the model
    /// computes (the yaw drag of a few degrees of coning, for example, is
    /// inches of drop at 1000 yd), so none is assumed zero: a table of
    /// zeros neglects one explicitly. The ballistic coefficient must not be
    /// banded, and the aerodynamic jump option must be off. With a fixed
    /// step longer than 1/50 of 2π I_y/(I_x |p₀|), an upper bound of the
    /// fast mode's frequency at the muzzle (McCoy §9.4: about 50 steps per
    /// yaw cycle), the result is [`Error::InvalidParameter`].
    ///
    /// The model is that of a rigid body of revolution with constant mass
    /// and inertia, without rocket or fin-cant terms. Gravity acts along −y
    /// in the flat-earth frame of the other models, with the shot's
    /// constant magnitude or, with
    /// [`Shot::with_normal_gravity`](crate::trajectory::Shot::with_normal_gravity),
    /// the WGS 84 normal gravity at the projectile's position (the book's
    /// spherical-earth approximations (9.17)–(9.18) are not used). Its
    /// validity is that of the coefficient data: the yaw-dependent tables
    /// are not extrapolated beyond their angles.
    ///
    /// The steps must resolve the yawing motion, whose fast mode for a
    /// rifle bullet has a period of a few milliseconds; the adaptive error
    /// control does this through the tolerances on the axis and angular
    /// momentum ([`AdaptiveTolerances`](super::AdaptiveTolerances)), at the
    /// cost of many more steps than the other models. With the default
    /// tolerances the integration error in the .308 example of McCoy
    /// Ex. 9.1 (with a 25 rad/s tip-off, coning up to 5°) is below 0.01 in
    /// in position and 0.001° in yaw at 1000 yd, against a tight-tolerance
    /// reference. With a fixed step the caller must choose a step well below
    /// the period of the fast mode. The axis vector is not renormalised; the
    /// departure of |x⃗| from 1 is reported as a check on the integration.
    ///
    /// The equations, conventions and initial conditions are documented on
    /// [`SixDofLaunch`](super::SixDofLaunch), which gives the initial yaw
    /// and angular velocity.
    #[cfg(feature = "six-dof")]
    SixDegreesOfFreedom(super::six_dof::SixDofLaunch),
}

impl Model {
    /// Whether the model integrates the rigid-body attitude.
    pub(crate) fn is_rigid_body(&self) -> bool {
        #[cfg(feature = "six-dof")]
        if let Self::SixDegreesOfFreedom(_) = self {
            return true;
        }
        false
    }
}

/// The formula for the yaw of repose in [`Model::ModifiedPointMass`].
///
/// All three are quasi-steady solutions of the yawing motion (McCoy
/// §9.7); for a spin-stabilized projectile in flat fire they differ by
/// little (McCoy p. 214).
///
/// All three rest on the moment balance
///
/// ρ v² S d C_Mα α⃗_R + ρ S d² C_Mpα p v (i × α⃗_R) = −2 I_x p (v⃗ × dv⃗/dt)/v²,
///
/// with i = v⃗/v, v⃗ the velocity relative to the air and dv⃗/dt from (9.59)
/// with the same α⃗_R (C_Mpα = 0 in the classical and Bradley forms, and
/// also C_Npα = 0 in the classical form). For given coefficients this is
/// linear in α⃗_R and is solved exactly; it is equivalent to (9.56), (9.57)
/// and (9.61) and, unlike (9.56), stays defined when C_Lα = C_Npα = 0. Only
/// the dependence of C_Mα and C_Mpα on the yaw is iterated (a scalar
/// equation in sin²α_t, solved by the secant method) until the yaw of
/// repose is self-consistent to 1e-12 relative (1e-18 absolute); if that
/// takes more than 50 iterations (possible where C_Mpα varies steeply with
/// the yaw, as near the summit of a high-angle trajectory) the result is
/// [`Error::YawOfReposeNotConverged`].
///
/// The model assumes a small yaw of repose (cos α_t is taken as 1, and lift
/// and Magnus force are linear in the yaw). A yaw of repose above the
/// shot's limit ([`Shot::with_yaw_of_repose_limit`](super::Shot::with_yaw_of_repose_limit),
/// default 5°) is [`Error::YawOfReposeTooLarge`].
///
/// Two effects McCoy (and Lieske and Reiter) neglect in the derivation are
/// kept, as exact parts of the same balance: the rate of change of the wind
/// seen by the projectile, so that dv⃗/dt = dV⃗/dt − dW⃗/dt (the book assumes
/// a constant wind), and the rotation of the earth. The gyroscopic term
/// needs the inertial rate of turn of the air-relative velocity, which in
/// the earth frame is that frame's rate plus Ω⃗ × i, and the inertial spin
/// p + Ω⃗·i; with the Coriolis acceleration Λ⃗ = −2 Ω⃗ × V⃗ in dV⃗/dt the net
/// turning rate due to the earth is −Ω⃗ perpendicular to i. In Bradley's
/// form these enter through G⃗ = g⃗ + Λ⃗ + Ω⃗ × v⃗ − dW⃗/dt in place of
/// g⃗ + Λ⃗. The trajectory acceleration itself uses Λ⃗ only, as in the
/// point-mass model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum YawOfRepose {
    /// McCoy (9.56), with the Magnus force and Magnus moment (the
    /// default), solved together with (9.59). Needs
    /// the Magnus force table and a Magnus moment table (the
    /// yaw-dependent one is used when given).
    #[default]
    LieskeReiter,
    /// McCoy (9.57), the classical form without the Magnus force or
    /// moment, solved together with (9.59). The
    /// Magnus force is not applied to the path.
    Classical,
    /// McCoy (9.61) (Bradley's form): the closed-form solution of (9.57)
    /// with the lift and Magnus force of (9.59), without the Magnus moment.
    /// Needs the Magnus force table.
    Bradley,
}

/// The local state for the yaw of repose, SI units.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ReposeInputs {
    /// Air density, kg/m³.
    pub density: f64,
    /// Mach number.
    pub mach: f64,
    /// Velocity relative to the air v⃗, m/s.
    pub air_velocity: [f64; 3],
    /// Spin rate p relative to the earth, rad/s (Magnus terms, stability).
    pub spin: f64,
    /// Inertial spin rate p + Ω⃗·i for the gyroscopic term, rad/s (equal to
    /// `spin` without the earth's rotation).
    pub gyroscopic_spin: f64,
    /// The non-aerodynamic part of the inertial turning of v⃗:
    /// g⃗ + Λ⃗ + Ω⃗ × v⃗ − dW⃗/dt, m/s².
    pub forcing: [f64; 3],
    /// The largest yaw of repose accepted, rad (in (0, π/2)).
    pub limit: f64,
}

/// The yaw of repose and the accelerations it causes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Repose {
    /// α⃗_R (dimensionless, |α⃗_R| = sin α_t).
    pub yaw: [f64; 3],
    /// Lift, Magnus force and yaw drag due to α⃗_R, m/s².
    pub acceleration: [f64; 3],
}

/// Iteration limit and convergence criterion of the fixed point.
const MAX_ITERATIONS: usize = 50;
const RELATIVE_CHANGE: f64 = 1e-12;
/// The target the secant iteration aims for before it accepts
/// [`RELATIVE_CHANGE`] on stagnation (rounding then limits it).
const RELATIVE_TARGET: f64 = 1e-15;
const ABSOLUTE_CHANGE: f64 = 1e-18;

fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: &[f64; 3]) -> f64 {
    libm::sqrt(dot(a, a))
}

fn scaled(k: f64, a: &[f64; 3]) -> [f64; 3] {
    [k * a[0], k * a[1], k * a[2]]
}

fn sum(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn missing(data: &'static str) -> Error {
    Error::MissingProjectileData { data }
}

/// Checks that the spin properties hold every table the variant needs.
pub(crate) fn check_data(spin: Option<&SpinProperties>, variant: YawOfRepose) -> Result<(), Error> {
    let spin = spin.ok_or(missing(
        "spin properties (for the modified point-mass model)",
    ))?;
    spin.spin_damping().ok_or(missing(
        "a spin damping coefficient table (for the modified point-mass model)",
    ))?;
    spin.lift_force().ok_or(missing(
        "a lift force coefficient table (for the modified point-mass model)",
    ))?;
    spin.overturning_moment().ok_or(missing(
        "an overturning moment coefficient table (for the modified point-mass model)",
    ))?;
    match variant {
        YawOfRepose::LieskeReiter => {
            spin.magnus_force().ok_or(missing(
                "a Magnus force coefficient table (for the Lieske–Reiter yaw of repose)",
            ))?;
            if spin.magnus_moment().is_none() && spin.yaw_dependent_magnus_moment().is_none() {
                return Err(missing(
                    "a Magnus moment coefficient table (for the Lieske–Reiter yaw of repose)",
                ));
            }
        }
        YawOfRepose::Bradley => {
            spin.magnus_force().ok_or(missing(
                "a Magnus force coefficient table (for the Bradley yaw of repose)",
            ))?;
        }
        YawOfRepose::Classical => {}
    }
    Ok(())
}

/// The coefficients that depend on the Mach number only.
struct MachCoefficients {
    lift_force: f64,
    overturning_moment: f64,
    overturning_moment_yaw_term: f64,
    magnus_force: f64,
    yaw_drag: f64,
}

/// Solves for the yaw of repose at one state and returns it with the
/// accelerations it causes, or `None` where there is no aerodynamic
/// moment to balance (zero air density or airspeed), where those
/// accelerations vanish too.
///
/// With the coefficients fixed the balance is linear in α⃗_R and solved
/// exactly; only the dependence of C_Mα and C_Mpα on sin²α_t = |α⃗_R|² is
/// iterated (secant method on that scalar, from zero yaw) until the yaw of
/// repose is self-consistent to 1e-12 relative (absolute floor 1e-18), for
/// at most 50 iterations. A yaw of repose above `inputs.limit` is an
/// error.
pub(crate) fn yaw_of_repose(
    spin: &SpinProperties,
    variant: YawOfRepose,
    inputs: &ReposeInputs,
) -> Result<Option<Repose>, Error> {
    let limit_sine = libm::sin(inputs.limit);
    let rho = inputs.density;
    let v_vec = inputs.air_velocity;
    let v = norm(&v_vec);
    if rho == 0.0 || v == 0.0 {
        return Ok(None);
    }
    let mach = inputs.mach;
    let p = inputs.spin;
    let d = spin.diameter().meters();
    let m = spin.mass().kilograms();
    let ix = spin.axial_moment_of_inertia().kilogram_square_meters();
    let iy = spin.transverse_moment_of_inertia().kilogram_square_meters();
    let area = PI * d * d / 4.0;
    let table = |t: Option<&crate::stability::CoefficientTable>| -> Result<f64, Error> {
        match t {
            Some(t) => t.coefficient(mach),
            None => Ok(0.0),
        }
    };
    let c = MachCoefficients {
        lift_force: table(spin.lift_force())?,
        overturning_moment: table(spin.overturning_moment())?,
        overturning_moment_yaw_term: table(spin.overturning_moment_yaw_term())?,
        magnus_force: match variant {
            YawOfRepose::Classical => 0.0,
            _ => table(spin.magnus_force())?,
        },
        yaw_drag: table(spin.yaw_drag())?,
    };
    // The model holds only for a gyroscopically stable projectile:
    // S_g = I_x² p² / (2 ρ I_y S d v² C_Mα) > 1 (McCoy (10.85)), with the
    // zero-yaw C_Mα; a statically stable one (C_Mα ≤ 0) always is.
    if c.overturning_moment > 0.0 {
        let sg = ix * ix * p * p / (2.0 * rho * iy * area * d * v * v * c.overturning_moment);
        if sg <= 1.0 {
            return Err(Error::GyroscopicallyUnstable {
                stability_factor: sg,
            });
        }
    }
    let i_vec = scaled(1.0 / v, &v_vec);
    // Factors of (9.59): lift L = ρ S C_Lα v²/(2m), Magnus force
    // N = ρ S d C_Npα p/(2m), yaw drag ρ S C_Dδ² v/(2m) (times sin²α_t).
    let lift = rho * area * c.lift_force * v * v / (2.0 * m);
    let magnus = rho * area * d * c.magnus_force * p / (2.0 * m);
    let yaw_drag = rho * area * c.yaw_drag * v / (2.0 * m);
    let aerodynamic = |a: &[f64; 3]| -> [f64; 3] {
        let s2 = dot(a, a);
        sum(
            &sum(&scaled(lift, a), &scaled(magnus, &cross(&v_vec, a))),
            &scaled(-yaw_drag * s2, &v_vec),
        )
    };
    // R⃗′ = −(2 I_x p/v²)(v⃗ × G⃗): the part of R⃗ that does not depend on α⃗_R.
    let pg = inputs.gyroscopic_spin;
    let k1 = 2.0 * ix * pg / v;
    let r = scaled(-2.0 * ix * pg / (v * v), &cross(&v_vec, &inputs.forcing));
    let ir = cross(&i_vec, &r);
    // The balance solved exactly with the coefficients taken at sin²α_t = s2
    // (see the module documentation for the derivation).
    let solve = |s2: f64| -> Result<[f64; 3], Error> {
        let overturning = c.overturning_moment + c.overturning_moment_yaw_term * s2;
        let cm = rho * v * v * area * d * overturning;
        let cmp = if variant == YawOfRepose::LieskeReiter {
            let magnus_moment = match spin.yaw_dependent_magnus_moment() {
                Some(t) => t.coefficient(
                    mach,
                    crate::units::Angle::from_radians(libm::asin(libm::fmin(libm::sqrt(s2), 1.0))),
                )?,
                None => table(spin.magnus_moment())?,
            };
            rho * area * d * d * magnus_moment * p * v
        } else {
            0.0
        };
        let big_p = cm - k1 * magnus * v;
        let big_q = cmp + k1 * lift;
        let denominator = big_p * big_p + big_q * big_q;
        if denominator == 0.0 {
            return Err(Error::InvalidParameter {
                parameter: "overturning moment coefficient",
                value: overturning,
                expected: "a non-zero C_Mα (or Magnus moment) for the yaw of repose",
            });
        }
        Ok([
            (big_p * r[0] - big_q * ir[0]) / denominator,
            (big_p * r[1] - big_q * ir[1]) / denominator,
            (big_p * r[2] - big_q * ir[2]) / denominator,
        ])
    };
    // Only the dependence of C_Mα and C_Mpα on sin²α_t is iterated. It is a
    // scalar fixed point s = F(s) = |α⃗_R(s)|², solved by the secant method
    // on F(s) − s from s = 0 (falling back to the plain step F(s) where the
    // secant step is undefined or leaves [0, 1)), which converges even where
    // the plain iteration contracts slowly or not at all. It stops when
    // |F(s) − s| ≤ 2·10⁻¹⁵ F(s), or when it is within 2·10⁻¹² F(s) and has
    // stopped decreasing (rounding level), so that the yaw of repose is
    // self-consistent to 1e-12 relative at worst and its value varies
    // smoothly along the path; or when F(s) ≤ 10⁻³⁶ (1e-18 absolute).
    let too_large = |f: f64| Error::YawOfReposeTooLarge {
        yaw_rad: libm::asin(libm::fmin(libm::sqrt(f), 1.0)),
        limit_rad: libm::asin(limit_sine),
    };
    let size_ok = |a: &[f64; 3]| -> Result<f64, Error> {
        let f = dot(a, a);
        if f.is_finite() && f < 1.0 {
            Ok(f)
        } else if f.is_nan() {
            Err(Error::YawOfReposeNotConverged {
                relative_change: f64::NAN,
            })
        } else {
            Err(too_large(f))
        }
    };
    let mut s_prev = 0.0;
    let mut a = solve(s_prev)?;
    let mut f_prev = size_ok(&a)?;
    let mut g_prev = f_prev - s_prev;
    let mut s_now = f_prev;
    let mut residual = f64::INFINITY;
    let mut g_before = f64::INFINITY;
    for _ in 0..MAX_ITERATIONS {
        let g = libm::fabs(g_prev);
        // Converged: at the target, or within 1e-12 and no longer
        // improving (rounding level), or at the absolute floor.
        if g <= 2.0 * RELATIVE_TARGET * f_prev
            || (g <= 2.0 * RELATIVE_CHANGE * f_prev && g >= g_before)
            || f_prev <= ABSOLUTE_CHANGE * ABSOLUTE_CHANGE
        {
            if libm::sqrt(f_prev) > limit_sine {
                return Err(too_large(f_prev));
            }
            return Ok(Some(Repose {
                yaw: a,
                acceleration: aerodynamic(&a),
            }));
        }
        let a_now = solve(s_now)?;
        let f_now = size_ok(&a_now)?;
        let g_now = f_now - s_now;
        residual = if f_now > 0.0 {
            libm::fabs(g_now) / (2.0 * f_now)
        } else {
            libm::fabs(g_now)
        };
        let secant = s_now - g_now * (s_now - s_prev) / (g_now - g_prev);
        let s_next = if secant.is_finite() && (0.0..1.0).contains(&secant) {
            secant
        } else {
            f_now
        };
        g_before = g;
        a = a_now;
        s_prev = s_now;
        f_prev = f_now;
        g_prev = g_now;
        s_now = s_next;
    }
    // Not converged. Where the yaw of repose is beyond the limit anyway,
    // that is the more useful report.
    if libm::sqrt(f_prev) > limit_sine {
        return Err(too_large(f_prev));
    }
    Err(Error::YawOfReposeNotConverged {
        relative_change: residual,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use crate::stability::{CoefficientTable, Twist};
    use crate::units::{Length, Mass, MomentOfInertia};

    fn constant(value: f64) -> CoefficientTable {
        CoefficientTable::new(&[(0.0, value), (5.0, value)]).unwrap()
    }

    /// A .308-like bullet with constant coefficients (illustrative values,
    /// not from a source: only the algebra is under test).
    fn bullet(magnus_force: f64, magnus_moment: f64) -> SpinProperties {
        SpinProperties::new(
            Mass::from_grains(168.0),
            Length::from_inches(0.308),
            MomentOfInertia::from_pound_square_inches(0.000_247),
            MomentOfInertia::from_pound_square_inches(0.001_838),
            Twist::right_hand(Length::from_inches(12.0)).unwrap(),
        )
        .unwrap()
        .with_spin_damping(constant(-0.012))
        .with_lift_force(constant(2.0))
        .with_overturning_moment(constant(3.0))
        .with_overturning_moment_yaw_term(constant(-4.3))
        .with_yaw_drag(constant(3.0))
        .with_magnus_force(constant(magnus_force))
        .with_magnus_moment(constant(magnus_moment))
    }

    fn inputs() -> ReposeInputs {
        ReposeInputs {
            density: 1.2,
            mach: 2.0,
            air_velocity: [680.0, 12.0, -3.0],
            spin: 2.0 * PI * 760.0 / Length::from_inches(12.0).meters(),
            gyroscopic_spin: 2.0 * PI * 760.0 / Length::from_inches(12.0).meters(),
            forcing: [0.01, -9.80665, 0.02],
            limit: 5f64.to_radians(),
        }
    }

    /// dV⃗/dt of (9.59) minus the point-mass drag, for a given α⃗_R and
    /// spin properties, written out separately from the solver.
    fn acceleration(
        spin: &SpinProperties,
        x: &ReposeInputs,
        a: &[f64; 3],
        magnus: bool,
    ) -> [f64; 3] {
        let d = spin.diameter().meters();
        let m = spin.mass().kilograms();
        let s = PI * d * d / 4.0;
        let v = norm(&x.air_velocity);
        let cl = spin.lift_force().unwrap().coefficient(x.mach).unwrap();
        let cn = if magnus {
            spin.magnus_force().unwrap().coefficient(x.mach).unwrap()
        } else {
            0.0
        };
        let cd2 = spin.yaw_drag().unwrap().coefficient(x.mach).unwrap();
        let va = cross(&x.air_velocity, a);
        let mut out = [0.0; 3];
        for k in 0..3 {
            out[k] = x.density * s * cl / (2.0 * m) * v * v * a[k]
                + x.density * s * d * cn / (2.0 * m) * x.spin * va[k]
                - x.density * s * cd2 * dot(a, a) / (2.0 * m) * v * x.air_velocity[k]
                + x.forcing[k];
        }
        out
    }

    fn overturning(spin: &SpinProperties, mach: f64, a: &[f64; 3]) -> f64 {
        spin.overturning_moment()
            .unwrap()
            .coefficient(mach)
            .unwrap()
            + spin
                .overturning_moment_yaw_term()
                .unwrap()
                .coefficient(mach)
                .unwrap()
                * dot(a, a)
    }

    #[test]
    fn lieske_reiter_solution_satisfies_the_printed_equation() {
        // McCoy (9.56) evaluated with the converged α⃗_R and dV⃗/dt from
        // (9.59) with that α⃗_R must reproduce α⃗_R. (The drag term of
        // (9.59), parallel to v⃗, does not change v⃗ × dV⃗/dt, so it is left
        // out of `acceleration`.)
        let spin = bullet(0.3, -0.5);
        let x = inputs();
        let a = yaw_of_repose(&spin, YawOfRepose::LieskeReiter, &x)
            .unwrap()
            .unwrap()
            .yaw;
        let d = spin.diameter().meters();
        let m = spin.mass().kilograms();
        let s = PI * d * d / 4.0;
        let ix = spin.axial_moment_of_inertia().kilogram_square_meters();
        let v = norm(&x.air_velocity);
        let p = x.spin;
        let cl = 2.0;
        let cm = overturning(&spin, x.mach, &a);
        let (cn, cmp) = (0.3, -0.5);
        let dv = acceleration(&spin, &x, &a, true);
        // v⃗ × (dV⃗/dt − g⃗): the aerodynamic part, here dV⃗/dt − forcing.
        let aero = [
            dv[0] - x.forcing[0],
            dv[1] - x.forcing[1],
            dv[2] - x.forcing[2],
        ];
        let t1 = cross(&x.air_velocity, &dv);
        let t2 = cross(&x.air_velocity, &aero);
        let den = x.density * s * d * v * v * (v * v * cl * cm + p * p * d * d * cn * cmp);
        for k in 0..3 {
            let printed = (-2.0 * ix * cl * p * t1[k] - 2.0 * m * d * d * p * cmp * t2[k]) / den;
            assert!(
                (printed - a[k]).abs() <= 1e-13 * norm(&a),
                "component {k}: {printed} vs {}",
                a[k]
            );
        }
        // The yaw of repose of a right-hand spin in flat fire points to
        // the right (McCoy p. 196).
        assert!(a[2] > 0.0 && a[2] > 10.0 * a[1].abs());
    }

    #[test]
    fn classical_solution_satisfies_the_printed_equation() {
        // McCoy (9.57) with dV⃗/dt from (9.59) without the Magnus force.
        let spin = bullet(0.3, -0.5);
        let x = inputs();
        let a = yaw_of_repose(&spin, YawOfRepose::Classical, &x)
            .unwrap()
            .unwrap()
            .yaw;
        let d = spin.diameter().meters();
        let s = PI * d * d / 4.0;
        let ix = spin.axial_moment_of_inertia().kilogram_square_meters();
        let v = norm(&x.air_velocity);
        let dv = acceleration(&spin, &x, &a, false);
        let t = cross(&x.air_velocity, &dv);
        let cm = overturning(&spin, x.mach, &a);
        for k in 0..3 {
            let printed = -2.0 * ix * x.spin * t[k] / (x.density * s * d * v.powi(4) * cm);
            assert!((printed - a[k]).abs() <= 1e-13 * norm(&a));
        }
    }

    #[test]
    fn bradley_is_the_closed_form_of_the_self_consistent_balance() {
        // (9.61) is the exact solution of the balance without the Magnus
        // moment (McCoy p. 214; it follows from substituting (9.59) into
        // (9.57) and solving for α⃗_R): with C_Mpα = 0 it equals the Lieske–Reiter
        // solution, and with C_Npα = 0 too it equals the classical one.
        let x = inputs();
        let with_magnus_force = bullet(0.3, 0.0);
        let lr = yaw_of_repose(&with_magnus_force, YawOfRepose::LieskeReiter, &x)
            .unwrap()
            .unwrap();
        let br = yaw_of_repose(&with_magnus_force, YawOfRepose::Bradley, &x)
            .unwrap()
            .unwrap();
        for k in 0..3 {
            assert!((lr.yaw[k] - br.yaw[k]).abs() <= 1e-13 * norm(&lr.yaw));
            assert!(
                (lr.acceleration[k] - br.acceleration[k]).abs() <= 1e-12 * norm(&lr.acceleration)
            );
        }
        let no_magnus = bullet(0.0, 0.0);
        let cl = yaw_of_repose(&no_magnus, YawOfRepose::Classical, &x)
            .unwrap()
            .unwrap();
        let br = yaw_of_repose(&no_magnus, YawOfRepose::Bradley, &x)
            .unwrap()
            .unwrap();
        for k in 0..3 {
            assert!((cl.yaw[k] - br.yaw[k]).abs() <= 1e-13 * norm(&cl.yaw));
        }
    }

    #[test]
    fn bradley_solution_satisfies_the_printed_closed_form() {
        // McCoy (9.61) written out as printed, with G⃗ = forcing and C_Mα at
        // the converged yaw of repose.
        let spin = bullet(0.3, -0.5);
        let x = inputs();
        let a = yaw_of_repose(&spin, YawOfRepose::Bradley, &x)
            .unwrap()
            .unwrap()
            .yaw;
        let d = spin.diameter().meters();
        let m = spin.mass().kilograms();
        let s = PI * d * d / 4.0;
        let ix = spin.axial_moment_of_inertia().kilogram_square_meters();
        let v = norm(&x.air_velocity);
        let cma = overturning(&spin, x.mach, &a);
        let (cla, cnpa) = (2.0, 0.3);
        let pd_v = x.spin * d / v;
        let h_l = (ix / (m * d * d)) * (cla / cma) * pd_v;
        let h_m = (ix / (m * d * d)) * (cnpa / cma) * pd_v * pd_v;
        let h_a = h_l * h_l / (1.0 - h_m) - h_m;
        let gv = cross(&x.forcing, &x.air_velocity);
        let mut g_a = [0.0; 3];
        for k in 0..3 {
            g_a[k] = (x.forcing[k] + h_l * gv[k] / ((1.0 - h_m) * v)) / (1.0 + h_a);
        }
        let b = 2.0 * ix / (x.density * s * d.powi(3) * cma) * pd_v * (d / v.powi(3));
        let printed = scaled(b, &cross(&g_a, &x.air_velocity));
        for k in 0..3 {
            assert!(
                (printed[k] - a[k]).abs() <= 1e-13 * norm(&a),
                "component {k}: {} vs {}",
                printed[k],
                a[k]
            );
        }
    }

    #[test]
    fn large_yaw_of_repose_is_refused() {
        let spin = bullet(0.3, -0.5);
        let mut x = inputs();
        x.limit = 1e-6;
        assert!(matches!(
            yaw_of_repose(&spin, YawOfRepose::LieskeReiter, &x),
            Err(Error::YawOfReposeTooLarge { limit_rad, .. }) if (limit_rad - 1e-6).abs() < 1e-18
        ));
    }

    #[test]
    fn simplified_form_is_the_limit_of_small_lift() {
        // (9.62): with no lift and Magnus terms and no yaw dependence the
        // classical form is α⃗_R = 2 I_x p (G⃗ × v⃗)/(ρ S d v⁴ C_Mα).
        let spin = bullet(0.0, 0.0)
            .with_lift_force(constant(0.0))
            .with_overturning_moment_yaw_term(constant(0.0));
        let x = inputs();
        let a = yaw_of_repose(&spin, YawOfRepose::Classical, &x)
            .unwrap()
            .unwrap();
        let d = spin.diameter().meters();
        let s = PI * d * d / 4.0;
        let ix = spin.axial_moment_of_inertia().kilogram_square_meters();
        let v = norm(&x.air_velocity);
        let gv = cross(&x.forcing, &x.air_velocity);
        for k in 0..3 {
            let expected = 2.0 * ix * x.spin * gv[k] / (x.density * s * d * v.powi(4) * 3.0);
            assert!((expected - a.yaw[k]).abs() <= 1e-14 * norm(&a.yaw));
        }
        // No lift: the only acceleration is the yaw drag along −v⃗.
        let along = dot(&a.acceleration, &x.air_velocity) / v;
        assert!((norm(&a.acceleration) + along).abs() <= 1e-15 * norm(&a.acceleration));
    }

    #[test]
    fn vanishes_without_air_or_spin() {
        let spin = bullet(0.3, -0.5);
        let mut x = inputs();
        x.density = 0.0;
        assert_eq!(
            yaw_of_repose(&spin, YawOfRepose::LieskeReiter, &x).unwrap(),
            None
        );
        let mut x = inputs();
        x.spin = 0.0;
        x.gyroscopic_spin = 0.0;
        // A non-spinning projectile is gyroscopically unstable here.
        assert!(matches!(
            yaw_of_repose(&spin, YawOfRepose::LieskeReiter, &x),
            Err(Error::GyroscopicallyUnstable { .. })
        ));
        // With a stabilizing moment it has no yaw of repose at all.
        let stable = spin.with_overturning_moment(constant(-1.0));
        let r = yaw_of_repose(&stable, YawOfRepose::LieskeReiter, &x)
            .unwrap()
            .unwrap();
        assert_eq!(r.yaw, [0.0; 3]);
    }

    #[test]
    fn missing_data_is_named() {
        let bare = SpinProperties::new(
            Mass::from_grains(168.0),
            Length::from_inches(0.308),
            MomentOfInertia::from_pound_square_inches(0.000_247),
            MomentOfInertia::from_pound_square_inches(0.001_838),
            Twist::right_hand(Length::from_inches(12.0)).unwrap(),
        )
        .unwrap();
        assert!(matches!(
            check_data(None, YawOfRepose::Classical),
            Err(Error::MissingProjectileData { .. })
        ));
        assert!(matches!(
            check_data(Some(&bare), YawOfRepose::Classical),
            Err(Error::MissingProjectileData { data }) if data.contains("spin damping")
        ));
        let partial = bare
            .with_spin_damping(constant(-0.01))
            .with_lift_force(constant(2.0))
            .with_overturning_moment(constant(3.0));
        assert!(check_data(Some(&partial), YawOfRepose::Classical).is_ok());
        assert!(matches!(
            check_data(Some(&partial), YawOfRepose::Bradley),
            Err(Error::MissingProjectileData { data }) if data.contains("Magnus force")
        ));
        let with_force = partial.with_magnus_force(constant(0.0));
        assert!(matches!(
            check_data(Some(&with_force), YawOfRepose::LieskeReiter),
            Err(Error::MissingProjectileData { data }) if data.contains("Magnus moment")
        ));
        assert!(check_data(Some(&with_force), YawOfRepose::Bradley).is_ok());
    }
}
