// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The six-degree-of-freedom rigid-body model of R. L. McCoy, *Modern
//! Exterior Ballistics*, Ch. 9, §9.1–9.3 (originally Lieske and McCoy, BRL
//! Report No. 1244).
//!
//! The equations are documented on [`SixDofLaunch`].

use core::f64::consts::PI;

use crate::error::Error;
use crate::stability::{CoefficientTable, SpinProperties};
use crate::units::{Angle, AngularVelocity};

/// The launch of the six-degree-of-freedom model: the initial orientation
/// of the projectile's axis relative to the bore and its initial angular
/// velocity, in the conventions of McCoy Ch. 9, §9.3.
///
/// All four default to zero: the axis along the bore and no transverse
/// angular velocity. The spin at the muzzle is always p₀ = 2π V₀/(twist
/// length), with V₀ the muzzle speed relative to the ground.
///
/// The pitch α₀ and yaw β₀ are measured from the bore in the vertical and
/// horizontal senses of the earth frame (they are added to the vertical and
/// horizontal departure angles of the bore, McCoy (9.23)), not in the
/// rifle's canted frame. The angular velocities are about the axes y⃗₀ and
/// z⃗₀ of McCoy (9.24)–(9.25): z⃗₀ horizontal and perpendicular to the axis,
/// to the right, and y⃗₀ = z⃗₀ × x⃗₀, upward. A positive ω_y0 turns the nose
/// to the left, a positive ω_z0 turns it up (McCoy p. 192). In practice they
/// are chosen to reproduce an observed first maximum yaw.
///
///
/// # The model
///
/// The state is the position X⃗, the velocity V⃗ relative to the ground, the
/// unit vector x⃗ along the projectile's axis of symmetry (tail to nose) and
/// the angular momentum divided by the transverse moment of inertia,
/// h⃗ = H⃗/I_y (McCoy (9.4)), all in the earth-fixed frame of the trajectory
/// (x downrange, y up, z right). With v⃗ = V⃗ − W⃗ the velocity relative to
/// the air, v = |v⃗|, S = π d²/4 and p = (I_y/I_x)(h⃗·x⃗) the spin rate
/// (McCoy (9.6)), the equations are McCoy (9.8), (9.9) and (9.7) without
/// the rocket terms. Several printed forms in the book contain misprints;
/// the dimensionally consistent forms are used: the lift factor
/// ρ S C_Lα/(2m) (without a factor v, as in the restatement of §9.7), and
/// the pitch damping sums C_Nq + C_Nα̇ and C_Mq + C_Mα̇ (with the dot over
/// α):
///
/// dV⃗/dt = −(ρ v S C_D/2m) v⃗ + (ρ S C_Lα/2m)[v² x⃗ − (v⃗·x⃗) v⃗]
///         − (ρ S d C_Npα p/2m)(x⃗ × v⃗) + (ρ v S d (C_Nq + C_Nα̇)/2m)(h⃗ × x⃗)
///         + g⃗ + Λ⃗,
///
/// dh⃗/dt = (ρ v S d² C_lp p/2I_y) x⃗ + (ρ v S d C_Mα/2I_y)(v⃗ × x⃗)
///         + (ρ S d² C_Mpα p/2I_y)[v⃗ − (v⃗·x⃗) x⃗]
///         + (ρ v S d² (C_Mq + C_Mα̇)/2I_y)[h⃗ − (h⃗·x⃗) x⃗],
///
/// dx⃗/dt = h⃗ × x⃗,   dX⃗/dt = V⃗.
///
/// (In (9.9) the spin damping and Magnus moment terms are written with
/// (h⃗·x⃗)/I_x = p/I_y.) The coefficients are taken at the local Mach number
/// M = v/a and the total angle of attack α_t, the angle between x⃗ and v⃗
/// (cos α_t = v⃗·x⃗/v): C_D = C_D0 + C_Dδ² sin²α_t, C_Mα = C_Mα0 + C_Mα2
/// sin²α_t and C_Mpα(M, α_t) (McCoy Ch. 9, Appendix A); the others depend
/// on M only. The zero-yaw drag comes from the projectile's drag model and
/// ballistic coefficient exactly as in the point-mass model.
///
/// # Rotating earth
///
/// The book's equations hold in a non-rotating frame. When the rotation of
/// the earth is included, the frame of the trajectory turns with angular
/// velocity Ω⃗, and the exact form in that frame is used. h⃗ stays the
/// inertial angular momentum over I_y, expressed in the rotating frame, so
/// that by the transport theorem (dA⃗/dt)_inertial = (dA⃗/dt)_rotating + Ω⃗ × A⃗:
///
/// dh⃗/dt = (moments as above)/I_y − Ω⃗ × h⃗,   dx⃗/dt = (h⃗ − Ω⃗) × x⃗,
///
/// and the aerodynamic terms use the motion relative to the air, which turns
/// with the earth: the spin p = (I_y/I_x)(h⃗·x⃗) − Ω⃗·x⃗ and, in the pitch
/// damping force and moment, the transverse angular velocity relative to
/// the air, (h⃗ − Ω⃗) with its component along x⃗ removed. With Ω⃗ = 0 these
/// are exactly the book's equations. The Coriolis acceleration Λ⃗ = −2Ω⃗ × V⃗
/// (McCoy (9.20)) is added to dV⃗/dt.
///
/// # Initial conditions
///
/// McCoy (9.21)–(9.31): the velocity V₀ b along the bore b, with departure
/// angles φ₀ (vertical, from the horizontal) and θ₀ (horizontal, from the
/// vertical plane of fire) such that b = (cos φ₀ cos θ₀, sin φ₀ cos θ₀,
/// sin θ₀); the axis x⃗₀ at φ₀ + α₀, θ₀ + β₀ for the initial pitch α₀ and
/// yaw β₀; the triad y⃗₀, z⃗₀ of (9.24)–(9.26), z⃗₀ horizontal; the axis rate
/// dx⃗₀/dt = ω_z0 y⃗₀ − ω_y0 z⃗₀ (9.27); and h⃗₀ = (I_x p₀/I_y) x⃗₀ +
/// x⃗₀ × dx⃗₀/dt (9.31) with p₀ = 2π V₀/(twist length). With the earth's
/// rotation the rates are those relative to the ground, and the inertial
/// angular velocity adds Ω⃗: h⃗₀ gains (I_x/I_y)(Ω⃗·x⃗₀) x⃗₀ + Ω⃗ − (Ω⃗·x⃗₀) x⃗₀.
///
/// # Example
///
/// ```
/// use openballistics::trajectory::SixDofLaunch;
/// use openballistics::units::AngularVelocity;
///
/// // McCoy's Example 9.1: 25 rad/s nose-left tip-off.
/// let launch = SixDofLaunch::default()
///     .with_angular_velocity_about_y(AngularVelocity::from_radians_per_second(25.0));
/// # let _ = launch;
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(default)
)]
#[non_exhaustive]
pub struct SixDofLaunch {
    pitch: Angle,
    yaw: Angle,
    angular_velocity_about_y: AngularVelocity,
    angular_velocity_about_z: AngularVelocity,
}

impl SixDofLaunch {
    /// Sets the initial pitch α₀ of the axis above the bore (positive nose
    /// up; default zero; strictly between −90° and +90°).
    #[must_use]
    pub fn with_pitch(mut self, pitch: Angle) -> Self {
        self.pitch = pitch;
        self
    }

    /// Sets the initial yaw β₀ of the axis to the right of the bore
    /// (positive nose right; default zero; strictly between −90° and +90°).
    #[must_use]
    pub fn with_yaw(mut self, yaw: Angle) -> Self {
        self.yaw = yaw;
        self
    }

    /// Sets the initial angular velocity ω_y0 about the upward axis y⃗₀
    /// (positive turning the nose to the left; default zero).
    #[must_use]
    pub fn with_angular_velocity_about_y(mut self, rate: AngularVelocity) -> Self {
        self.angular_velocity_about_y = rate;
        self
    }

    /// Sets the initial angular velocity ω_z0 about the rightward axis z⃗₀
    /// (positive turning the nose up; default zero).
    #[must_use]
    pub fn with_angular_velocity_about_z(mut self, rate: AngularVelocity) -> Self {
        self.angular_velocity_about_z = rate;
        self
    }

    /// The initial pitch α₀.
    #[must_use]
    pub fn pitch(&self) -> Angle {
        self.pitch
    }

    /// The initial yaw β₀.
    #[must_use]
    pub fn yaw(&self) -> Angle {
        self.yaw
    }

    /// The initial angular velocity ω_y0.
    #[must_use]
    pub fn angular_velocity_about_y(&self) -> AngularVelocity {
        self.angular_velocity_about_y
    }

    /// The initial angular velocity ω_z0.
    #[must_use]
    pub fn angular_velocity_about_z(&self) -> AngularVelocity {
        self.angular_velocity_about_z
    }

    /// Checks that the angles are strictly between −90° and +90° and the
    /// rates finite.
    pub(crate) fn check(&self) -> Result<(), Error> {
        for (parameter, value) in [
            ("initial pitch", self.pitch.radians()),
            ("initial yaw", self.yaw.radians()),
        ] {
            if !(value.is_finite() && libm::fabs(value) < PI / 2.0) {
                return Err(Error::InvalidParameter {
                    parameter,
                    value,
                    expected: "an angle strictly between −90° and +90°, in radians",
                });
            }
        }
        for (parameter, value, expected) in [
            (
                "initial angular velocity about y",
                self.angular_velocity_about_y.radians_per_second(),
                "a finite angular velocity (rad/s)",
            ),
            (
                "initial angular velocity about z",
                self.angular_velocity_about_z.radians_per_second(),
                "a finite angular velocity (rad/s)",
            ),
        ] {
            if !value.is_finite() {
                return Err(Error::InvalidParameter {
                    parameter,
                    value,
                    expected,
                });
            }
        }
        Ok(())
    }
}

pub(crate) fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(crate) fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn scaled(k: f64, a: &[f64; 3]) -> [f64; 3] {
    [k * a[0], k * a[1], k * a[2]]
}

fn sum(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn difference(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn missing(data: &'static str) -> Error {
    Error::MissingProjectileData { data }
}

/// Checks that the spin properties hold every table the model needs.
pub(crate) fn check_data(spin: Option<&SpinProperties>) -> Result<(), Error> {
    let spin = spin.ok_or(missing(
        "spin properties (for the six-degree-of-freedom model)",
    ))?;
    spin.spin_damping().ok_or(missing(
        "a spin damping coefficient table (for the six-degree-of-freedom model)",
    ))?;
    spin.lift_force().ok_or(missing(
        "a lift force coefficient table (for the six-degree-of-freedom model)",
    ))?;
    spin.overturning_moment().ok_or(missing(
        "an overturning moment coefficient table (for the six-degree-of-freedom model)",
    ))?;
    spin.magnus_force().ok_or(missing(
        "a Magnus force coefficient table (for the six-degree-of-freedom model)",
    ))?;
    spin.pitch_damping_force().ok_or(missing(
        "a pitch damping force coefficient table (for the six-degree-of-freedom model)",
    ))?;
    spin.pitch_damping().ok_or(missing(
        "a pitch damping moment coefficient table (for the six-degree-of-freedom model)",
    ))?;
    spin.yaw_drag().ok_or(missing(
        "a yaw drag coefficient table (for the six-degree-of-freedom model; zeros to neglect it)",
    ))?;
    spin.overturning_moment_yaw_term().ok_or(missing(
        "an overturning moment yaw term table (for the six-degree-of-freedom model; zeros to \
         neglect it)",
    ))?;
    if spin.magnus_moment().is_none() && spin.yaw_dependent_magnus_moment().is_none() {
        return Err(missing(
            "a Magnus moment coefficient table (for the six-degree-of-freedom model)",
        ));
    }
    Ok(())
}

/// The initial axis x⃗₀ and h⃗₀ = H⃗₀/I_y (McCoy (9.23)–(9.31)) for a bore
/// direction `bore` (unit vector), a muzzle spin `spin` (rad/s, relative to
/// the ground) and the earth's angular velocity `rotation` (zero when the
/// rotation of the earth is not included).
///
/// # Errors
///
/// [`Error::InvalidParameter`] when the initial axis is vertical, where the
/// horizontal z⃗₀ of (9.25) is undefined (Q = 0 in (9.26)).
pub(crate) fn initial_conditions(
    properties: &SpinProperties,
    launch: &SixDofLaunch,
    bore: &[f64; 3],
    spin: f64,
    rotation: &[f64; 3],
) -> Result<([f64; 3], [f64; 3]), Error> {
    // Departure angles of the bore: b = (cos φ₀ cos θ₀, sin φ₀ cos θ₀, sin θ₀)
    // (McCoy (9.21)), with cos θ₀ ≥ 0.
    let theta0 = libm::asin(bore[2].clamp(-1.0, 1.0));
    let phi0 = libm::atan2(bore[1], bore[0]);
    let phi = phi0 + launch.pitch.radians();
    let theta = theta0 + launch.yaw.radians();
    let (sp, cp) = (libm::sin(phi), libm::cos(phi));
    let (st, ct) = (libm::sin(theta), libm::cos(theta));
    // (9.23)
    let x0 = [cp * ct, sp * ct, st];
    // (9.26)
    let q = st * st + ct * ct * cp * cp;
    if !(q > 0.0 && q.is_finite()) {
        return Err(Error::InvalidParameter {
            parameter: "initial axis direction",
            value: q,
            expected: "an initial axis that is not vertical (McCoy (9.26): Q > 0)",
        });
    }
    let r = 1.0 / libm::sqrt(q);
    // (9.24) and (9.25), the middle element of z⃗₀ being 0.
    let y0 = [
        -r * ct * ct * sp * cp,
        r * (ct * ct * cp * cp + st * st),
        -r * st * ct * sp,
    ];
    let z0 = [-r * st, 0.0, r * ct * cp];
    // (9.27): dx⃗₀/dt = ω_z0 y⃗₀ − ω_y0 z⃗₀, relative to the ground.
    let wy = launch.angular_velocity_about_y.radians_per_second();
    let wz = launch.angular_velocity_about_z.radians_per_second();
    let x0_rate = difference(&scaled(wz, &y0), &scaled(wy, &z0));
    // (9.31), with the inertial spin p₀ + Ω⃗·x⃗₀ and the inertial transverse
    // angular velocity x⃗₀ × dx⃗₀/dt + Ω⃗ − (Ω⃗·x⃗₀) x⃗₀.
    let ix = properties
        .axial_moment_of_inertia()
        .kilogram_square_meters();
    let iy = properties
        .transverse_moment_of_inertia()
        .kilogram_square_meters();
    let omega_axial = dot(rotation, &x0);
    let h0 = sum(
        &sum(
            &scaled(ix * (spin + omega_axial) / iy, &x0),
            &cross(&x0, &x0_rate),
        ),
        &difference(rotation, &scaled(omega_axial, &x0)),
    );
    Ok((x0, h0))
}

/// The spin rate relative to the air (the earth), p = (I_y/I_x)(h⃗·x⃗) − Ω⃗·x⃗
/// (McCoy (9.6) with the earth's rotation removed), rad/s.
pub(crate) fn spin_rate(
    properties: &SpinProperties,
    axis: &[f64; 3],
    momentum: &[f64; 3],
    rotation: &[f64; 3],
) -> f64 {
    let ix = properties
        .axial_moment_of_inertia()
        .kilogram_square_meters();
    let iy = properties
        .transverse_moment_of_inertia()
        .kilogram_square_meters();
    (iy / ix) * dot(momentum, axis) - dot(rotation, axis)
}

/// The angular velocity of the body relative to the earth frame, rad/s:
/// ω⃗ = p x⃗ + (h⃗ − Ω⃗) − ((h⃗ − Ω⃗)·x⃗) x⃗, with p from [`spin_rate`]: the
/// spin about the axis plus the transverse angular velocity (for a unit
/// x⃗, the transverse part is x⃗ × dx⃗/dt).
pub(crate) fn angular_velocity(
    properties: &SpinProperties,
    axis: &[f64; 3],
    momentum: &[f64; 3],
    rotation: &[f64; 3],
) -> [f64; 3] {
    let p = spin_rate(properties, axis, momentum, rotation);
    let q = difference(momentum, rotation);
    sum(
        &scaled(p, axis),
        &difference(&q, &scaled(dot(&q, axis), axis)),
    )
}

/// The local state for the rates, SI units.
#[derive(Debug, Clone, Copy)]
pub(crate) struct RigidInputs {
    /// Air density, kg/m³.
    pub density: f64,
    /// Mach number.
    pub mach: f64,
    /// Velocity relative to the air v⃗, m/s.
    pub air_velocity: [f64; 3],
    /// Axis x⃗.
    pub axis: [f64; 3],
    /// h⃗ = H⃗/I_y, 1/s.
    pub momentum: [f64; 3],
    /// The earth's angular velocity Ω⃗ (zero when not included), rad/s.
    pub rotation: [f64; 3],
}

/// The rates of the rigid-body state.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RigidRates {
    /// The aerodynamic acceleration other than the zero-yaw drag (which the
    /// point-mass part of the solver supplies): yaw drag, lift, Magnus
    /// force and pitch damping force, m/s².
    pub acceleration: [f64; 3],
    /// dx⃗/dt, 1/s.
    pub axis: [f64; 3],
    /// dh⃗/dt, 1/s².
    pub momentum: [f64; 3],
}

/// The coefficient of a table that [`check_data`] has required.
fn required(table: Option<&CoefficientTable>, mach: f64, what: &'static str) -> Result<f64, Error> {
    table.ok_or(missing(what))?.coefficient(mach)
}

/// The rates of McCoy (9.7)–(9.9) at one state (see the module
/// documentation), with the zero-yaw drag left out of the acceleration.
pub(crate) fn rates(
    properties: &SpinProperties,
    inputs: &RigidInputs,
) -> Result<RigidRates, Error> {
    let x = inputs.axis;
    let h = inputs.momentum;
    let omega = inputs.rotation;
    // Transverse rate relative to the air: dx⃗/dt = (h⃗ − Ω⃗) × x⃗.
    let q = difference(&h, &omega);
    let axis_rate = cross(&q, &x);
    let mut momentum_rate = scaled(-1.0, &cross(&omega, &h));
    let rho = inputs.density;
    let v_vec = inputs.air_velocity;
    let v2 = dot(&v_vec, &v_vec);
    let v = libm::sqrt(v2);
    if rho == 0.0 || v == 0.0 {
        // Every aerodynamic term carries ρ, and every one vanishes with v⃗.
        return Ok(RigidRates {
            acceleration: [0.0; 3],
            axis: axis_rate,
            momentum: momentum_rate,
        });
    }
    let mach = inputs.mach;
    let p = spin_rate(properties, &x, &h, &omega);
    let d = properties.diameter().meters();
    let m = properties.mass().kilograms();
    let iy = properties
        .transverse_moment_of_inertia()
        .kilogram_square_meters();
    let area = PI * d * d / 4.0;
    // Total angle of attack: sin α_t = |x⃗ × v⃗|/v, cos α_t = v⃗·x⃗/v.
    let along = dot(&v_vec, &x);
    let xv = cross(&x, &v_vec);
    let xv2 = dot(&xv, &xv);
    let sin2 = xv2 / v2;
    let alpha_t = Angle::from_radians(libm::atan2(libm::sqrt(xv2), along));
    let yaw_drag = required(properties.yaw_drag(), mach, "a yaw drag coefficient table")?;
    let lift = required(
        properties.lift_force(),
        mach,
        "a lift force coefficient table",
    )?;
    let magnus_force = required(
        properties.magnus_force(),
        mach,
        "a Magnus force coefficient table",
    )?;
    let damping_force = required(
        properties.pitch_damping_force(),
        mach,
        "a pitch damping force coefficient table",
    )?;
    let spin_damping = required(
        properties.spin_damping(),
        mach,
        "a spin damping coefficient table",
    )?;
    let overturning = required(
        properties.overturning_moment(),
        mach,
        "an overturning moment coefficient table",
    )? + required(
        properties.overturning_moment_yaw_term(),
        mach,
        "an overturning moment yaw term table",
    )? * sin2;
    let magnus_moment = match properties.yaw_dependent_magnus_moment() {
        Some(t) => t.coefficient(mach, alpha_t)?,
        None => required(
            properties.magnus_moment(),
            mach,
            "a Magnus moment coefficient table",
        )?,
    };
    let damping_moment = required(
        properties.pitch_damping(),
        mach,
        "a pitch damping moment coefficient table",
    )?;
    // (9.8) without the zero-yaw drag and without g⃗ and Λ⃗.
    let f = rho * area / (2.0 * m);
    let lift_direction = difference(&scaled(v2, &x), &scaled(along, &v_vec));
    let acceleration = sum(
        &sum(
            &scaled(-f * yaw_drag * sin2 * v, &v_vec),
            &scaled(f * lift, &lift_direction),
        ),
        &sum(
            &scaled(-f * d * magnus_force * p, &xv),
            &scaled(f * v * d * damping_force, &axis_rate),
        ),
    );
    // (9.9) without the rocket and fin-cant terms.
    let g = rho * area * d / (2.0 * iy);
    let transverse_air = difference(&v_vec, &scaled(along, &x));
    let transverse_rate = difference(&q, &scaled(dot(&q, &x), &x));
    let moments = sum(
        &sum(
            &scaled(g * v * d * spin_damping * p, &x),
            &scaled(g * v * overturning, &cross(&v_vec, &x)),
        ),
        &sum(
            &scaled(g * d * magnus_moment * p, &transverse_air),
            &scaled(g * v * d * damping_moment, &transverse_rate),
        ),
    );
    momentum_rate = sum(&momentum_rate, &moments);
    Ok(RigidRates {
        acceleration,
        axis: axis_rate,
        momentum: momentum_rate,
    })
}

/// The total angle of attack α_t = atan2(|x⃗ × v⃗|, x⃗·v⃗) and the angles whose
/// sines are the components of x⃗ along j = k × i (up) and k = (i × ŷ)/|i × ŷ|
/// (horizontal, to the right) with i = v⃗/v: McCoy's pitch α and yaw β
/// (Ch. 9 and Ch. 10, x⃗ = γ i + α j + β k). The components are `None` when
/// v⃗ is vertical; all three are `None` when v⃗ is zero.
#[allow(clippy::type_complexity)]
pub(crate) fn attitude(
    axis: &[f64; 3],
    air_velocity: &[f64; 3],
) -> (Option<Angle>, Option<Angle>, Option<Angle>) {
    let v = libm::sqrt(dot(air_velocity, air_velocity));
    if !(v > 0.0 && v.is_finite()) {
        return (None, None, None);
    }
    let i = scaled(1.0 / v, air_velocity);
    let xi = cross(axis, &i);
    let total = Some(Angle::from_radians(libm::atan2(
        libm::sqrt(dot(&xi, &xi)),
        dot(axis, &i),
    )));
    let horizontal = libm::hypot(i[0], i[2]);
    if horizontal == 0.0 || !horizontal.is_finite() {
        return (total, None, None);
    }
    let k = [-i[2] / horizontal, 0.0, i[0] / horizontal];
    let j = cross(&k, &i);
    let component = |e: &[f64; 3]| {
        Some(Angle::from_radians(libm::asin(
            dot(axis, e).clamp(-1.0, 1.0),
        )))
    };
    (total, component(&j), component(&k))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use crate::stability::Twist;
    use crate::units::{Length, Mass, MomentOfInertia};

    fn constant(value: f64) -> CoefficientTable {
        CoefficientTable::new(&[(0.0, value), (5.0, value)]).unwrap()
    }

    /// A .308-like bullet with constant, arbitrary coefficients (not from a
    /// source: only the algebra is under test).
    fn bullet() -> SpinProperties {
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
        .with_magnus_force(constant(0.3))
        .with_pitch_damping_force(constant(0.7))
        .with_pitch_damping(constant(-5.0))
        .with_magnus_moment(constant(-0.5))
    }

    fn inputs() -> RigidInputs {
        let x = [0.99, 0.02, 0.05];
        let n = libm::sqrt(dot(&x, &x));
        RigidInputs {
            density: 1.2,
            mach: 2.0,
            air_velocity: [680.0, 12.0, -3.0],
            axis: scaled(1.0 / n, &x),
            momentum: [300.0, 20.0, -11.0],
            rotation: [0.0; 3],
        }
    }

    /// McCoy (9.10)–(9.15) in components, with the shorthand groups of
    /// p. 190 (corrected lift factor ρ S C_Lα/(2m)), written separately
    /// from the vector form under test. No rocket or fin-cant terms.
    fn component_form(spin: &SpinProperties, i: &RigidInputs) -> ([f64; 3], [f64; 3]) {
        let (v1, v2, v3) = (i.air_velocity[0], i.air_velocity[1], i.air_velocity[2]);
        let (x1, x2, x3) = (i.axis[0], i.axis[1], i.axis[2]);
        let (h1, h2, h3) = (i.momentum[0], i.momentum[1], i.momentum[2]);
        let v = (v1 * v1 + v2 * v2 + v3 * v3).sqrt();
        let cos_a = (v1 * x1 + v2 * x2 + v3 * x3) / v;
        let ix = spin.axial_moment_of_inertia().kilogram_square_meters();
        let iy = spin.transverse_moment_of_inertia().kilogram_square_meters();
        let ixp_iy = h1 * x1 + h2 * x2 + h3 * x3;
        let p = iy / ix * ixp_iy;
        let d = spin.diameter().meters();
        let m = spin.mass().kilograms();
        let s = PI * d * d / 4.0;
        let rho = i.density;
        let sin2 = 1.0 - cos_a * cos_a;
        // Yaw drag only (the zero-yaw part is the point-mass solver's).
        let cd = 3.0 * sin2;
        let cma = 3.0 - 4.3 * sin2;
        let c_d = rho * v * s * cd / (2.0 * m);
        let c_l = rho * s * 2.0 / (2.0 * m);
        let c_np = rho * s * d * 0.3 * p / (2.0 * m);
        let c_nq = rho * v * s * d * 0.7 / (2.0 * m);
        let c_lp = rho * v * s * d * d * -0.012 * p / (2.0 * iy);
        let c_ma = rho * v * s * d * cma / (2.0 * iy);
        let c_mp = rho * s * d * d * -0.5 * p / (2.0 * iy);
        let c_mq = rho * v * s * d * d * -5.0 / (2.0 * iy);
        let dv = [
            -c_d * v1 + c_l * (v * v * x1 - v * v1 * cos_a) - c_np * (x2 * v3 - x3 * v2)
                + c_nq * (h2 * x3 - h3 * x2),
            -c_d * v2 + c_l * (v * v * x2 - v * v2 * cos_a) - c_np * (x3 * v1 - x1 * v3)
                + c_nq * (h3 * x1 - h1 * x3),
            -c_d * v3 + c_l * (v * v * x3 - v * v3 * cos_a) - c_np * (x1 * v2 - x2 * v1)
                + c_nq * (h1 * x2 - h2 * x1),
        ];
        let dh = [
            c_lp * x1
                + c_ma * (v2 * x3 - v3 * x2)
                + c_mp * (v1 - v * x1 * cos_a)
                + c_mq * (h1 - ixp_iy * x1),
            c_lp * x2
                + c_ma * (v3 * x1 - v1 * x3)
                + c_mp * (v2 - v * x2 * cos_a)
                + c_mq * (h2 - ixp_iy * x2),
            c_lp * x3
                + c_ma * (v1 * x2 - v2 * x1)
                + c_mp * (v3 - v * x3 * cos_a)
                + c_mq * (h3 - ixp_iy * x3),
        ];
        (dv, dh)
    }

    #[test]
    fn rates_match_the_component_form() {
        let spin = bullet();
        let i = inputs();
        let r = rates(&spin, &i).unwrap();
        let (dv, dh) = component_form(&spin, &i);
        let nv = libm::sqrt(dot(&dv, &dv));
        let nh = libm::sqrt(dot(&dh, &dh));
        for k in 0..3 {
            assert!(
                (r.acceleration[k] - dv[k]).abs() <= 1e-12 * nv,
                "dV/dt {k}: {} vs {}",
                r.acceleration[k],
                dv[k]
            );
            assert!(
                (r.momentum[k] - dh[k]).abs() <= 1e-12 * nh,
                "dh/dt {k}: {} vs {}",
                r.momentum[k],
                dh[k]
            );
        }
        // (9.32): dx⃗/dt = h⃗ × x⃗ in components.
        let (x, h) = (i.axis, i.momentum);
        let dx = [
            h[1] * x[2] - h[2] * x[1],
            h[2] * x[0] - h[0] * x[2],
            h[0] * x[1] - h[1] * x[0],
        ];
        assert_eq!(r.axis, dx);
    }

    #[test]
    fn overturning_moment_raises_a_nose_up_axis() {
        // McCoy p. 189 check: v⃗ along +x, nose up, C_Mα > 0: the moment
        // v⃗ × x⃗ points along +z, which increases the pitch.
        let spin = bullet()
            .with_magnus_moment(constant(0.0))
            .with_pitch_damping(constant(0.0))
            .with_spin_damping(constant(0.0));
        let i = RigidInputs {
            density: 1.2,
            mach: 2.0,
            air_velocity: [680.0, 0.0, 0.0],
            axis: [0.1f64.cos(), 0.1f64.sin(), 0.0],
            momentum: [0.0; 3],
            rotation: [0.0; 3],
        };
        let r = rates(&spin, &i).unwrap();
        assert!(r.momentum[2] > 0.0 && r.momentum[0].abs() < 1e-12 && r.momentum[1].abs() < 1e-12);
    }

    #[test]
    fn initial_triad_is_orthonormal_and_follows_the_book() {
        let spin = bullet();
        let bore = {
            let (phi, theta) = (0.2_f64, -0.1_f64);
            [
                phi.cos() * theta.cos(),
                phi.sin() * theta.cos(),
                theta.sin(),
            ]
        };
        let launch = SixDofLaunch::default()
            .with_pitch(Angle::from_radians(0.01))
            .with_yaw(Angle::from_radians(-0.02));
        let (x0, h0) = initial_conditions(&spin, &launch, &bore, 1000.0, &[0.0; 3]).unwrap();
        // (9.23) at φ₀ + α₀ = 0.21, θ₀ + β₀ = −0.12.
        let expected = [
            0.21f64.cos() * (-0.12f64).cos(),
            0.21f64.sin() * (-0.12f64).cos(),
            (-0.12f64).sin(),
        ];
        for k in 0..3 {
            assert!((x0[k] - expected[k]).abs() < 1e-15);
        }
        // No transverse rate: h⃗₀ = (I_x p₀/I_y) x⃗₀.
        let ix = spin.axial_moment_of_inertia().kilogram_square_meters();
        let iy = spin.transverse_moment_of_inertia().kilogram_square_meters();
        for k in 0..3 {
            assert!((h0[k] - ix * 1000.0 / iy * x0[k]).abs() < 1e-12);
        }
        assert!((spin_rate(&spin, &x0, &h0, &[0.0; 3]) - 1000.0).abs() < 1e-10);
    }

    #[test]
    fn initial_rates_have_the_books_signs() {
        // Level bore along +x: y⃗₀ = up, z⃗₀ = right. ω_y0 > 0 turns the nose
        // left (dx⃗/dt along −z), ω_z0 > 0 turns it up (+y) (McCoy p. 192).
        let spin = bullet();
        let bore = [1.0, 0.0, 0.0];
        let ix = spin.axial_moment_of_inertia().kilogram_square_meters();
        let iy = spin.transverse_moment_of_inertia().kilogram_square_meters();
        let left = SixDofLaunch::default()
            .with_angular_velocity_about_y(AngularVelocity::from_radians_per_second(25.0));
        let (x0, h0) = initial_conditions(&spin, &left, &bore, 0.0, &[0.0; 3]).unwrap();
        let dx = cross(&h0, &x0);
        assert!((dx[2] + 25.0).abs() < 1e-12 && dx[0].abs() < 1e-12 && dx[1].abs() < 1e-12);
        let up = SixDofLaunch::default()
            .with_angular_velocity_about_z(AngularVelocity::from_radians_per_second(3.0));
        let (x0, h0) = initial_conditions(&spin, &up, &bore, 500.0, &[0.0; 3]).unwrap();
        let dx = cross(&h0, &x0);
        assert!((dx[1] - 3.0).abs() < 1e-12 && dx[0].abs() < 1e-12 && dx[2].abs() < 1e-12);
        // The spin is unchanged by the transverse rate.
        assert!((dot(&h0, &x0) - ix * 500.0 / iy).abs() < 1e-12);
    }

    #[test]
    fn initial_rates_are_relative_to_the_rotating_earth() {
        let spin = bullet();
        let bore = [0.8, 0.6, 0.0];
        let omega = [3e-5, 5e-5, -2e-5];
        let launch = SixDofLaunch::default()
            .with_angular_velocity_about_y(AngularVelocity::from_radians_per_second(2.0));
        let (x0, h0) = initial_conditions(&spin, &launch, &bore, 1500.0, &omega).unwrap();
        let (x_ref, h_ref) = initial_conditions(&spin, &launch, &bore, 1500.0, &[0.0; 3]).unwrap();
        assert_eq!(x0, x_ref);
        // The axis rate relative to the earth, (h⃗ − Ω⃗) × x⃗, and the relative
        // spin are those of the non-rotating case.
        let rel = cross(&difference(&h0, &omega), &x0);
        let rel_ref = cross(&h_ref, &x_ref);
        for k in 0..3 {
            assert!((rel[k] - rel_ref[k]).abs() < 1e-12);
        }
        assert!((spin_rate(&spin, &x0, &h0, &omega) - 1500.0).abs() < 1e-9);
    }

    #[test]
    fn out_of_range_launch_is_refused() {
        let launch = SixDofLaunch::default().with_pitch(Angle::from_degrees(90.0));
        assert!(matches!(
            launch.check(),
            Err(Error::InvalidParameter {
                parameter: "initial pitch",
                ..
            })
        ));
        let launch = SixDofLaunch::default()
            .with_angular_velocity_about_z(AngularVelocity::from_radians_per_second(f64::NAN));
        assert!(matches!(
            launch.check(),
            Err(Error::InvalidParameter { .. })
        ));
        assert!(SixDofLaunch::default().check().is_ok());
    }

    #[test]
    fn attitude_components() {
        // v⃗ along +x, axis 0.01 rad up and 0.02 rad right (as sines).
        let axis = [
            libm::sqrt(1.0 - 0.01f64.powi(2) - 0.02f64.powi(2)),
            0.01,
            0.02,
        ];
        let (t, a, b) = attitude(&axis, &[700.0, 0.0, 0.0]);
        assert!((a.unwrap().radians() - 0.01f64.asin()).abs() < 1e-15);
        assert!((b.unwrap().radians() - 0.02f64.asin()).abs() < 1e-15);
        assert!((t.unwrap().radians().sin() - 0.0005f64.sqrt()).abs() < 1e-15);
        assert_eq!(attitude(&axis, &[0.0; 3]), (None, None, None));
    }

    #[test]
    fn missing_data_is_named() {
        assert!(matches!(
            check_data(None),
            Err(Error::MissingProjectileData { .. })
        ));
        let spin = bullet();
        assert!(check_data(Some(&spin)).is_ok());
        let without = SpinProperties::new(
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
        .with_magnus_force(constant(0.3))
        .with_pitch_damping(constant(-5.0))
        .with_magnus_moment(constant(-0.5));
        assert!(matches!(
            check_data(Some(&without)),
            Err(Error::MissingProjectileData { data }) if data.contains("pitch damping force")
        ));
    }
}
