// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Tests of the six-degree-of-freedom model of R. L. McCoy, *Modern
//! Exterior Ballistics*, Ch. 9, §9.1–9.3: rigid-body invariants and the
//! closed-form torque-free precession in a vacuum, the exact reduction to
//! the point-mass model when the projectile's attitude exerts no force,
//! agreement with the modified point-mass model, the book's Example 9.1
//! (pp. 194–198) with and without the 25 rad/s tip-off, mirror symmetry of
//! the twist, and the accuracy of the default tolerances.
//!
//! Expected values come from closed-form solutions, from the book, or from
//! an independent six-degree-of-freedom implementation written separately
//! from this library (directly from McCoy (9.8), (9.9), (9.21)–(9.32) and
//! the Appendix A data, with fixed-step RK4 at 2e-5 s, unchanged at 1e-5 s;
//! linear interpolation in Mach number and in α_t²; ICAO sea-level
//! atmosphere; g = 9.806 65 m/s²; no Coriolis; m = 168 gr; no Magnus force
//! or pitch damping force, which the book does not tabulate) and run outside
//! this repository. None comes from this library's own output.

mod support;

use std::f64::consts::PI;

use openballistics::Error;
use openballistics::atmosphere::{StandardAtmosphere, UniformAtmosphere};
use openballistics::drag::DragTable;
use openballistics::effects::EarthRotation;
use openballistics::stability::{CoefficientTable, SpinProperties, Twist};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Model, Projectile, Shot, SixDofLaunch,
    TrajectoryPoint, Wind, YawOfRepose,
};
use openballistics::units::{
    Angle, AngularVelocity, ArealDensity, Density, Length, Mass, Temperature, Velocity,
};

fn tight() -> Integrator {
    Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-13)
            .with_position(Length::from_meters(1e-12))
            .with_velocity(Velocity::from_meters_per_second(1e-12))
            .with_spin(AngularVelocity::from_radians_per_second(1e-12))
            .with_axis(1e-13)
            .with_angular_momentum(AngularVelocity::from_radians_per_second(1e-12)),
    )
}

fn zero_table() -> CoefficientTable {
    CoefficientTable::new(&[(0.0, 0.0), (2.5, 0.0)]).unwrap()
}

fn mass() -> Mass {
    // 168 gr exactly (the printed 0.024008 lb is a rounding slip).
    Mass::from_grains(168.0)
}

fn right_hand(inches: f64) -> Twist {
    Twist::right_hand(Length::from_inches(inches)).unwrap()
}

/// The Example 9.1 bullet with every Appendix A table. The book tabulates
/// neither the Magnus force nor the pitch damping force for it; both are
/// zero, as in the independent implementation.
fn bullet(twist: Twist) -> SpinProperties {
    support::modified_point_mass_properties(mass(), twist).with_pitch_damping_force(zero_table())
}

fn projectile(spin: SpinProperties) -> Projectile<DragTable> {
    Projectile::from_mass_and_diameter(support::drag_table(), mass(), support::diameter(), 1.0)
        .unwrap()
        .with_spin(spin)
}

/// Example 9.1: MV 2600 ft/s, ICAO sea level, no wind, no Coriolis, bore
/// elevation 14.95 NATO mils (50.46′), α₀ = β₀ = 0, ω_z0 = 0.
fn example_9_1(twist: Twist, tip_off: f64) -> Shot<DragTable, StandardAtmosphere> {
    Shot::new(
        projectile(bullet(twist)),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_elevation(Angle::from_nato_mils(14.95))
    .with_model(Model::SixDegreesOfFreedom(
        SixDofLaunch::default()
            .with_angular_velocity_about_y(AngularVelocity::from_radians_per_second(tip_off)),
    ))
}

fn yards(values: &[f64]) -> Vec<Length> {
    values.iter().map(|&y| Length::from_yards(y)).collect()
}

fn at(table: &[TrajectoryPoint], yards: f64) -> &TrajectoryPoint {
    table
        .iter()
        .find(|p| (p.range.yards() - yards).abs() < 1e-9)
        .unwrap()
}

// ---------------------------------------------------------------- vacuum

fn vacuum() -> UniformAtmosphere {
    UniformAtmosphere::new(
        Density::from_kilograms_per_cubic_meter(0.0),
        Velocity::from_meters_per_second(340.0),
        Temperature::from_celsius(15.0),
    )
    .unwrap()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn radians(w: [AngularVelocity; 3]) -> [f64; 3] {
    [
        w[0].radians_per_second(),
        w[1].radians_per_second(),
        w[2].radians_per_second(),
    ]
}

/// A vacuum shot with an arbitrary launch: slow spin (100 in twist at
/// 300 m/s) so that the precession angle over the flight stays moderate,
/// tip-off rates about both axes and an initial pitch and yaw.
fn vacuum_shot() -> Shot<DragTable, UniformAtmosphere> {
    Shot::new(
        projectile(bullet(right_hand(100.0))),
        vacuum(),
        Velocity::from_meters_per_second(300.0),
    )
    .with_elevation(Angle::from_degrees(5.0))
    .with_integrator(tight())
    .with_model(Model::SixDegreesOfFreedom(
        SixDofLaunch::default()
            .with_pitch(Angle::from_degrees(0.5))
            .with_yaw(Angle::from_degrees(-0.3))
            .with_angular_velocity_about_y(AngularVelocity::from_radians_per_second(5.0))
            .with_angular_velocity_about_z(AngularVelocity::from_radians_per_second(-3.0)),
    ))
}

#[test]
fn vacuum_motion_is_free_rigid_body_motion() {
    // With ρ = 0 and no earth rotation, (9.9) gives dh⃗/dt = 0: the angular
    // momentum H⃗ = I_x p x⃗ + I_y ω⃗_⊥ is constant, so are the spin p = ω⃗·x⃗
    // and the rotational energy ½ I_x p² + ½ I_y |ω⃗_⊥|², and the axis obeys
    // dx⃗/dt = h⃗ × x⃗ with h⃗ = H⃗/I_y constant: it precesses rigidly about H⃗
    // at the rate |H⃗|/I_y, x⃗(t) = x⃗₀ cos ωt + (ĥ × x⃗₀) sin ωt +
    // ĥ (ĥ·x⃗₀)(1 − cos ωt) (Rodrigues' rotation, ω = |h⃗|). The centre of
    // mass follows the vacuum parabola (McCoy Ch. 3, (3.9)–(3.14)).
    //
    // The initial state is built here from (9.23)–(9.31) independently of
    // the library. Expected accuracy at the tight tolerance (1e-13 relative):
    // the run takes some 10⁴ steps, so the global error is below 1e-9 of
    // each quantity's scale.
    let shot = vacuum_shot();
    let spin = bullet(right_hand(100.0));
    let ix = spin.axial_moment_of_inertia().kilogram_square_meters();
    let iy = spin.transverse_moment_of_inertia().kilogram_square_meters();
    let v0 = 300.0;
    let g = 9.806_65;
    let phi = 5f64.to_radians();
    let (pa, ya) = (phi + 0.5f64.to_radians(), -0.3f64.to_radians());
    // (9.23)–(9.27), (9.31), θ₀ = 0.
    let x0 = [pa.cos() * ya.cos(), pa.sin() * ya.cos(), ya.sin()];
    let q = ya.sin().powi(2) + ya.cos().powi(2) * pa.cos().powi(2);
    let y0 = [
        -ya.cos().powi(2) * pa.sin() * pa.cos() / q.sqrt(),
        (ya.cos().powi(2) * pa.cos().powi(2) + ya.sin().powi(2)) / q.sqrt(),
        -ya.sin() * ya.cos() * pa.sin() / q.sqrt(),
    ];
    let z0 = [-ya.sin() / q.sqrt(), 0.0, ya.cos() * pa.cos() / q.sqrt()];
    let (wy, wz) = (5.0, -3.0);
    let xdot0 = [
        wz * y0[0] - wy * z0[0],
        wz * y0[1] - wy * z0[1],
        wz * y0[2] - wy * z0[2],
    ];
    let p0 = 2.0 * PI * v0 / Length::from_inches(100.0).meters();
    let c = cross(x0, xdot0);
    let h0 = [
        ix * p0 / iy * x0[0] + c[0],
        ix * p0 / iy * x0[1] + c[1],
        ix * p0 / iy * x0[2] + c[2],
    ];
    let omega = norm(h0);
    let hhat = [h0[0] / omega, h0[1] / omega, h0[2] / omega];
    let w_perp0 = c; // x⃗₀ × dx⃗₀/dt
    let energy0 = 0.5 * ix * p0 * p0 + 0.5 * iy * dot(w_perp0, w_perp0);

    let ranges: Vec<Length> = (0..=8)
        .map(|k| Length::from_meters(12.5 * f64::from(k)))
        .collect();
    let table = shot.trajectory(&ranges).unwrap();
    for pt in &table {
        let xr = pt.range.meters();
        let t = xr / (v0 * phi.cos());
        // Centre of mass.
        assert!(
            (pt.time.seconds() - t).abs() <= 1e-9 * t.max(1e-3),
            "time at {xr} m"
        );
        let y = xr * phi.tan() - g * xr * xr / (2.0 * v0 * v0 * phi.cos().powi(2));
        assert!((pt.height.meters() - y).abs() <= 1e-9, "height at {xr} m");
        assert!(pt.windage.meters().abs() <= 1e-12, "windage at {xr} m");
        // Axis: closed-form precession.
        let axis = pt.axis.unwrap();
        let (s, co) = ((omega * t).sin(), (omega * t).cos());
        let hx = cross(hhat, x0);
        let hdx = dot(hhat, x0);
        for k in 0..3 {
            let expected = x0[k] * co + hx[k] * s + hhat[k] * hdx * (1.0 - co);
            assert!(
                (axis[k] - expected).abs() <= 1e-9,
                "axis component {k} at {xr} m: {} vs {expected}",
                axis[k]
            );
        }
        assert!(pt.axis_length_error.unwrap() <= 1e-9);
        // Spin, angular momentum and rotational energy from the reported
        // angular velocity.
        let w = radians(pt.angular_velocity.unwrap());
        let p = dot(w, axis);
        assert!((p - p0).abs() <= 1e-9 * p0, "spin at {xr} m");
        assert!(
            (pt.spin_rate.unwrap().radians_per_second() - p0).abs() <= 1e-9 * p0,
            "reported spin at {xr} m"
        );
        let w_perp = [w[0] - p * axis[0], w[1] - p * axis[1], w[2] - p * axis[2]];
        for k in 0..3 {
            let big_h = ix * p * axis[k] + iy * w_perp[k];
            assert!(
                (big_h - iy * h0[k]).abs() <= 1e-9 * iy * omega,
                "H component {k} at {xr} m"
            );
        }
        let energy = 0.5 * ix * p * p + 0.5 * iy * dot(w_perp, w_perp);
        assert!(
            (energy - energy0).abs() <= 1e-9 * energy0,
            "energy at {xr} m"
        );
        // The reported angles are those of the axis relative to the
        // velocity (here the ground velocity: no air, no wind).
        let v = [v0 * phi.cos(), v0 * phi.sin() - g * t, 0.0];
        let i = [v[0] / norm(v), v[1] / norm(v), 0.0];
        let k_hat = [-i[2], 0.0, i[0]];
        let k_hat = [k_hat[0] / norm(k_hat), 0.0, k_hat[2] / norm(k_hat)];
        let j_hat = cross(k_hat, i);
        let total = norm(cross(axis, i)).atan2(dot(axis, i));
        assert!((pt.angle_of_attack.unwrap().radians() - total).abs() <= 1e-12);
        let pitch = dot(axis, j_hat).asin();
        let yaw = dot(axis, k_hat).asin();
        assert!((pt.angle_of_attack_vertical.unwrap().radians() - pitch).abs() <= 1e-12);
        assert!((pt.angle_of_attack_horizontal.unwrap().radians() - yaw).abs() <= 1e-12);
    }
    // At the muzzle the axis is at the initial pitch and yaw relative to
    // the bore (here also the velocity): exactly α₀ and β₀ in the book's
    // construction for a level-plane bore (θ₀ = 0).
    let muzzle = &table[0];
    assert!((muzzle.angle_of_attack_horizontal.unwrap().degrees() + 0.3).abs() <= 1e-12);
}

#[test]
fn vacuum_motion_on_the_rotating_earth_conserves_the_inertial_momentum() {
    // With the earth's rotation Ω⃗ and ρ = 0, the inertial angular momentum
    // is constant; in the rotating frame dH⃗/dt = −Ω⃗ × H⃗, so |H⃗| and H⃗·Ω⃗ are
    // constant, and the spin relative to the earth stays p₀ to within
    // (Ω/p)·(precession) ≈ 1e-7 relative. The angular velocity reported is
    // relative to the earth; the inertial one adds Ω⃗ = ω (cos L cos AZ,
    // sin L, −cos L sin AZ) (McCoy (9.20)).
    let latitude = 45f64.to_radians();
    let azimuth = 30f64.to_radians();
    let rate = 7.292_115e-5;
    let omega = [
        rate * latitude.cos() * azimuth.cos(),
        rate * latitude.sin(),
        -rate * latitude.cos() * azimuth.sin(),
    ];
    let shot = vacuum_shot().with_earth_rotation(
        EarthRotation::new(Angle::from_radians(latitude), Angle::from_radians(azimuth)).unwrap(),
    );
    let spin = bullet(right_hand(100.0));
    let ix = spin.axial_moment_of_inertia().kilogram_square_meters();
    let iy = spin.transverse_moment_of_inertia().kilogram_square_meters();
    let ranges: Vec<Length> = (0..=4)
        .map(|k| Length::from_meters(25.0 * f64::from(k)))
        .collect();
    let table = shot.trajectory(&ranges).unwrap();
    let momentum = |pt: &TrajectoryPoint| -> [f64; 3] {
        let x = pt.axis.unwrap();
        let w = radians(pt.angular_velocity.unwrap());
        let wi = [w[0] + omega[0], w[1] + omega[1], w[2] + omega[2]];
        let p = dot(wi, x);
        [
            ix * p * x[0] + iy * (wi[0] - p * x[0]),
            ix * p * x[1] + iy * (wi[1] - p * x[1]),
            ix * p * x[2] + iy * (wi[2] - p * x[2]),
        ]
    };
    let h0 = momentum(&table[0]);
    for pt in &table {
        let h = momentum(pt);
        assert!((norm(h) - norm(h0)).abs() <= 1e-9 * norm(h0));
        assert!((dot(h, omega) - dot(h0, omega)).abs() <= 1e-9 * norm(h0) * rate);
        assert!(pt.axis_length_error.unwrap() <= 1e-9);
    }

    // Closed form. In inertial components the motion is torque-free: h⃗ is
    // constant and x⃗ precesses about it at |h⃗| (see the non-rotating test).
    // The earth frame coincides with an inertial frame at t = 0 and turns
    // at Ω⃗ about the fixed direction Ω̂, so a vector's earth-frame
    // components are its inertial ones turned by −|Ω⃗| t about Ω̂:
    // h⃗(t) = R(Ω̂, −|Ω⃗|t) h⃗₀ and x⃗(t) = R(Ω̂, −|Ω⃗|t) R(ĥ₀, |h⃗₀| t) x⃗₀. At
    // the muzzle the inertial angular velocity is the one relative to the
    // earth (spin p₀ from the twist, transverse x⃗₀ × dx⃗₀/dt from the
    // tip-off) plus Ω⃗, so h⃗₀ = (I_x/I_y)(p₀ + Ω⃗·x⃗₀) x⃗₀ + x⃗₀ × dx⃗₀/dt +
    // Ω⃗ − (Ω⃗·x⃗₀) x⃗₀. A missing or wrong frame term would show here at
    // about Ω t ≈ 1e-5; the integration error at the tight tolerance is
    // below 1e-9.
    let (x0, xdot0, p0) = vacuum_launch();
    let c = cross(x0, xdot0);
    let ox = dot(omega, x0);
    let h0_expected = [
        ix / iy * (p0 + ox) * x0[0] + c[0] + omega[0] - ox * x0[0],
        ix / iy * (p0 + ox) * x0[1] + c[1] + omega[1] - ox * x0[1],
        ix / iy * (p0 + ox) * x0[2] + c[2] + omega[2] - ox * x0[2],
    ];
    let omega_hat = [omega[0] / rate, omega[1] / rate, omega[2] / rate];
    let h0n = norm(h0_expected);
    let h0_hat = [
        h0_expected[0] / h0n,
        h0_expected[1] / h0n,
        h0_expected[2] / h0n,
    ];
    for pt in &table {
        let t = pt.time.seconds();
        let h_expected = rotate(omega_hat, -rate * t, h0_expected);
        let x_expected = rotate(omega_hat, -rate * t, rotate(h0_hat, h0n * t, x0));
        let h = momentum(pt);
        let axis = pt.axis.unwrap();
        for k in 0..3 {
            assert!(
                (h[k] / iy - h_expected[k]).abs() <= 1e-9 * h0n,
                "h component {k} at {t} s"
            );
            assert!(
                (axis[k] - x_expected[k]).abs() <= 1e-9,
                "axis component {k} at {t} s: {} vs {}",
                axis[k],
                x_expected[k]
            );
        }
    }
}

/// Rodrigues' rotation of `v` by `angle` about the unit vector `axis`.
fn rotate(axis: [f64; 3], angle: f64, v: [f64; 3]) -> [f64; 3] {
    let (s, c) = angle.sin_cos();
    let kv = cross(axis, v);
    let kd = dot(axis, v);
    [
        v[0] * c + kv[0] * s + axis[0] * kd * (1.0 - c),
        v[1] * c + kv[1] * s + axis[1] * kd * (1.0 - c),
        v[2] * c + kv[2] * s + axis[2] * kd * (1.0 - c),
    ]
}

/// The axis, its rate relative to the earth and the spin at the muzzle of
/// [`vacuum_shot`], from McCoy (9.23)–(9.27) (θ₀ = 0) and p₀ = 2π V₀/twist.
fn vacuum_launch() -> ([f64; 3], [f64; 3], f64) {
    let phi = 5f64.to_radians();
    let (pa, ya) = (phi + 0.5f64.to_radians(), -0.3f64.to_radians());
    let x0 = [pa.cos() * ya.cos(), pa.sin() * ya.cos(), ya.sin()];
    let q = ya.sin().powi(2) + ya.cos().powi(2) * pa.cos().powi(2);
    let y0 = [
        -ya.cos().powi(2) * pa.sin() * pa.cos() / q.sqrt(),
        (ya.cos().powi(2) * pa.cos().powi(2) + ya.sin().powi(2)) / q.sqrt(),
        -ya.sin() * ya.cos() * pa.sin() / q.sqrt(),
    ];
    let z0 = [-ya.sin() / q.sqrt(), 0.0, ya.cos() * pa.cos() / q.sqrt()];
    let (wy, wz) = (5.0, -3.0);
    let xdot0 = [
        wz * y0[0] - wy * z0[0],
        wz * y0[1] - wy * z0[1],
        wz * y0[2] - wy * z0[2],
    ];
    let p0 = 2.0 * PI * 300.0 / Length::from_inches(100.0).meters();
    (x0, xdot0, p0)
}

// --------------------------------------------------- reduction to point mass

#[test]
fn reduces_to_the_point_mass_model_without_attitude_forces() {
    // With C_Lα = C_Npα = C_Nq + C_Nα̇ = C_Dδ² = 0, (9.8) is the
    // point-mass equation (8.1) whatever the attitude, so the paths agree
    // to the integration tolerance even though the axis moves (here with a
    // tip-off and moments from Appendix A). Wind and Coriolis included.
    let twist = right_hand(12.0);
    let spin = SpinProperties::new(
        mass(),
        support::diameter(),
        support::axial_inertia(),
        support::transverse_inertia(),
        twist,
    )
    .unwrap()
    .with_spin_damping(CoefficientTable::new(&support::SPIN_DAMPING).unwrap())
    .with_overturning_moment(CoefficientTable::new(&support::OVERTURNING_MOMENT).unwrap())
    .with_pitch_damping(CoefficientTable::new(&support::PITCH_DAMPING).unwrap())
    .with_magnus_moment(CoefficientTable::new(&support::MAGNUS_MOMENT).unwrap())
    .with_lift_force(zero_table())
    .with_magnus_force(zero_table())
    .with_pitch_damping_force(zero_table())
    .with_yaw_drag(zero_table())
    .with_overturning_moment_yaw_term(zero_table());
    let wind = Wind::new(
        Velocity::from_meters_per_second(-1.0),
        Velocity::from_meters_per_second(0.2),
        Velocity::from_meters_per_second(4.0),
    );
    let rotation =
        EarthRotation::new(Angle::from_degrees(40.0), Angle::from_degrees(120.0)).unwrap();
    let base = Shot::new(
        projectile(spin),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_elevation(Angle::from_nato_mils(14.95))
    .with_wind(wind)
    .with_earth_rotation(rotation)
    .with_integrator(tight());
    let rigid = base.clone().with_model(Model::SixDegreesOfFreedom(
        SixDofLaunch::default()
            .with_angular_velocity_about_y(AngularVelocity::from_radians_per_second(25.0)),
    ));
    let ranges = yards(&[100.0, 500.0, 1000.0]);
    let a = base.trajectory(&ranges).unwrap();
    let b = rigid.trajectory(&ranges).unwrap();
    for (pa, pb) in a.iter().zip(&b) {
        // Tight tolerance: about 1e-10 m in position, 1e-12 relative in
        // time and speed; the bound 1e-8 m leaves margin for the larger
        // step count of the rigid-body run.
        assert!((pa.height.meters() - pb.height.meters()).abs() <= 1e-8);
        assert!((pa.windage.meters() - pb.windage.meters()).abs() <= 1e-8);
        assert!((pa.time.seconds() - pb.time.seconds()).abs() <= 1e-10 * pa.time.seconds());
        assert!(
            (pa.velocity.meters_per_second() - pb.velocity.meters_per_second()).abs()
                <= 1e-10 * pa.velocity.meters_per_second()
        );
        // The attitude is integrated and reported.
        assert!(pb.angle_of_attack.unwrap().degrees() > 0.1);
        assert!(pa.angle_of_attack.is_none());
    }
}

// --------------------------------------------- Example 9.1, no tip-off

#[test]
fn drift_without_tip_off_matches_the_independent_six_dof_and_the_mpm() {
    // Without the tip-off the motion settles to the yaw of repose, and the
    // drift at 1000 yd is the yaw-of-repose drift that the modified
    // point-mass model represents. Independent 6-DOF: 11.12, 9.25 and
    // 8.11 in for 10, 12 and 14 in twists; independent MPM 11.19, 9.32,
    // 7.99 in (McCoy prints 11.1, 9.3 and 8.0 in, p. 198).
    //
    // Tolerances: ±0.01 in against the independent 6-DOF: it is printed to
    // 0.01 in (rounding 0.005 in), both integrations are converged, and the
    // equations, data and interpolation rules are the same. The
    // two independent models differ by up to 0.12 in; this library's MPM
    // (the closed-form Bradley yaw of repose, and the default
    // Lieske–Reiter form with the Magnus moment) must agree with this
    // 6-DOF within 0.15 in. Book: ±0.2 in, as in the modified point-mass
    // tests: the book prints 0.1 in, but its drift is that of its tip-off
    // run with the jump excluded, read from Fig. 9.8, while this run has no
    // tip-off; the independent results above already differ from the
    // book's by up to 0.11 in (8.11 against 8.0 at 14 in).
    for (twist, independent, book) in [(10.0, 11.12, 11.1), (12.0, 9.25, 9.3), (14.0, 8.11, 8.0)] {
        let rigid = example_9_1(right_hand(twist), 0.0)
            .trajectory(&yards(&[1000.0]))
            .unwrap();
        let drift = rigid[0].windage.inches();
        assert!(
            (drift - independent).abs() <= 0.01,
            "{twist} in: 6-DOF drift {drift} in vs {independent} in"
        );
        assert!(
            (drift - book).abs() <= 0.2,
            "{twist} in: 6-DOF drift {drift} in vs the book's {book} in"
        );
        for variant in [YawOfRepose::Bradley, YawOfRepose::LieskeReiter] {
            let mpm = example_9_1(right_hand(twist), 0.0)
                .with_model(Model::ModifiedPointMass {
                    yaw_of_repose: variant,
                })
                .trajectory(&yards(&[1000.0]))
                .unwrap();
            let m = mpm[0].windage.inches();
            assert!(
                (drift - m).abs() <= 0.15,
                "{twist} in, {variant:?}: 6-DOF {drift} in vs MPM {m} in"
            );
        }
    }
}

#[test]
fn left_hand_twist_mirrors_the_motion() {
    // Reflecting the problem in the vertical plane of fire reverses the
    // spin and the horizontal tip-off: the deflection and the horizontal
    // yaw change sign, the height and total yaw do not. Exact apart from
    // integration error (step choices differ only by rounding).
    let rh = example_9_1(right_hand(12.0), 25.0)
        .trajectory(&yards(&[300.0, 1000.0]))
        .unwrap();
    let lh = example_9_1(Twist::left_hand(Length::from_inches(12.0)).unwrap(), -25.0)
        .trajectory(&yards(&[300.0, 1000.0]))
        .unwrap();
    for (a, b) in rh.iter().zip(&lh) {
        assert!((a.windage.meters() + b.windage.meters()).abs() <= 1e-6);
        assert!((a.height.meters() - b.height.meters()).abs() <= 1e-6);
        assert!(
            (a.angle_of_attack.unwrap().radians() - b.angle_of_attack.unwrap().radians()).abs()
                <= 1e-7
        );
        assert!(
            (a.angle_of_attack_horizontal.unwrap().radians()
                + b.angle_of_attack_horizontal.unwrap().radians())
            .abs()
                <= 1e-7
        );
        assert!(
            (a.spin_rate.unwrap().radians_per_second() + b.spin_rate.unwrap().radians_per_second())
                .abs()
                <= 1e-6
        );
    }
}

// ----------------------------------------------- Example 9.1 with tip-off

/// The yawing-motion measures of one run with the 25 rad/s tip-off.
struct Motion {
    first_max_yaw_deg: f64,
    first_max_at_yd: f64,
    /// Slow-mode (coning) amplitude: the mean of α_t over ±5 yd (several
    /// fast-mode cycles) around the range, in degrees.
    amplitude_deg: Vec<f64>,
    /// Distance per coning revolution from the least-squares slope of the
    /// unwrapped phase of ξ = α + iβ over ±25 yd (two to three
    /// revolutions), in feet; positive when the phase increases
    /// (clockwise seen from behind: from up toward right).
    revolution_ft: Vec<f64>,
    muzzle: TrajectoryPoint,
    at_1000: TrajectoryPoint,
}

const CONING_RANGES: [f64; 3] = [200.0, 600.0, 900.0];

fn motion(shot: &Shot<DragTable, StandardAtmosphere>) -> Motion {
    let near: Vec<f64> = (0..=250).map(|k| 0.02 * f64::from(k)).collect();
    let mut all = near.clone();
    let window =
        |center: f64| -> Vec<f64> { (-300..=300).map(|k| center + f64::from(k) / 12.0).collect() };
    for r in CONING_RANGES {
        all.extend(window(r));
    }
    all.push(1000.0);
    let table = shot.trajectory(&yards(&all)).unwrap();
    // First maximum of α_t, refined by a parabola through the samples.
    let alpha: Vec<f64> = table[..near.len()]
        .iter()
        .map(|p| p.angle_of_attack.unwrap().degrees())
        .collect();
    let i = (1..alpha.len() - 1)
        .find(|&i| alpha[i] >= alpha[i - 1] && alpha[i] >= alpha[i + 1])
        .unwrap();
    let (a, b, c) = (alpha[i - 1], alpha[i], alpha[i + 1]);
    let shift = 0.5 * (a - c) / (a - 2.0 * b + c);
    let first_max_yaw_deg = b - 0.25 * (a - c) * shift;
    let first_max_at_yd = near[i] + 0.02 * shift;
    let mut amplitude_deg = Vec::new();
    let mut revolution_ft = Vec::new();
    for r in CONING_RANGES {
        let points: Vec<&TrajectoryPoint> = table
            .iter()
            .filter(|p| (p.range.yards() - r).abs() <= 25.0 + 1e-9)
            .collect();
        let near_r: Vec<f64> = points
            .iter()
            .filter(|p| (p.range.yards() - r).abs() <= 5.0 + 1e-9)
            .map(|p| p.angle_of_attack.unwrap().degrees())
            .collect();
        amplitude_deg.push(near_r.iter().sum::<f64>() / near_r.len() as f64);
        let mut phase = Vec::new();
        let mut previous: Option<f64> = None;
        for p in &points {
            let raw = p
                .angle_of_attack_horizontal
                .unwrap()
                .radians()
                .atan2(p.angle_of_attack_vertical.unwrap().radians());
            let unwrapped = match previous {
                None => raw,
                Some(q) => q + (raw - q + PI).rem_euclid(2.0 * PI) - PI,
            };
            phase.push((p.range.feet(), unwrapped));
            previous = Some(unwrapped);
        }
        let n = phase.len() as f64;
        let (sx, sy) = phase
            .iter()
            .fold((0.0, 0.0), |(a, b), (x, y)| (a + x, b + y));
        let (mx, my) = (sx / n, sy / n);
        let (sxy, sxx) = phase.iter().fold((0.0, 0.0), |(a, b), (x, y)| {
            (a + (x - mx) * (y - my), b + (x - mx) * (x - mx))
        });
        revolution_ft.push(2.0 * PI / (sxy / sxx));
    }
    Motion {
        first_max_yaw_deg,
        first_max_at_yd,
        amplitude_deg,
        revolution_ft,
        muzzle: table[0],
        at_1000: *at(&table, 1000.0),
    }
}

#[test]
fn example_9_1_with_tip_off_reproduces_the_book() {
    // McCoy pp. 196–198, 12 in twist, ω_y0 = 25 rad/s (nose left): first
    // maximum yaw 2.0°; coning amplitude 1.7°, 2.3°, 5.0° and distance per
    // coning revolution 47, 62, 77 ft at 200, 600, 900 yd; motion clockwise
    // seen from behind; S_g 1.70 at the muzzle and 5.8 at 1000 yd; the
    // elevation of 14.95 mil zeroes the trajectory at 1000 yd.
    //
    // Tolerances (book): half a unit of the printed digit plus a readout
    // uncertainty of the same size, the book's coning values being read
    // from its yaw plots: ±0.1° for the yaw angles, ±1.5 ft for the
    // revolution distances (printed to 1 ft), ±0.01 for S_g at the muzzle
    // (printed 1.70) and ±0.1 for S_g at 1000 yd (printed 5.8; the
    // book does not say whether C_Mα at that point includes its yaw term,
    // which changes S_g by about 1 % at the 5° yaw there). Height ±0.4 in:
    // the elevation is printed to 0.01 mil, 0.36 in at 1000 yd.
    let m = motion(&example_9_1(right_hand(12.0), 25.0));
    assert!(
        (m.first_max_yaw_deg - 2.0).abs() <= 0.1,
        "first maximum yaw {}°",
        m.first_max_yaw_deg
    );
    for (k, (amp, rev)) in [(1.7, 47.0), (2.3, 62.0), (5.0, 77.0)].iter().enumerate() {
        assert!(
            (m.amplitude_deg[k] - amp).abs() <= 0.1,
            "amplitude at {} yd: {}° vs {amp}°",
            CONING_RANGES[k],
            m.amplitude_deg[k]
        );
        assert!(
            m.revolution_ft[k] > 0.0,
            "coning must be clockwise seen from behind"
        );
        assert!(
            (m.revolution_ft[k] - rev).abs() <= 1.5,
            "revolution at {} yd: {} ft vs {rev} ft",
            CONING_RANGES[k],
            m.revolution_ft[k]
        );
    }
    let sg0 = m.muzzle.gyroscopic_stability.unwrap();
    assert!((sg0 - 1.70).abs() <= 0.01, "muzzle S_g {sg0}");
    let sg = m.at_1000.gyroscopic_stability.unwrap();
    assert!((sg - 5.8).abs() <= 0.1, "S_g at 1000 yd {sg}");
    let height = m.at_1000.height.inches();
    assert!(height.abs() <= 0.4, "height at 1000 yd {height} in");
    // McCoy (9.37): the book's step-size criterion |x⃗·x⃗ − 1| ≤ 1e-5 holds
    // with a wide margin at the default tolerances.
    assert!(m.at_1000.axis_length_error.unwrap() <= 1e-5);
}

#[test]
fn example_9_1_with_tip_off_matches_the_independent_six_dof() {
    // The independent implementation (see the module documentation) gives,
    // for 10, 12 and 14 in twists with ω_y0 = 25 rad/s: first maximum yaw
    // 1.39°, 1.97° (at 1.9 yd), 3.21°; for 12 in coning amplitudes 1.70°,
    // 2.32°, 5.05° and revolution distances 47.1, 62.9, 76.7 ft at 200,
    // 600, 900 yd; S_g 1.700 at the muzzle; S_g at 1000 yd 8.39, 5.85,
    // 4.30; height at 1000 yd +0.055 in (12 in); drift at 1000 yd 18.71,
    // 16.86, 15.56 in.
    //
    // Tolerances. The references are rounded to 0.01° (0.005), 0.1 ft
    // (0.05), 0.01 or 0.001 in. The amplitude and revolution measures
    // depend on how they are extracted from the motion (window, averaging);
    // allowing for that: ±0.03° on yaw angles, ±0.5 ft on revolution
    // distances, ±0.15 yd on the location of the first maximum (its
    // samples here are 0.02 yd apart and the reference gives 0.1 yd).
    // Height and drift ±0.02 in and ±0.05 in: the tip-off adds 7 in of
    // drop and 7.6 in of jump, and a 0.3 % difference in the integrated
    // yaw (well inside the yaw tolerance) moves them by that much.
    //
    // S_g: this library reports the linear-theory factor with the
    // zero-yaw C_Mα (as in the other models). The reference value at the
    // muzzle (α_t = 0) is unaffected; at 1000 yd, where α_t is about 5°,
    // the reference evidently uses C_Mα at the local yaw,
    // C_Mα0 + C_Mα2 sin²α_t, so the reported factor is converted to that
    // definition here before comparing (±0.03: rounding and the speed
    // and spin differences implied by the drift tolerance).
    for (twist, first, sg_1000, drift_1000) in [
        (10.0, 1.39, 8.39, 18.71),
        (12.0, 1.97, 5.85, 16.86),
        (14.0, 3.21, 4.30, 15.56),
    ] {
        let m = motion(&example_9_1(right_hand(twist), 25.0));
        assert!(
            (m.first_max_yaw_deg - first).abs() <= 0.03,
            "{twist} in: first maximum yaw {}° vs {first}°",
            m.first_max_yaw_deg
        );
        let p = &m.at_1000;
        let mach = p.mach;
        let cma0 = CoefficientTable::with_interpolation(
            &support::OVERTURNING_MOMENT,
            openballistics::drag::Interpolation::Linear,
        )
        .unwrap()
        .coefficient(mach)
        .unwrap();
        let cma2 = CoefficientTable::with_interpolation(
            &support::OVERTURNING_MOMENT_YAW_TERM,
            openballistics::drag::Interpolation::Linear,
        )
        .unwrap()
        .coefficient(mach)
        .unwrap();
        let sin2 = p.angle_of_attack.unwrap().radians().sin().powi(2);
        let sg = p.gyroscopic_stability.unwrap() * cma0 / (cma0 + cma2 * sin2);
        assert!(
            (sg - sg_1000).abs() <= 0.03,
            "{twist} in: S_g at 1000 yd {sg} vs {sg_1000}"
        );
        let drift = p.windage.inches();
        assert!(
            (drift - drift_1000).abs() <= 0.05,
            "{twist} in: drift {drift} in vs {drift_1000} in"
        );
        if (twist - 12.0).abs() < 1e-9 {
            assert!((m.first_max_at_yd - 1.9).abs() <= 0.15);
            for (k, (amp, rev)) in [(1.70, 47.1), (2.32, 62.9), (5.05, 76.7)]
                .iter()
                .enumerate()
            {
                assert!(
                    (m.amplitude_deg[k] - amp).abs() <= 0.03,
                    "amplitude at {} yd: {}° vs {amp}°",
                    CONING_RANGES[k],
                    m.amplitude_deg[k]
                );
                assert!(
                    (m.revolution_ft[k] - rev).abs() <= 0.5,
                    "revolution at {} yd: {} ft vs {rev} ft",
                    CONING_RANGES[k],
                    m.revolution_ft[k]
                );
            }
            let sg0 = m.muzzle.gyroscopic_stability.unwrap();
            assert!((sg0 - 1.700).abs() <= 0.002, "muzzle S_g {sg0}");
            let height = p.height.inches();
            assert!(
                (height - 0.055).abs() <= 0.02,
                "height at 1000 yd {height} in"
            );
        }
    }
}

// ------------------------------------------------------- convergence

#[test]
fn default_tolerances_are_converged() {
    // The default integrator against a tight-tolerance reference on the
    // hardest case here (12 in twist with tip-off: fast and slow yawing
    // modes, nonlinear coning). Realistic input uncertainty: a muzzle
    // velocity known to ±3 ft/s moves the 1000 yd point by about 2 in, and a
    // tip-off rate known to ±10 % moves the coning amplitude by about 0.2°.
    // Two orders of magnitude below those: 0.02 in and 0.002°; the bounds
    // used are half of that.
    let ranges = yards(&[200.0, 600.0, 900.0, 1000.0]);
    let default = example_9_1(right_hand(12.0), 25.0)
        .trajectory(&ranges)
        .unwrap();
    let reference = example_9_1(right_hand(12.0), 25.0)
        .with_integrator(tight())
        .trajectory(&ranges)
        .unwrap();
    for (a, b) in default.iter().zip(&reference) {
        assert!((a.height.inches() - b.height.inches()).abs() <= 0.01);
        assert!((a.windage.inches() - b.windage.inches()).abs() <= 0.01);
        assert!(
            (a.angle_of_attack.unwrap().degrees() - b.angle_of_attack.unwrap().degrees()).abs()
                <= 0.001
        );
    }
}

// ------------------------------------------------------- data and inputs

#[test]
fn missing_and_unsuitable_inputs_are_refused() {
    let model = Model::SixDegreesOfFreedom(SixDofLaunch::default());
    let shot = |p: Projectile<DragTable>| {
        Shot::new(
            p,
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2600.0),
        )
        .with_model(model)
    };
    let ranges = yards(&[100.0]);
    // No spin properties.
    let bare =
        Projectile::from_mass_and_diameter(support::drag_table(), mass(), support::diameter(), 1.0)
            .unwrap();
    assert!(matches!(
        shot(bare).trajectory(&ranges),
        Err(Error::MissingProjectileData { .. })
    ));
    // No pitch damping force table.
    let no_force = projectile(support::modified_point_mass_properties(
        mass(),
        right_hand(12.0),
    ));
    assert!(matches!(
        shot(no_force).trajectory(&ranges),
        Err(Error::MissingProjectileData { data }) if data.contains("pitch damping force")
    ));
    // No yaw drag or yaw term of C_Mα (first-order effects of coning; a
    // table of zeros neglects them explicitly).
    let no_yaw_drag = projectile(
        support::spin_properties(mass(), right_hand(12.0))
            .with_magnus_force(zero_table())
            .with_pitch_damping_force(zero_table())
            .with_overturning_moment_yaw_term(zero_table()),
    );
    assert!(matches!(
        shot(no_yaw_drag).trajectory(&ranges),
        Err(Error::MissingProjectileData { data }) if data.contains("yaw drag")
    ));
    let no_yaw_term = projectile(
        support::spin_properties(mass(), right_hand(12.0))
            .with_magnus_force(zero_table())
            .with_pitch_damping_force(zero_table())
            .with_yaw_drag(zero_table()),
    );
    assert!(matches!(
        shot(no_yaw_term).trajectory(&ranges),
        Err(Error::MissingProjectileData { data }) if data.contains("yaw term")
    ));
    // Velocity-banded ballistic coefficients.
    let banded = Projectile::new(
        support::drag_table(),
        BallisticCoefficient::banded(&[
            (
                Velocity::from_meters_per_second(0.0),
                ArealDensity::from_pounds_per_square_inch(0.25),
            ),
            (
                Velocity::from_meters_per_second(600.0),
                ArealDensity::from_pounds_per_square_inch(0.26),
            ),
        ])
        .unwrap(),
    )
    .with_spin(bullet(right_hand(12.0)));
    assert!(matches!(
        shot(banded).trajectory(&ranges),
        Err(Error::InvalidParameter {
            parameter: "ballistic coefficient",
            ..
        })
    ));
    // The aerodynamic jump option (the model computes the jump itself).
    assert!(matches!(
        shot(projectile(bullet(right_hand(12.0))))
            .with_aerodynamic_jump(true)
            .trajectory(&ranges),
        Err(Error::InvalidParameter {
            parameter: "aerodynamic jump",
            ..
        })
    ));
    // Tolerances.
    assert!(matches!(
        shot(projectile(bullet(right_hand(12.0))))
            .with_integrator(Integrator::AdaptiveRungeKutta4(
                AdaptiveTolerances::default().with_axis(0.0)
            ))
            .trajectory(&ranges),
        Err(Error::InvalidParameter {
            parameter: "axis tolerance",
            ..
        })
    ));
    // The other models report no attitude.
    let pm = shot(projectile(bullet(right_hand(12.0))))
        .with_model(Model::PointMass)
        .trajectory(&ranges)
        .unwrap();
    assert!(pm[0].angle_of_attack.is_none() && pm[0].axis.is_none());
}

// ------------------------------------------- earth rotation and the repose

fn equator_east() -> EarthRotation {
    EarthRotation::new(Angle::from_degrees(0.0), Angle::from_degrees(90.0)).unwrap()
}

#[test]
fn earth_rotation_couples_into_the_yaw_of_repose_as_in_the_six_dof() {
    // The rotation of the earth acts on the yaw of repose through the
    // gyroscopic term: a spinning projectile keeps its axis in inertial
    // space, so in the earth frame the flight path seems to turn at −Ω⃗
    // (perpendicular to it) and the axis must follow. The 6-DOF has this
    // through its rotating-frame equations; the modified point-mass model
    // through the inertial rate of turn in its moment balance. The part of
    // the deflection due to this coupling is isolated as
    // (model with rotation − without) − (point mass with − without), which
    // removes the Coriolis acceleration of the centre of mass. Example 9.1,
    // 12 in twist, no tip-off, fired east on the equator (Ω⃗ horizontal and
    // perpendicular to the plane of fire), 1000 yd.
    //
    // The two models' spin drifts agree within 1 % (9.25 against 9.32 in);
    // this coupling is a perturbation of the same yaw of repose, so the same
    // relative agreement is expected, with margin for what the modified
    // point-mass model neglects (the transient yawing motion and dα⃗_R/dt):
    // ±10 %. A balance that kept the Coriolis acceleration without the frame
    // term would double the coupling and fail by a factor of two.
    let ranges = yards(&[1000.0]);
    //
    // Only the horizontal part is compared: the vertical part is an order
    // of magnitude smaller and comes from the turning of the yaw of repose
    // by the pitch damping moment (dropped by every MPM form) and the
    // Magnus moment (dropped by the classical and Bradley forms), so the
    // models need not agree on it.
    let windage = |shot: Shot<DragTable, StandardAtmosphere>| -> f64 {
        let with = shot
            .clone()
            .with_earth_rotation(equator_east())
            .trajectory(&ranges)
            .unwrap()[0];
        let without = shot.trajectory(&ranges).unwrap()[0];
        with.windage.inches() - without.windage.inches()
    };
    let base = example_9_1(right_hand(12.0), 0.0);
    let pm_w = windage(base.clone().with_model(Model::PointMass));
    let rigid = windage(base.clone()) - pm_w;
    assert!(rigid.abs() > 0.01, "coupling {rigid} in");
    for variant in [
        YawOfRepose::LieskeReiter,
        YawOfRepose::Classical,
        YawOfRepose::Bradley,
    ] {
        let w = windage(base.clone().with_model(Model::ModifiedPointMass {
            yaw_of_repose: variant,
        }));
        let mpm = w - pm_w;
        assert!(
            (mpm - rigid).abs() <= 0.1 * rigid.abs(),
            "{variant:?}: windage coupling {mpm} in vs 6-DOF {rigid} in"
        );
    }
}

// ------------------------------------------------ launch and geometry

#[test]
fn crosswind_jump_matches_the_linear_theory() {
    // A crosswind at the muzzle yaws the projectile relative to the air;
    // the lift during the ensuing yawing motion deflects it vertically, the
    // aerodynamic jump of linear theory (McCoy (12.93), implemented as the
    // aerodynamic-jump option of the other models). Isolated here as the
    // vertical deflection due to the wind in the 6-DOF minus that in the
    // point-mass model (the lag drift and other effects of the wind on the
    // centre of mass), compared with the shift the jump option makes in the
    // point-mass model. 12 in twist, 4 m/s from the left, 300 yd.
    //
    // The linear theory keeps the lift and overturning moment only and
    // takes the coefficients as constant over the first yaw cycles; the
    // 6-DOF adds the damping and Magnus terms and the nonlinear Magnus
    // moment. ±10 % of the jump (an estimate of those neglected terms,
    // which are smaller by the ratios of C_Mpα and the damping terms to the
    // overturning term over the few cycles that set the jump).
    let ranges = yards(&[300.0]);
    let wind = Wind::new(
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(4.0),
    );
    let height = |shot: Shot<DragTable, StandardAtmosphere>, windy: bool, jump: bool| -> f64 {
        let shot = if windy {
            shot.with_wind(wind)
        } else {
            shot.with_wind(Wind::default())
        };
        shot.with_aerodynamic_jump(jump)
            .trajectory(&ranges)
            .unwrap()[0]
            .height
            .meters()
    };
    let rigid = example_9_1(right_hand(12.0), 0.0);
    let pm = rigid.clone().with_model(Model::PointMass);
    let jump_rigid = (height(rigid.clone(), true, false) - height(rigid, false, false))
        - (height(pm.clone(), true, false) - height(pm.clone(), false, false));
    let jump_linear = height(pm.clone(), true, true) - height(pm, true, false);
    assert!(jump_linear.abs() > 1e-3, "jump {jump_linear} m");
    assert!(
        (jump_rigid - jump_linear).abs() <= 0.1 * jump_linear.abs(),
        "6-DOF jump {jump_rigid} m vs linear theory {jump_linear} m"
    );
}

#[test]
fn inclined_and_canted_geometry_is_that_of_the_point_mass_model() {
    // As in `reduces_to_the_point_mass_model_without_attitude_forces`, but
    // with an inclined line of sight, cant, sight offsets and a windage
    // angle: the 6-DOF uses the same bore, frame and line-of-sight outputs.
    let spin = SpinProperties::new(
        mass(),
        support::diameter(),
        support::axial_inertia(),
        support::transverse_inertia(),
        right_hand(12.0),
    )
    .unwrap()
    .with_spin_damping(CoefficientTable::new(&support::SPIN_DAMPING).unwrap())
    .with_overturning_moment(CoefficientTable::new(&support::OVERTURNING_MOMENT).unwrap())
    .with_pitch_damping(CoefficientTable::new(&support::PITCH_DAMPING).unwrap())
    .with_magnus_moment(CoefficientTable::new(&support::MAGNUS_MOMENT).unwrap())
    .with_lift_force(zero_table())
    .with_magnus_force(zero_table())
    .with_pitch_damping_force(zero_table())
    .with_yaw_drag(zero_table())
    .with_overturning_moment_yaw_term(zero_table());
    for (los, cant) in [(10.0, 5.0), (-20.0, -8.0)] {
        let base = Shot::new(
            projectile(spin.clone()),
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2600.0),
        )
        .with_line_of_sight_angle(Angle::from_degrees(los))
        .with_cant(Angle::from_degrees(cant))
        .with_sight_height(Length::from_inches(1.8))
        .with_lateral_sight_offset(Length::from_inches(-0.3))
        .with_elevation(Angle::from_milliradians(4.0))
        .with_windage(Angle::from_milliradians(-0.5))
        .with_integrator(tight());
        let rigid = base
            .clone()
            .with_model(Model::SixDegreesOfFreedom(SixDofLaunch::default()));
        let ranges = yards(&[200.0, 600.0]);
        let a = base.trajectory(&ranges).unwrap();
        let b = rigid.trajectory(&ranges).unwrap();
        for (pa, pb) in a.iter().zip(&b) {
            assert!(
                (pa.height_above_line_of_sight.meters() - pb.height_above_line_of_sight.meters())
                    .abs()
                    <= 1e-8
            );
            assert!((pa.windage.meters() - pb.windage.meters()).abs() <= 1e-8);
            assert!((pa.height.meters() - pb.height.meters()).abs() <= 1e-8);
            // The axis starts along the bore: zero angle of attack at the
            // muzzle in still air.
        }
        let muzzle = rigid.trajectory(&yards(&[0.0])).unwrap()[0];
        assert!(muzzle.angle_of_attack.unwrap().radians() <= 1e-15);
    }
}

#[test]
fn initial_pitch_and_pitch_rate_have_the_books_signs() {
    // α₀ = 1°: at the muzzle the axis is 1° above the velocity, with no
    // horizontal component (McCoy (9.23), θ₀ = 0).
    let shot = |launch: SixDofLaunch| {
        example_9_1(right_hand(12.0), 0.0).with_model(Model::SixDegreesOfFreedom(launch))
    };
    let muzzle = shot(SixDofLaunch::default().with_pitch(Angle::from_degrees(1.0)))
        .trajectory(&yards(&[0.0]))
        .unwrap()[0];
    assert!((muzzle.angle_of_attack_vertical.unwrap().degrees() - 1.0).abs() <= 1e-9);
    assert!(muzzle.angle_of_attack_horizontal.unwrap().radians().abs() <= 1e-12);
    // ω_z0 = 5 rad/s turns the nose up (McCoy p. 192). Over the first 0.1 m
    // (0.13 ms) the yaw grows as ω_z0 t, turned by the fast precession, in
    // the sense of the spin (clockwise from behind for a right-hand twist:
    // from up toward right), by P t ≈ 0.28 rad, P = I_x p/I_y. The free
    // gyroscope gives α = (ω/P) sin Pt, β = (ω/P)(1 − cos Pt); the
    // aerodynamic moments act over this time by less than 1 % of that.
    // Tolerance 3 % of ω t.
    let p = shot(
        SixDofLaunch::default()
            .with_angular_velocity_about_z(AngularVelocity::from_radians_per_second(5.0)),
    )
    .trajectory(&[Length::from_meters(0.1)])
    .unwrap()[0];
    let t = p.time.seconds();
    let spin = bullet(right_hand(12.0));
    let big_p = spin.axial_moment_of_inertia().kilogram_square_meters()
        / spin.transverse_moment_of_inertia().kilogram_square_meters()
        * p.spin_rate.unwrap().radians_per_second();
    let alpha = 5.0 / big_p * (big_p * t).sin();
    let beta = 5.0 / big_p * (1.0 - (big_p * t).cos());
    let a = p.angle_of_attack_vertical.unwrap().radians();
    let b = p.angle_of_attack_horizontal.unwrap().radians();
    assert!((a - alpha).abs() <= 0.03 * 5.0 * t, "α {a} vs {alpha}");
    assert!((b - beta).abs() <= 0.03 * 5.0 * t, "β {b} vs {beta}");
    assert!(a > 0.0 && b > 0.0);
}

#[test]
fn fixed_step_integration_agrees_and_too_long_a_step_is_refused() {
    // McCoy §9.4 asks for about 50 steps per yaw cycle. The fast mode's
    // frequency is at most P = I_x p₀/I_y (2196 rad/s here, a period of
    // 2.86 ms), so a fixed step above 2π/(50 P) ≈ 57 µs is refused. At
    // 10 µs (286 steps per cycle) RK4 is converged: the independent
    // implementation was unchanged between 20 and 10 µs; agreement with
    // the tight adaptive reference to 0.01 in and 0.001°, the bounds of
    // `default_tolerances_are_converged`.
    let ranges = yards(&[1000.0]);
    let fixed = example_9_1(right_hand(12.0), 25.0)
        .with_integrator(Integrator::FixedRungeKutta4 {
            step: openballistics::units::Time::from_seconds(1e-5),
        })
        .trajectory(&ranges)
        .unwrap()[0];
    let reference = example_9_1(right_hand(12.0), 25.0)
        .with_integrator(tight())
        .trajectory(&ranges)
        .unwrap()[0];
    assert!((fixed.height.inches() - reference.height.inches()).abs() <= 0.01);
    assert!((fixed.windage.inches() - reference.windage.inches()).abs() <= 0.01);
    assert!(
        (fixed.angle_of_attack.unwrap().degrees() - reference.angle_of_attack.unwrap().degrees())
            .abs()
            <= 0.001
    );
    assert!(matches!(
        example_9_1(right_hand(12.0), 25.0)
            .with_integrator(Integrator::FixedRungeKutta4 {
                step: openballistics::units::Time::from_seconds(1e-4),
            })
            .trajectory(&ranges),
        Err(Error::InvalidParameter {
            parameter: "time step",
            ..
        })
    ));
}
