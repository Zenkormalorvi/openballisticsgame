// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Coriolis acceleration (earth rotation) tests: the exact vacuum solution,
//! the flat-fire approximations of R. L. McCoy, *Modern Exterior
//! Ballistics*, Ch. 8, §8.8 (Table 8.8 and the f_C example, p. 180), and
//! the default integrator's accuracy. Expected values come from closed
//! forms derived below or from the book, never from the solver.

use openballistics::Error;
use openballistics::atmosphere::{StandardAtmosphere, UniformAtmosphere};
use openballistics::drag::ConstantDrag;
use openballistics::effects::EarthRotation;
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Projectile, Shot,
};
use openballistics::units::{
    Acceleration, Angle, AngularVelocity, ArealDensity, Density, Length, Temperature, Velocity,
};

/// WGS 84 rotation rate of the earth, rad/s (the library's value; McCoy
/// uses 7.292e-5, p. 178).
const OMEGA: f64 = 7.292_115e-5;

fn vacuum() -> UniformAtmosphere {
    UniformAtmosphere::new(
        Density::from_kilograms_per_cubic_meter(0.0),
        Velocity::from_meters_per_second(340.0),
        Temperature::from_celsius(15.0),
    )
    .unwrap()
}

fn tight() -> Integrator {
    Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-13)
            .with_position(Length::from_meters(1e-12))
            .with_velocity(Velocity::from_meters_per_second(1e-12))
            .with_spin(AngularVelocity::from_radians_per_second(1e-12)),
    )
}

fn vacuum_projectile() -> Projectile<ConstantDrag> {
    Projectile::new(
        ConstantDrag::new(0.0).unwrap(),
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.3)).unwrap(),
    )
}

type V3 = [f64; 3];

fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn scale(k: f64, a: V3) -> V3 {
    [k * a[0], k * a[1], k * a[2]]
}
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}

/// Exact solution of dV/dt = g − 2 Ω × V with constant g and Ω (a vacuum
/// trajectory in the rotating earth frame, no centrifugal term).
///
/// Derivation. Let n = Ω/ω be the unit rotation axis. Split every vector
/// into a part along n and a part perpendicular to it. Because Ω × V is
/// perpendicular to n, the parallel part obeys dV∥/dt = g∥, so
/// V∥(t) = V0∥ + g∥ t. The perpendicular part obeys
/// dV⊥/dt = g⊥ − 2ω n × V⊥. Its steady solution c satisfies
/// 2ω n × c = g⊥; c = −(n × g⊥)/(2ω) works, since
/// n × c = −n × (n × g⊥)/(2ω) = g⊥/(2ω) for g⊥ ⊥ n. The remainder
/// w = V⊥ − c obeys dw/dt = −2ω n × w, a rotation about n at the rate −2ω:
/// with θ = 2ωt, w(t) = w0 cos θ − (n × w0) sin θ (Rodrigues' formula for
/// w ⊥ n; differentiating gives −2ω(n × w0 cos θ − w0 sin θ) = −2ω n × w).
///
/// Writing cos θ − 1 = −2 sin²(θ/2) and V0⊥ = c + w0 to avoid
/// cancellation:
///   V(t) = V0 + g∥ t − 2 sin²(θ/2) w0 − sin θ (n × w0),
///   P(t) = V0 t + ½ g∥ t² + w0 (sin θ − θ)/(2ω)
///          − (n × w0) 2 sin²(θ/2)/(2ω),
/// where the position integrates V0⊥ t + w0 (sin θ/(2ω) − t) and
/// ∫ −sin θ dt = (cos θ − 1)/(2ω).
fn exact(v0: V3, g: V3, n: V3, t: f64) -> (V3, V3) {
    let g_par = scale(dot(g, n), n);
    let g_perp = sub(g, g_par);
    let v_par = scale(dot(v0, n), n);
    let v_perp = sub(v0, v_par);
    let c = scale(-1.0 / (2.0 * OMEGA), cross(n, g_perp));
    let w0 = sub(v_perp, c);
    let nw0 = cross(n, w0);
    let theta = 2.0 * OMEGA * t;
    let half = (theta / 2.0).sin();
    let velocity = add(
        add(v0, scale(t, g_par)),
        add(scale(-2.0 * half * half, w0), scale(-theta.sin(), nw0)),
    );
    let position = add(
        add(scale(t, v0), scale(0.5 * t * t, g_par)),
        add(
            scale((theta.sin() - theta) / (2.0 * OMEGA), w0),
            scale(-2.0 * half * half / (2.0 * OMEGA), nw0),
        ),
    );
    (position, velocity)
}

/// The rotation axis in (x downrange, y up, z right) for latitude L and
/// azimuth of fire AZ: Ω/ω = (cos L cos AZ, sin L, −cos L sin AZ), McCoy
/// (8.27) as verified term by term.
fn axis(latitude_deg: f64, azimuth_deg: f64) -> V3 {
    let (l, az) = (latitude_deg.to_radians(), azimuth_deg.to_radians());
    [l.cos() * az.cos(), l.sin(), -l.cos() * az.sin()]
}

#[test]
fn vacuum_trajectory_matches_the_exact_rotating_frame_solution() {
    let g = 9.806_65;
    for (latitude, azimuth, v0, elevation) in [
        (45.0, 90.0, 850.0, 0.5),
        (-30.0, 200.0, 850.0, 10.0),
        (60.0, 0.0, 300.0, 45.0),
        (0.0, 45.0, 600.0, 30.0),
        (90.0, 0.0, 800.0, 5.0),
        (-90.0, 300.0, 800.0, 2.0),
        (12.5, 270.0, 400.0, 70.0),
    ] {
        let shot = Shot::new(
            vacuum_projectile(),
            vacuum(),
            Velocity::from_meters_per_second(v0),
        )
        .with_elevation(Angle::from_degrees(elevation))
        .with_integrator(tight())
        .with_earth_rotation(
            EarthRotation::new(Angle::from_degrees(latitude), Angle::from_degrees(azimuth))
                .unwrap(),
        );
        let phi: f64 = elevation.to_radians();
        // Horizontal reach in vacuum without rotation (McCoy (3.16)); the
        // rotation changes it only slightly.
        let reach = v0 * v0 * (2.0 * phi).sin() / g;
        let ranges: Vec<Length> = (1..=8)
            .map(|k| Length::from_meters(reach * f64::from(k) / 10.0))
            .collect();
        let table = shot.trajectory(&ranges).unwrap();
        let n = axis(latitude, azimuth);
        let v0_vec = [v0 * phi.cos(), v0 * phi.sin(), 0.0];
        for p in &table {
            let t = p.time.seconds();
            let (pos, vel) = exact(v0_vec, [0.0, -g, 0.0], n, t);
            let pos_no_rotation = [
                v0_vec[0] * t,
                v0_vec[1] * t - 0.5 * g * t * t,
                v0_vec[2] * t,
            ];
            let got = [
                p.horizontal_range.meters(),
                p.height.meters(),
                p.windage.meters(),
            ];
            let error = norm(sub(got, pos));
            assert!(
                error <= 1e-10 * norm(pos),
                "L {latitude} AZ {azimuth} t {t}: position error {error} m"
            );
            // The part due to the rotation alone is reproduced to 1e-6 of
            // its own size.
            let deflection = norm(sub(pos, pos_no_rotation));
            let got_deflection = norm(sub(got, pos_no_rotation));
            assert!(
                (got_deflection - deflection).abs() <= 1e-6 * deflection,
                "L {latitude} AZ {azimuth} t {t}: deflection {got_deflection} vs {deflection}"
            );
            let speed = norm(vel);
            assert!(
                ((p.velocity.meters_per_second() - speed) / speed).abs() <= 1e-10,
                "L {latitude} AZ {azimuth} t {t}: speed"
            );
        }
    }
}

/// McCoy, Table 8.8 (p. 180): flat-fire vacuum horizontal drift
/// Z = Ω X² sin L / V_X0, (8.52), at 45° N for V_X0 = 2000 and 4000 ft/s.
/// (yd, Z in at 2000 ft/s, Z in at 4000 ft/s), printed to 0.01 in.
const TABLE_8_8: [(f64, f64, f64); 4] = [
    (100.0, 0.03, 0.01),
    (500.0, 0.70, 0.35),
    (1000.0, 2.78, 1.39),
    (2000.0, 11.14, 5.57),
];

fn book_shot(v0_fps: f64, latitude: f64, azimuth: f64) -> Shot<ConstantDrag, UniformAtmosphere> {
    Shot::new(
        vacuum_projectile(),
        vacuum(),
        Velocity::from_feet_per_second(v0_fps),
    )
    .with_gravity(Acceleration::from_feet_per_second_squared(32.174))
    .with_integrator(tight())
    .with_earth_rotation(
        EarthRotation::new(Angle::from_degrees(latitude), Angle::from_degrees(azimuth)).unwrap(),
    )
}

#[test]
fn inclined_line_of_sight_matches_the_exact_solution() {
    // A line of sight 20° uphill, fired north at 45° N, bore along the
    // line of sight: the launch vector is V₀ (cos 20°, sin 20°, 0) and the
    // exact rotating-frame vacuum solution above applies unchanged. The
    // ranges requested are along the inclined line of sight.
    let g = 9.806_65;
    let v0 = 800.0;
    let a: f64 = 20.0_f64.to_radians();
    let shot = Shot::new(
        vacuum_projectile(),
        vacuum(),
        Velocity::from_meters_per_second(v0),
    )
    .with_line_of_sight_angle(Angle::from_degrees(20.0))
    .with_integrator(tight())
    .with_earth_rotation(
        EarthRotation::new(Angle::from_degrees(45.0), Angle::from_degrees(0.0)).unwrap(),
    );
    let ranges: Vec<Length> = (1..=8)
        .map(|k| Length::from_meters(250.0 * f64::from(k)))
        .collect();
    let table = shot.trajectory(&ranges).unwrap();
    let n = axis(45.0, 0.0);
    let v0_vec = [v0 * a.cos(), v0 * a.sin(), 0.0];
    for p in &table {
        let t = p.time.seconds();
        let (pos, _) = exact(v0_vec, [0.0, -g, 0.0], n, t);
        let got = [
            p.horizontal_range.meters(),
            p.height.meters(),
            p.windage.meters(),
        ];
        assert!(
            norm(sub(got, pos)) <= 1e-10 * norm(pos),
            "t {t}: {got:?} vs {pos:?}"
        );
        // The range along the line of sight is (x, y)·(cos A, sin A).
        let rho = pos[0] * a.cos() + pos[1] * a.sin();
        assert!((p.range.meters() - rho).abs() <= 1e-10 * rho);
        // Fired north, the rotation deflects the path to the right.
        assert!(p.windage.meters() > 0.0);
    }
}

#[test]
fn horizontal_drift_reproduces_table_8_8_when_fired_east() {
    // Fired due east (AZ = 90°) the full equations (8.28)–(8.30) differ
    // from the flat-fire (8.52) only at second order. With
    // V_Y = −g' t (g' = g − 2ΩV cos L) the downrange velocity grows by
    // Ω g' t² cos L, so X = V t + Ω g' t³ cos L / 3 and
    // Z = Ω sin L (V t² + Ω g' t⁴ cos L / 6). At a fixed X,
    // t² = (X/V)² [1 − (2/3) ε] with ε = Ω g t² cos L / V, and the V_X
    // growth adds +(1/6) ε, so
    // Z = Ω X² sin L / V · [1 − ½ ε + O(Ω² t²)]. At 2000 yd and
    // 2000 ft/s (t = 3 s) ½ ε = 4e-6, so the full solution must reproduce
    // the printed values to their rounding (0.005 in) with a 1e-4
    // relative margin for the library's ω = 7.292115e-5 against the
    // book's 7.292e-5.
    for (column, v0) in [(1, 2000.0), (2, 4000.0)] {
        let shot = book_shot(v0, 45.0, 90.0);
        let ranges: Vec<Length> = TABLE_8_8.iter().map(|r| Length::from_yards(r.0)).collect();
        let table = shot.trajectory(&ranges).unwrap();
        for (p, row) in table.iter().zip(&TABLE_8_8) {
            let book = if column == 1 { row.1 } else { row.2 };
            let z = p.windage.inches();
            assert!(
                (z - book).abs() <= 0.005 + 1e-4 * book,
                "{} yd at {v0} ft/s: {z} in vs {book} in",
                row.0
            );
        }
    }
}

#[test]
fn flat_fire_drift_error_fired_north_is_the_vertical_velocity_term() {
    // Fired due north (AZ = 0°), (8.30) has the term −2Ω V_Y cos L cos AZ
    // that the flat-fire (8.44) drops. With V_Y = −g t it adds
    // dV_Z/dt = 2Ω g t cos L, so Z gains Ω g t³ cos L / 3 (to the right).
    // The remaining differences are O(Ω²) and change the gain by less than
    // 1e-3 of itself here.
    let omega = OMEGA;
    let g = 32.174;
    let latitude: f64 = 45.0_f64.to_radians();
    for v0 in [2000.0, 4000.0] {
        let shot = book_shot(v0, 45.0, 0.0);
        let ranges: Vec<Length> = TABLE_8_8.iter().map(|r| Length::from_yards(r.0)).collect();
        let table = shot.trajectory(&ranges).unwrap();
        for p in &table {
            let x = p.horizontal_range.feet();
            let t = p.time.seconds();
            let flat_fire = omega * x * x * latitude.sin() / v0;
            let gain = omega * g * t * t * t * latitude.cos() / 3.0;
            let z = p.windage.feet();
            assert!(
                ((z - flat_fire) - gain).abs() <= 1e-3 * gain,
                "{x} ft at {v0} ft/s: excess {} ft vs {gain} ft",
                z - flat_fire
            );
        }
    }
}

#[test]
fn vertical_correction_factor_reproduces_the_f_c_example() {
    // McCoy p. 180: fired due east at 45° N with V_X0 = 4000 ft/s,
    // f_C = 1 − 2(Ω V_X0/g) cos L sin AZ = 0.987 (8.53), the ratio of the
    // drop with rotation to the drop without (8.49); at the equator the
    // drop is 1.8 % smaller. In the full equations the ratio at a fixed X
    // differs from f_C by the shift of the time of flight, of relative
    // size Ω g t² / V (2e-7 at 1000 yd), so it must equal (8.53) to 1e-5
    // and the printed value to its rounding.
    let range = [Length::from_yards(1000.0)];
    let g = 32.174;
    for (latitude, printed, rounding) in [(45.0, 0.987, 0.0005), (0.0, 1.0 - 0.018, 0.0005)] {
        let rotating = book_shot(4000.0, latitude, 90.0)
            .trajectory(&range)
            .unwrap();
        let still = Shot::new(
            vacuum_projectile(),
            vacuum(),
            Velocity::from_feet_per_second(4000.0),
        )
        .with_gravity(Acceleration::from_feet_per_second_squared(g))
        .with_integrator(tight())
        .trajectory(&range)
        .unwrap();
        let ratio = rotating[0].height.feet() / still[0].height.feet();
        let l: f64 = f64::to_radians(latitude);
        let f_c = 1.0 - 2.0 * (OMEGA * 4000.0 / g) * l.cos();
        assert!(
            (ratio - f_c).abs() <= 1e-5,
            "L {latitude}: {ratio} vs {f_c}"
        );
        assert!(
            (ratio - printed).abs() <= rounding,
            "L {latitude}: {ratio} vs {printed}"
        );
    }
}

#[test]
fn default_integrator_resolves_the_coriolis_deflection() {
    // The deflection due to the rotation of the earth, for a realistic
    // shot, from the default integrator must agree with a tight-tolerance
    // reference to far better than any realistic uncertainty (0.01 mm).
    let projectile = Projectile::new(
        ConstantDrag::new(0.3).unwrap(),
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.45)).unwrap(),
    );
    let rotation =
        EarthRotation::new(Angle::from_degrees(50.0), Angle::from_degrees(30.0)).unwrap();
    let base = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(850.0),
    )
    .with_elevation(Angle::from_milliradians(8.0))
    .with_earth_rotation(rotation);
    let ranges: Vec<Length> = (1..=10)
        .map(|k| Length::from_meters(100.0 * f64::from(k)))
        .collect();
    let default = base.trajectory(&ranges).unwrap();
    let reference = base
        .clone()
        .with_integrator(tight())
        .trajectory(&ranges)
        .unwrap();
    for (d, r) in default.iter().zip(&reference) {
        assert!((d.windage.meters() - r.windage.meters()).abs() < 1e-5);
        assert!((d.height.meters() - r.height.meters()).abs() < 1e-5);
    }
}

#[test]
fn earth_rotation_inputs_are_validated() {
    for latitude in [90.5, -91.0, f64::NAN] {
        assert!(matches!(
            EarthRotation::new(Angle::from_degrees(latitude), Angle::from_degrees(0.0)),
            Err(Error::InvalidParameter { .. })
        ));
    }
    assert!(matches!(
        EarthRotation::new(
            Angle::from_degrees(10.0),
            Angle::from_degrees(f64::INFINITY)
        ),
        Err(Error::InvalidParameter { .. })
    ));
    let r = EarthRotation::new(Angle::from_degrees(-90.0), Angle::from_degrees(725.0)).unwrap();
    assert_eq!(r.latitude().degrees(), -90.0);
    assert_eq!(r.azimuth().degrees(), 725.0);
    assert_eq!(EarthRotation::ANGULAR_VELOCITY.radians_per_second(), OMEGA);
}
