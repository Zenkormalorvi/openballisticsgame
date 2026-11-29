// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Shot geometry (line of sight, cant, sight offsets), zeroing, wind
//! profiles, moving-target lead and powder temperature. Expected values come
//! from closed-form solutions derived in the comments, or from R. L. McCoy,
//! *Modern Exterior Ballistics*, Ch. 3, §3.4 (Example 3.5, Tables 3.2 and
//! 3.3), never from the solver.

use openballistics::Error;
use openballistics::atmosphere::{ArmyStandardMetro, UniformAtmosphere};
use openballistics::drag::{ConstantDrag, DragTable};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, HeightProfileWind, Integrator, MuzzleVelocity,
    Projectile, RangeSegmentedWind, Shot, Wind, ZeroOffset,
};
use openballistics::units::{
    Acceleration, Angle, AngularVelocity, ArealDensity, Density, Length, Temperature,
    TemperatureSensitivity, Velocity,
};

fn vacuum() -> UniformAtmosphere {
    UniformAtmosphere::new(
        Density::from_kilograms_per_cubic_meter(0.0),
        Velocity::from_meters_per_second(340.0),
        Temperature::from_celsius(15.0),
    )
    .unwrap()
}

fn uniform_air() -> UniformAtmosphere {
    UniformAtmosphere::new(
        Density::from_kilograms_per_cubic_meter(1.225),
        Velocity::from_meters_per_second(340.294),
        Temperature::from_celsius(15.0),
    )
    .unwrap()
}

fn bc(lb_per_in2: f64) -> BallisticCoefficient {
    BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(lb_per_in2)).unwrap()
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

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

fn mps(v: f64) -> Velocity {
    Velocity::from_meters_per_second(v)
}

fn wind(x: f64, y: f64, z: f64) -> Wind {
    Wind::new(mps(x), mps(y), mps(z))
}

/// Same made-up smooth drag curve as the point-mass tests; no physical claim.
fn rifle_like_table() -> DragTable {
    let pts: Vec<(f64, f64)> = (0..=100)
        .map(|k| {
            let m = 0.05 * f64::from(k);
            let cd = 0.12 + 0.18 / (1.0 + (-(m - 1.0) * 12.0).exp()) - 0.025 * (m - 1.0).max(0.0);
            (m, cd)
        })
        .collect();
    DragTable::new(&pts).unwrap()
}

fn vacuum_shot(v0: f64) -> Shot<ConstantDrag, UniformAtmosphere> {
    Shot::new(
        Projectile::new(ConstantDrag::new(0.0).unwrap(), bc(0.3)),
        vacuum(),
        mps(v0),
    )
    .with_integrator(tight())
}

fn realistic_shot(integrator: Integrator) -> Shot<DragTable, ArmyStandardMetro> {
    Shot::new(
        Projectile::new(rifle_like_table(), bc(0.25)),
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(30.0))
    .with_sight_height(Length::from_inches(1.5))
    .with_wind(Wind::new(
        Velocity::from_miles_per_hour(-3.0),
        mps(0.0),
        Velocity::from_miles_per_hour(10.0),
    ))
    .with_integrator(integrator)
}

fn ranges(step: f64, n: u32) -> Vec<Length> {
    (1..=n)
        .map(|i| Length::from_meters(step * f64::from(i)))
        .collect()
}

#[test]
fn level_geometry_settings_change_nothing() {
    // Zero line-of-sight angle, cant, lateral offset and windage angle are
    // the defaults: setting them explicitly must give identical results.
    let r = ranges(100.0, 10);
    let default = realistic_shot(Integrator::default())
        .trajectory(&r)
        .unwrap();
    let explicit = realistic_shot(Integrator::default())
        .with_line_of_sight_angle(Angle::from_radians(0.0))
        .with_cant(Angle::from_radians(0.0))
        .with_lateral_sight_offset(Length::from_meters(0.0))
        .with_windage(Angle::from_radians(0.0))
        .trajectory(&r)
        .unwrap();
    assert_eq!(default, explicit);
    for (p, range) in default.iter().zip(&r) {
        // With a level line of sight the distance along it is the horizontal
        // range.
        assert_eq!(p.range, *range);
        assert_eq!(p.horizontal_range, *range);
    }
}

#[test]
fn vacuum_inclined_line_of_sight_matches_closed_form() {
    // McCoy Ch. 3, §3.4, in axes rotated by the angle of site A (X̃ along
    // the line of sight, Ỹ normal to it): (3.40) X̃ = V0 t cos φ − ½ g t²
    // sin A, (3.41) Ỹ = V0 t sin φ − ½ g t² cos A, (3.38)–(3.39) for the
    // velocity, and (3.51) for t at a given X̃. Here φ is the elevation of
    // the bore above the line of sight. The sight point S lies on the normal
    // to the line of sight at the muzzle, so the distance along the line of
    // sight is X̃ and the height above it is Ỹ − H. Earth frame:
    // x = X̃ cos A − Ỹ sin A, y = X̃ sin A + Ỹ cos A.
    let g = 9.806_65;
    let v0: f64 = 400.0;
    let h_sight = 0.06;
    for (a_deg, phi_deg) in [(10.0, 0.5), (-20.0, 3.0), (30.0, 2.0)] {
        let a = Angle::from_degrees(a_deg).radians();
        let phi = Angle::from_degrees(phi_deg).radians();
        let shot = vacuum_shot(v0)
            .with_line_of_sight_angle(Angle::from_radians(a))
            .with_elevation(Angle::from_radians(phi))
            .with_sight_height(Length::from_meters(h_sight));
        for p in shot.trajectory(&ranges(50.0, 10)).unwrap() {
            let xt = p.range.meters();
            let c = v0 * phi.cos();
            let t = 2.0 * xt / (c * (1.0 + (1.0 - 2.0 * g * xt * a.sin() / (c * c)).sqrt()));
            let yt = v0 * t * phi.sin() - 0.5 * g * t * t * a.cos();
            let vxt = v0 * phi.cos() - g * t * a.sin();
            let vyt = v0 * phi.sin() - g * t * a.cos();
            let scale = xt;
            assert!(rel(p.time.seconds(), t) < 1e-10, "t at {xt}");
            assert!(
                (p.height_above_line_of_sight.meters() - (yt - h_sight)).abs() < 1e-10 * scale,
                "h at {xt}: {} vs {}",
                p.height_above_line_of_sight.meters(),
                yt - h_sight
            );
            assert!(p.windage.meters().abs() < 1e-12);
            let x = xt * a.cos() - yt * a.sin();
            let y = xt * a.sin() + yt * a.cos();
            assert!((p.horizontal_range.meters() - x).abs() < 1e-10 * scale);
            assert!((p.height.meters() - y).abs() < 1e-10 * scale);
            assert!(rel(p.velocity.meters_per_second(), vxt.hypot(vyt)) < 1e-10);
        }
    }
}

#[test]
fn example_3_5_air_gun_on_an_incline() {
    // McCoy Example 3.5 (pp. 50–51): V0 = 250 ft/s, g = 32.174 ft/s², sights
    // set for the level-ground ranges R (superelevation from (3.17),
    // φ = ½ sin⁻¹(g R / V0²)), fired at targets the same distance R along a
    // 30° upward incline (A = 30°), muzzle on the line of sight.
    // Impact height normal to the line of sight at slant distance R: (3.53)
    // ν = √(1 − 4 tan φ sin A), (3.54) Ỹ_I = 4 V0² sin² φ / (g (1 + ν)) ·
    // [1 − 2 cos A / (1 + ν)]. Slant range where the path recrosses the line
    // of sight: (3.46) R_S = (V0²/g) sin 2φ (1 − tan φ tan A) sec A.
    // Printed: Table 3.2 R_S = 56, 110, 210, 297, 370 yd; Table 3.3 Ỹ_I =
    // 8.5 (an erratum: (3.54) gives 8.28), 28.4, 64.6, −33.8 (input
    // rounding; (3.54) gives −33.96), −727 in ((3.54) gives −727.6; the
    // printed value carries the rounding of the printed inputs, as at
    // 300 yd, so it is checked to 1 in, about 0.1 %).
    let g = 32.174_f64;
    let v0 = 250.0_f64;
    let a = Angle::from_degrees(30.0).radians();
    let printed_rs = [56.0, 110.0, 210.0, 297.0, 370.0];
    let printed_y = [None, Some(28.4), Some(64.6), None, Some(-727.0)];
    for (i, r_yd) in [50.0, 100.0, 200.0, 300.0, 400.0].into_iter().enumerate() {
        let r_ft = r_yd * 3.0;
        let phi = 0.5 * (g * r_ft / (v0 * v0)).asin();
        let nu = (1.0 - 4.0 * phi.tan() * a.sin()).sqrt();
        let y_i_ft = 4.0 * v0 * v0 * phi.sin().powi(2) / (g * (1.0 + nu))
            * (1.0 - 2.0 * a.cos() / (1.0 + nu));
        let rs_ft = v0 * v0 / g * (2.0 * phi).sin() * (1.0 - phi.tan() * a.tan()) / a.cos();
        let shot = Shot::new(
            Projectile::new(ConstantDrag::new(0.0).unwrap(), bc(0.3)),
            vacuum(),
            Velocity::from_feet_per_second(v0),
        )
        .with_gravity(Acceleration::from_feet_per_second_squared(g))
        .with_integrator(tight())
        .with_line_of_sight_angle(Angle::from_radians(a))
        .with_elevation(Angle::from_radians(phi));
        let p = shot.trajectory(&[Length::from_yards(r_yd)]).unwrap()[0];
        let y = p.height_above_line_of_sight.feet();
        assert!(
            (y - y_i_ft).abs() < 1e-9 * r_ft,
            "Y_I at {r_yd}: {y} vs {y_i_ft}"
        );
        if let Some(book) = printed_y[i] {
            let tolerance = if r_yd > 300.0 { 1.0 } else { 0.05 };
            assert!((y * 12.0 - book).abs() <= tolerance, "Table 3.3 at {r_yd}");
        }
        let zeros = shot
            .zero_ranges(Length::from_feet(1.5 * rs_ft), Length::from_meters(0.0))
            .unwrap();
        assert_eq!(zeros.len(), 1, "{zeros:?}");
        assert!(rel(zeros[0].feet(), rs_ft) < 1e-8, "R_S at {r_yd}");
        assert!((zeros[0].yards() - printed_rs[i]).abs() <= 0.5);
    }
}

#[test]
fn vacuum_zero_matches_closed_form() {
    // Level line of sight, no cant. Bore direction b = (cos θv cos θh,
    // sin θv, cos θv sin θh). With x = V0 cos θv cos θh t: windage
    // z = x tan θh, so θh = atan(Δw / R). Height y = x tan θv / cos θh −
    // g x² / (2 V0² cos² θv cos² θh); with R' = R / cos θh and T = tan θv,
    // y(R) = H + Δh gives a T² − T + (a + (H + Δh)/R') = 0 with
    // a = g R' / (2 V0²); the low root is T = 2 q / (1 + √(1 − 4 a q)),
    // q = a + (H + Δh)/R'.
    let g = 9.806_65;
    let v0 = 850.0;
    let h_sight = 0.05;
    for (r, dh, dw) in [(300.0, 0.0, 0.0), (300.0, 0.1, 0.2), (91.44, -0.02, -0.05)] {
        let shot = vacuum_shot(v0).with_sight_height(Length::from_meters(h_sight));
        let sol = shot
            .zero(
                Length::from_meters(r),
                ZeroOffset::new(Length::from_meters(dh), Length::from_meters(dw)),
            )
            .unwrap();
        let th = (dw / r).atan();
        let rp = r / th.cos();
        let a = g * rp / (2.0 * v0 * v0);
        let q = a + (h_sight + dh) / rp;
        let tv = (2.0 * q / (1.0 + (1.0 - 4.0 * a * q).sqrt())).atan();
        assert!((sol.windage.radians() - th).abs() < 1e-11, "θh at {r}");
        assert!((sol.elevation.radians() - tv).abs() < 1e-11, "θv at {r}");
    }
}

#[test]
fn zero_with_drag_hits_the_zero_point() {
    // Consistency: firing with the solved angles puts the projectile on the
    // requested offset at the zero distance, and the inverse finds that
    // distance among the zero ranges.
    let base = realistic_shot(Integrator::default());
    let r = Length::from_yards(100.0);
    let offset = ZeroOffset::new(Length::from_inches(1.0), Length::from_inches(-0.5));
    let sol = base.zero(r, offset).unwrap();
    let zeroed = base
        .clone()
        .with_elevation(sol.elevation)
        .with_windage(sol.windage);
    let p = zeroed.trajectory(&[r]).unwrap()[0];
    // The zero solver stops when the miss is within max(1e-9 m, 1e-9 × distance).
    let tolerance = (1e-9 * r.meters()).max(1e-9);
    assert!(
        (p.height_above_line_of_sight.meters() - Length::from_inches(1.0).meters()).abs()
            <= tolerance
    );
    assert!((p.windage.meters() - Length::from_inches(-0.5).meters()).abs() <= tolerance);
    let zeros = zeroed
        .zero_ranges(Length::from_yards(600.0), Length::from_inches(1.0))
        .unwrap();
    assert!(
        zeros.iter().any(|z| (z.meters() - r.meters()).abs() < 1e-5),
        "{zeros:?}"
    );
}

#[test]
fn vacuum_zero_ranges_match_closed_form() {
    // Level line of sight: y(x) = x tan φ − a x², a = g / (2 V0² cos² φ).
    // The path crosses the line of sight (y = H + Δh) at the roots of
    // a x² − x tan φ + (H + Δh) = 0: near zero 2c / (tan φ + √D), far zero
    // (tan φ + √D) / (2a), D = tan² φ − 4 a c, c = H + Δh.
    let g = 9.806_65;
    let v0: f64 = 850.0;
    let h_sight = 0.05;
    let phi = Angle::from_milliradians(2.5).radians();
    for dh in [0.0, -0.03] {
        let shot = vacuum_shot(v0)
            .with_sight_height(Length::from_meters(h_sight))
            .with_elevation(Angle::from_radians(phi));
        let zeros = shot
            .zero_ranges(Length::from_meters(1500.0), Length::from_meters(dh))
            .unwrap();
        let a = g / (2.0 * v0 * v0 * phi.cos() * phi.cos());
        let c = h_sight + dh;
        let d = phi.tan() * phi.tan() - 4.0 * a * c;
        let near = 2.0 * c / (phi.tan() + d.sqrt());
        let far = (phi.tan() + d.sqrt()) / (2.0 * a);
        assert_eq!(zeros.len(), 2, "{zeros:?}");
        assert!(
            (zeros[0].meters() - near).abs() < 1e-5,
            "near {zeros:?} vs {near}"
        );
        assert!(
            (zeros[1].meters() - far).abs() < 1e-5,
            "far {zeros:?} vs {far}"
        );
    }
}

#[test]
fn canted_rifle_in_vacuum() {
    // Level line of sight, elevation θ (toward the rifle's "up"), sight
    // height H along the rifle's "up". Rifle up u' = cos κ ŷ + sin κ ẑ.
    // κ = +90°: u' = +ẑ, the sight is H to the right of the bore and the bore
    // points right by θ: z = x tan θ, y = −g t²/2, windage = z − H.
    // κ = −90°: mirror image: windage = −x tan θ + H.
    // κ = 180°: upside down: y = −x tan θ − g t²/2, height above the line of
    // sight = y + H. In every case t = x / (V0 cos θ).
    let g = 9.806_65;
    let v0: f64 = 600.0;
    let th = 0.002_f64;
    let h_sight = 0.04;
    for kappa_deg in [90_i32, -90, 180] {
        let shot = vacuum_shot(v0)
            .with_elevation(Angle::from_radians(th))
            .with_sight_height(Length::from_meters(h_sight))
            .with_cant(Angle::from_degrees(f64::from(kappa_deg)));
        for p in shot.trajectory(&ranges(100.0, 6)).unwrap() {
            let x = p.range.meters();
            let t = x / (v0 * th.cos());
            let drop = -0.5 * g * t * t;
            let (h, w) = if kappa_deg == 90 {
                (drop, x * th.tan() - h_sight)
            } else if kappa_deg == -90 {
                (drop, -x * th.tan() + h_sight)
            } else {
                (-x * th.tan() + drop + h_sight, 0.0)
            };
            assert!(rel(p.time.seconds(), t) < 1e-10);
            assert!(
                (p.height_above_line_of_sight.meters() - h).abs() < 1e-10,
                "κ {kappa_deg} h at {x}: {} vs {h}",
                p.height_above_line_of_sight.meters()
            );
            assert!(
                (p.windage.meters() - w).abs() < 1e-10,
                "κ {kappa_deg} w at {x}: {} vs {w}",
                p.windage.meters()
            );
        }
    }
}

#[test]
fn lateral_sight_offset_and_windage_angle_in_vacuum() {
    // A sight L to the right of the bore, bore parallel to the line of
    // sight horizontally: the projectile stays L to the left of the line of
    // sight at every range. With a windage angle θh the bore direction has
    // the horizontal slope tan θh, so windage = x tan θh − L, where
    // x = V0 cos θv cos θh t.
    let g = 9.806_65;
    let v0: f64 = 700.0;
    let l = 0.03;
    let tv = 0.001_f64;
    for th in [0.0_f64, 0.0015] {
        let shot = vacuum_shot(v0)
            .with_elevation(Angle::from_radians(tv))
            .with_lateral_sight_offset(Length::from_meters(l))
            .with_windage(Angle::from_radians(th));
        for p in shot.trajectory(&ranges(100.0, 8)).unwrap() {
            let x = p.range.meters();
            let t = x / (v0 * tv.cos() * th.cos());
            let y = v0 * tv.sin() * t - 0.5 * g * t * t;
            assert!((p.windage.meters() - (x * th.tan() - l)).abs() < 1e-10);
            assert!((p.height_above_line_of_sight.meters() - y).abs() < 1e-10);
            assert!(rel(p.time.seconds(), t) < 1e-10);
        }
    }
}

#[test]
fn compass_and_clock_wind_components() {
    // Wind from compass direction δ, shot azimuth α (both clockwise from
    // north). A wind from directly behind the shooter (δ = α + 180°) is a
    // pure tailwind; from the shooter's left (δ = α − 90°) it blows left to
    // right; from 45° right of the line of fire it is a headwind and a
    // right-to-left wind, each of magnitude s / √2.
    let s = 10.0;
    let alpha = Angle::from_degrees(30.0);
    let check = |w: Wind, down: f64, cross: f64| {
        assert!(
            (w.downrange.meters_per_second() - down).abs() < 1e-12,
            "{w:?}"
        );
        assert!(
            (w.crossrange.meters_per_second() - cross).abs() < 1e-12,
            "{w:?}"
        );
        assert_eq!(w.vertical.meters_per_second(), 0.0);
    };
    let r2 = s / 2.0_f64.sqrt();
    check(
        Wind::from_compass(mps(s), Angle::from_degrees(210.0), alpha),
        s,
        0.0,
    );
    check(
        Wind::from_compass(mps(s), Angle::from_degrees(-60.0), alpha),
        0.0,
        s,
    );
    check(
        Wind::from_compass(mps(s), Angle::from_degrees(75.0), alpha),
        -r2,
        -r2,
    );
    // Clock: 12 o'clock is from the target, 3 o'clock from the right.
    check(Wind::from_clock(mps(s), 12.0), -s, 0.0);
    check(Wind::from_clock(mps(s), 3.0), 0.0, -s);
    check(Wind::from_clock(mps(s), 6.0), s, 0.0);
    check(Wind::from_clock(mps(s), 9.0), 0.0, s);
    check(Wind::from_clock(mps(s), 1.5), -r2, -r2);
}

#[test]
fn range_segments_with_equal_winds_equal_constant_wind() {
    let r = ranges(91.44, 10);
    let constant = realistic_shot(tight()).trajectory(&r).unwrap();
    let w = Wind::new(
        Velocity::from_miles_per_hour(-3.0),
        mps(0.0),
        Velocity::from_miles_per_hour(10.0),
    );
    let segmented = RangeSegmentedWind::new(&[
        (Length::from_meters(0.0), w),
        (Length::from_meters(300.0), w),
        (Length::from_meters(600.5), w),
    ])
    .unwrap();
    let table = realistic_shot(tight())
        .with_wind(segmented)
        .trajectory(&r)
        .unwrap();
    for (a, b) in constant.iter().zip(&table) {
        assert!((a.height.meters() - b.height.meters()).abs() < 1e-9);
        assert!((a.windage.meters() - b.windage.meters()).abs() < 1e-9);
        assert!(rel(a.time.seconds(), b.time.seconds()) < 1e-11);
    }
}

#[test]
fn two_wind_segments_without_gravity_match_closed_form() {
    // No gravity, uniform air, constant C_D. Within a segment of constant
    // wind W the air-relative velocity u = V − W obeys du/dt = −k |u| u: a
    // straight line along u's initial direction ê with path length
    // s(τ) = ln(1 + k U τ)/k and speed U / (1 + k U τ), U = |u| at entry.
    // Ground position = entry position + ê s(τ) + W τ. At the boundary the
    // ground velocity is continuous and u jumps by W1 − W2.
    let rho = 1.225;
    let cd = 0.3;
    let c_lb = 0.25;
    let c = ArealDensity::from_pounds_per_square_inch(c_lb).kilograms_per_square_meter();
    let k = rho * std::f64::consts::PI * cd / (8.0 * c);
    let v0 = 800.0_f64;
    let (w1z, w2x, w2z) = (4.0_f64, -3.0_f64, -6.0_f64);
    let x1 = 300.0;
    let segmented = RangeSegmentedWind::new(&[
        (Length::from_meters(0.0), wind(0.0, 0.0, w1z)),
        (Length::from_meters(x1), wind(w2x, 0.0, w2z)),
    ])
    .unwrap();
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(cd).unwrap(), bc(c_lb)),
        uniform_air(),
        mps(v0),
    )
    .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
    .with_integrator(tight())
    .with_wind(segmented);
    // Segment 1.
    let u1 = v0.hypot(w1z);
    let (e1x, e1z) = (v0 / u1, -w1z / u1);
    let s1 = x1 / e1x;
    let t1 = ((k * s1).exp() - 1.0) / (k * u1);
    let z1 = e1z * s1 + w1z * t1;
    let speed1 = u1 / (1.0 + k * u1 * t1);
    let (vx1, vz1) = (e1x * speed1, e1z * speed1 + w1z);
    // Segment 2.
    let (u2x, u2z) = (vx1 - w2x, vz1 - w2z);
    let u2 = u2x.hypot(u2z);
    let (e2x, e2z) = (u2x / u2, u2z / u2);
    let sp = |tau: f64| (1.0 + k * u2 * tau).ln() / k;
    let table = shot.trajectory(&ranges(50.0, 16)).unwrap();
    for p in table {
        let x = p.range.meters();
        let (t, z, v) = if x <= x1 {
            let s = x / e1x;
            let t = ((k * s).exp() - 1.0) / (k * u1);
            let sp1 = u1 / (1.0 + k * u1 * t);
            (t, e1z * s + w1z * t, (e1x * sp1).hypot(e1z * sp1 + w1z))
        } else {
            // Solve x1 + e2x s(τ) + w2x τ = x by bisection.
            let f = |tau: f64| x1 + e2x * sp(tau) + w2x * tau - x;
            let (mut lo, mut hi) = (0.0, 10.0);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if f(mid) < 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let tau = 0.5 * (lo + hi);
            let sp2 = u2 / (1.0 + k * u2 * tau);
            (
                t1 + tau,
                z1 + e2z * sp(tau) + w2z * tau,
                (e2x * sp2 + w2x).hypot(e2z * sp2 + w2z),
            )
        };
        assert!(rel(p.time.seconds(), t) < 1e-10, "t at {x}");
        assert!(
            (p.windage.meters() - z).abs() < 1e-9,
            "z at {x}: {} vs {z}",
            p.windage.meters()
        );
        assert!(rel(p.velocity.meters_per_second(), v) < 1e-10, "v at {x}");
    }
}

#[test]
fn height_profile_with_equal_winds_equals_constant_wind() {
    let r = ranges(91.44, 10);
    let constant = realistic_shot(tight()).trajectory(&r).unwrap();
    let w = Wind::new(
        Velocity::from_miles_per_hour(-3.0),
        mps(0.0),
        Velocity::from_miles_per_hour(10.0),
    );
    let profile = HeightProfileWind::new(&[
        (Length::from_meters(-50.0), w),
        (Length::from_meters(0.3), w),
        (Length::from_meters(50.0), w),
    ])
    .unwrap();
    let table = realistic_shot(tight())
        .with_wind(profile)
        .trajectory(&r)
        .unwrap();
    for (a, b) in constant.iter().zip(&table) {
        assert!((a.height.meters() - b.height.meters()).abs() < 1e-9);
        assert!((a.windage.meters() - b.windage.meters()).abs() < 1e-9);
    }
}

#[test]
fn height_profile_interpolates_linearly() {
    // No gravity and a horizontal launch: the vertical air-relative velocity
    // stays zero, so the projectile stays at height 0. A profile from 0 at
    // −10 m to 2 W at +10 m gives W at height 0 by linear interpolation, and
    // the crosswind closed form applies (see the point-mass crosswind test):
    // s = x U / V0, t = (e^{k s} − 1)/(k U), z = W (t − s / U), U = √(V0² + W²).
    let rho = 1.225;
    let cd = 0.3;
    let c_lb = 0.25;
    let c = ArealDensity::from_pounds_per_square_inch(c_lb).kilograms_per_square_meter();
    let k = rho * std::f64::consts::PI * cd / (8.0 * c);
    let v0: f64 = 850.0;
    let wz: f64 = 4.4704;
    let u = v0.hypot(wz);
    let profile = HeightProfileWind::new(&[
        (Length::from_meters(-10.0), wind(0.0, 0.0, 0.0)),
        (Length::from_meters(10.0), wind(0.0, 0.0, 2.0 * wz)),
    ])
    .unwrap();
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(cd).unwrap(), bc(c_lb)),
        uniform_air(),
        mps(v0),
    )
    .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
    .with_integrator(tight())
    .with_wind(profile);
    for p in shot.trajectory(&ranges(100.0, 10)).unwrap() {
        let x = p.range.meters();
        let s = x * u / v0;
        let t = ((k * s).exp() - 1.0) / (k * u);
        let z = wz * (t - s / u);
        assert!(rel(p.time.seconds(), t) < 1e-10);
        assert!(rel(p.windage.meters(), z) < 1e-8);
    }
}

#[test]
fn height_profile_rejects_heights_outside_it() {
    // A 45° shot climbs far above 5 m.
    let profile = HeightProfileWind::new(&[
        (Length::from_meters(-1.0), wind(0.0, 0.0, 1.0)),
        (Length::from_meters(5.0), wind(0.0, 0.0, 2.0)),
    ])
    .unwrap();
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(0.3).unwrap(), bc(0.3)),
        uniform_air(),
        mps(250.0),
    )
    .with_elevation(Angle::from_degrees(45.0))
    .with_wind(profile);
    assert!(matches!(
        shot.trajectory(&[Length::from_meters(1000.0)]),
        Err(Error::WindHeightOutOfRange { .. })
    ));
    // And the muzzle must be inside the profile.
    let above = HeightProfileWind::new(&[
        (Length::from_meters(1.0), wind(0.0, 0.0, 1.0)),
        (Length::from_meters(5.0), wind(0.0, 0.0, 2.0)),
    ])
    .unwrap();
    assert!(matches!(
        vacuum_shot(300.0)
            .with_wind(above)
            .trajectory(&[Length::from_meters(10.0)]),
        Err(Error::WindHeightOutOfRange { .. })
    ));
}

#[test]
fn equal_bands_with_a_wind_gradient_equal_single_bc() {
    // Exercises band-boundary detection when the wind changes along the
    // path: equal bands are inert, so the result must equal the unbanded one.
    let profile = HeightProfileWind::new(&[
        (Length::from_meters(-100.0), wind(-2.0, 0.0, 1.0)),
        (Length::from_meters(0.0), wind(0.0, 0.0, 3.0)),
        (Length::from_meters(100.0), wind(5.0, 0.0, 8.0)),
    ])
    .unwrap();
    let run = |b: BallisticCoefficient| {
        Shot::new(
            Projectile::new(ConstantDrag::new(0.3).unwrap(), b),
            uniform_air(),
            mps(250.0),
        )
        .with_elevation(Angle::from_degrees(8.0))
        .with_integrator(tight())
        .with_wind(profile.clone())
        .trajectory(&ranges(100.0, 8))
        .unwrap()
    };
    let banded = BallisticCoefficient::banded(&[
        (mps(0.0), ArealDensity::from_pounds_per_square_inch(0.4)),
        (mps(150.0), ArealDensity::from_pounds_per_square_inch(0.4)),
        (mps(200.0), ArealDensity::from_pounds_per_square_inch(0.4)),
    ])
    .unwrap();
    for (a, b) in run(bc(0.4)).iter().zip(&run(banded)) {
        assert!((a.height.meters() - b.height.meters()).abs() < 1e-9);
        assert!((a.windage.meters() - b.windage.meters()).abs() < 1e-9);
    }
}

#[test]
fn vacuum_lead_matches_closed_form() {
    // Level rifle and line of sight, no drag. With windage angle θh the
    // projectile reaches the target plane (x = R) at t = R / (V0 cos θv cos θh)
    // with windage R tan θh. Hitting a target moving across at v_t needs
    // R tan θh = v_t t, i.e. sin θh = v_t / (V0 cos θv). The stationary
    // solution is θh = 0, so the lead angle is θh itself and the linear lead
    // is v_t t.
    let v0 = 800.0_f64;
    let tv = 0.001_f64;
    let r = 300.0;
    for vt in [3.0, -5.0] {
        let lead = vacuum_shot(v0)
            .with_elevation(Angle::from_radians(tv))
            .lead(Length::from_meters(r), mps(vt))
            .unwrap();
        let th = (vt / (v0 * tv.cos())).asin();
        let t = r / (v0 * tv.cos() * th.cos());
        assert!((lead.angle.radians() - th).abs() < 1e-11);
        assert!((lead.windage.radians() - th).abs() < 1e-11);
        assert!((lead.distance.meters() - vt * t).abs() < 1e-9);
        assert!(rel(lead.time_of_flight.seconds(), t) < 1e-10);
    }
}

#[test]
fn powder_temperature_relations() {
    // Linear: 2800 ft/s at 59 °F, 1.5 (ft/s)/°F → at 99 °F, 2800 + 1.5 · 40
    // = 2860 ft/s; at 19 °F, 2740 ft/s.
    let mv = MuzzleVelocity::linear(
        Velocity::from_feet_per_second(2800.0),
        Temperature::from_fahrenheit(59.0),
        TemperatureSensitivity::from_feet_per_second_per_fahrenheit(1.5),
    )
    .unwrap();
    let at = |t: f64| {
        mv.at(Temperature::from_fahrenheit(t))
            .unwrap()
            .feet_per_second()
    };
    assert!(rel(at(99.0), 2860.0) < 1e-12);
    assert!(rel(at(19.0), 2740.0) < 1e-12);
    assert!(rel(at(59.0), 2800.0) < 1e-12);
    // Table with linear interpolation: halfway between (20 °C, 820 m/s) and
    // (40 °C, 830 m/s) is 825 m/s.
    let table = MuzzleVelocity::table(&[
        (Temperature::from_celsius(0.0), mps(800.0)),
        (Temperature::from_celsius(20.0), mps(820.0)),
        (Temperature::from_celsius(40.0), mps(830.0)),
    ])
    .unwrap();
    let v = table.at(Temperature::from_celsius(30.0)).unwrap();
    assert!(rel(v.meters_per_second(), 825.0) < 1e-12);
    let v = table.at(Temperature::from_celsius(0.0)).unwrap();
    assert!(rel(v.meters_per_second(), 800.0) < 1e-12);
    assert!(matches!(
        table.at(Temperature::from_celsius(41.0)),
        Err(Error::TemperatureOutOfRange { .. })
    ));
    assert!(MuzzleVelocity::table(&[(Temperature::from_celsius(0.0), mps(800.0))]).is_err());
}

#[test]
fn rejects_invalid_geometry_and_wind_inputs() {
    let shot = vacuum_shot(800.0);
    assert!(matches!(
        shot.zero(Length::from_meters(0.0), ZeroOffset::default()),
        Err(Error::InvalidParameter { .. })
    ));
    assert!(
        shot.clone()
            .with_line_of_sight_angle(Angle::from_degrees(90.0))
            .trajectory(&[Length::from_meters(10.0)])
            .is_err()
    );
    assert!(
        shot.clone()
            .with_cant(Angle::from_radians(f64::NAN))
            .trajectory(&[Length::from_meters(10.0)])
            .is_err()
    );
    assert!(
        shot.clone()
            .with_cant(Angle::from_degrees(5.0))
            .lead(Length::from_meters(100.0), mps(2.0))
            .is_err()
    );
    assert!(RangeSegmentedWind::new(&[(Length::from_meters(5.0), Wind::default())]).is_err());
    assert!(
        RangeSegmentedWind::new(&[
            (Length::from_meters(0.0), Wind::default()),
            (Length::from_meters(0.0), Wind::default()),
        ])
        .is_err()
    );
    assert!(HeightProfileWind::new(&[(Length::from_meters(0.0), Wind::default())]).is_err());
    assert!(
        HeightProfileWind::new(&[
            (Length::from_meters(1.0), Wind::default()),
            (Length::from_meters(0.0), Wind::default()),
        ])
        .is_err()
    );
    assert!(
        RangeSegmentedWind::new(&[(Length::from_meters(0.0), wind(f64::NAN, 0.0, 0.0))]).is_err()
    );
}
