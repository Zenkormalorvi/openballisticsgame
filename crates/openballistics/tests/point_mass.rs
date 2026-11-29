// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Point-mass trajectory tests against closed-form solutions and
//! convergence checks. Expected values come from the formulas cited in each
//! test, never from the solver.

use openballistics::atmosphere::{ArmyStandardMetro, UniformAtmosphere};
use openballistics::drag::{ConstantDrag, DragTable};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Projectile, Shot, Wind,
};
use openballistics::units::{
    Acceleration, Angle, AngularVelocity, ArealDensity, Density, Length, Temperature, Time,
    Velocity,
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

/// A tight-tolerance integrator for checking the model against closed-form
/// solutions, so that integration error does not mask model error. The
/// default integrator's own accuracy is tested separately.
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

/// A smooth, made-up drag curve shaped like a boat-tail rifle bullet's
/// (flat subsonic, transonic rise, slow supersonic decline). Used only to
/// exercise the solver; no physical claim.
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

#[test]
fn vacuum_trajectory_matches_closed_form() {
    // McCoy, Modern Exterior Ballistics, Ch. 3: (3.9)–(3.14).
    // V_x = V0 cos φ, V_y = V0 sin φ − g t, t = X/(V0 cos φ),
    // Y = X tan φ − g X² / (2 V0² cos² φ).
    let g = 9.806_65;
    for (v0, phi_deg) in [(850.0, 0.5), (850.0, 10.0), (300.0, 45.0), (300.0, 75.0)] {
        let phi = Angle::from_degrees(phi_deg);
        let projectile = Projectile::new(ConstantDrag::new(0.0).unwrap(), bc(0.3));
        let shot = Shot::new(projectile, vacuum(), Velocity::from_meters_per_second(v0))
            .with_elevation(phi);
        let range_max = v0 * v0 * (2.0 * phi.radians()).sin() / g; // (3.16)
        let ranges: Vec<Length> = (1..=10)
            .map(|k| Length::from_meters(range_max * f64::from(k) / 10.0))
            .collect();
        let table = shot.trajectory(&ranges).unwrap();
        for p in &table {
            let x = p.range.meters();
            let t = x / (v0 * phi.cos());
            let y = x * phi.tan() - g * x * x / (2.0 * v0 * v0 * phi.cos() * phi.cos());
            let vx = v0 * phi.cos();
            let vy = v0 * phi.sin() - g * t;
            let v = (vx * vx + vy * vy).sqrt();
            assert!(rel(p.time.seconds(), t) < 1e-9, "t at {x}");
            // Y passes through zero at the level-ground range: compare
            // against the scale of the trajectory instead.
            let y_scale = v0 * v0 * phi.sin() * phi.sin() / (2.0 * g); // (3.21)
            assert!(
                (p.height.meters() - y).abs() < 1e-9 * y_scale.max(1.0),
                "y at {x}"
            );
            assert!(rel(p.velocity.meters_per_second(), v) < 1e-9, "v at {x}");
        }
    }
}

#[test]
fn vacuum_mortar_example() {
    // McCoy Example 3.3 (p. 45): V0 = 80 m/s, g = 9.807 m/s², level range
    // 600 m. Elevations from (3.17), (3.20): ½ asin(R g / V0²) and its
    // complement; book values 33.42° and 56.58°, summits 99 m and 227 m.
    let v0: f64 = 80.0;
    let g = 9.807;
    let low = 0.5 * (600.0 * g / (v0 * v0)).asin();
    let high = std::f64::consts::FRAC_PI_2 - low;
    assert!((low.to_degrees() - 33.42).abs() < 0.005);
    assert!((high.to_degrees() - 56.58).abs() < 0.005);
    for (phi, summit_book) in [(low, 99.0), (high, 227.0)] {
        let projectile = Projectile::new(ConstantDrag::new(0.0).unwrap(), bc(1.0));
        let shot = Shot::new(projectile, vacuum(), Velocity::from_meters_per_second(v0))
            .with_elevation(Angle::from_radians(phi))
            .with_gravity(Acceleration::from_meters_per_second_squared(g));
        let table = shot
            .trajectory(&[Length::from_meters(300.0), Length::from_meters(600.0)])
            .unwrap();
        // Summit at R/2 (p. 45); height there from (3.21).
        let summit = v0 * v0 * phi.sin() * phi.sin() / (2.0 * g);
        assert!((table[0].height.meters() - summit).abs() < 1e-9 * summit);
        assert!((table[0].height.meters() - summit_book).abs() < 0.5);
        // Lands at 600 m.
        assert!(table[1].height.meters().abs() < 1e-9 * summit);
    }
}

#[test]
fn drag_without_gravity_matches_closed_form() {
    // With g = 0, uniform air and constant C_D, the motion is a straight
    // line along the launch direction and dv/dt = −k v² with
    // k = ρ π C_D / (8 C) (McCoy (6.5)). Then v = v0 / (1 + k v0 t) and the
    // distance travelled is s = ln(1 + k v0 t) / k, so t = (e^{k s} − 1) /
    // (k v0) and v = v0 e^{−k s}.
    let rho = 1.225;
    let cd = 0.3;
    let c_lb = 0.25;
    let c = ArealDensity::from_pounds_per_square_inch(c_lb).kilograms_per_square_meter();
    let k = rho * std::f64::consts::PI * cd / (8.0 * c);
    let v0 = 900.0;
    let phi = Angle::from_degrees(20.0);
    let projectile = Projectile::new(ConstantDrag::new(cd).unwrap(), bc(c_lb));
    let shot = Shot::new(
        projectile,
        uniform_air(),
        Velocity::from_meters_per_second(v0),
    )
    .with_elevation(phi)
    .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
    .with_integrator(tight());
    let ranges: Vec<Length> = (1..=20)
        .map(|i| Length::from_meters(100.0 * f64::from(i)))
        .collect();
    for p in shot.trajectory(&ranges).unwrap() {
        let s = p.range.meters() / phi.cos();
        let t = ((k * s).exp() - 1.0) / (k * v0);
        let v = v0 * (-k * s).exp();
        assert!(rel(p.time.seconds(), t) < 1e-10);
        assert!(rel(p.velocity.meters_per_second(), v) < 1e-10);
        assert!(rel(p.height.meters(), s * phi.sin()) < 1e-10);
    }
}

#[test]
fn drag_against_head_wind_without_gravity() {
    // Same closed form in the frame of the air: with a constant wind W⃗ the
    // air-relative velocity obeys du/dt = −k |u| u, a straight line along
    // u0 = V0 − W. Ground position = air-relative path + W t.
    let rho = 1.225;
    let cd = 0.25;
    let c_lb = 0.3;
    let c = ArealDensity::from_pounds_per_square_inch(c_lb).kilograms_per_square_meter();
    let k = rho * std::f64::consts::PI * cd / (8.0 * c);
    let v0 = 800.0;
    let w = -10.0; // 10 m/s headwind
    let u0 = v0 - w;
    let projectile = Projectile::new(ConstantDrag::new(cd).unwrap(), bc(c_lb));
    let shot = Shot::new(
        projectile,
        uniform_air(),
        Velocity::from_meters_per_second(v0),
    )
    .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
    .with_integrator(tight())
    .with_wind(Wind::new(
        Velocity::from_meters_per_second(w),
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(0.0),
    ));
    let table = shot
        .trajectory(&[Length::from_meters(500.0), Length::from_meters(1000.0)])
        .unwrap();
    for p in table {
        // Solve x(t) = ln(1 + k u0 t)/k + w t = X for t by bisection, an
        // independent computation.
        let x_target = p.range.meters();
        let f = |t: f64| (1.0 + k * u0 * t).ln() / k + w * t - x_target;
        let (mut lo, mut hi) = (0.0, 10.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if f(mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let t = 0.5 * (lo + hi);
        let v = u0 / (1.0 + k * u0 * t) + w;
        assert!(rel(p.time.seconds(), t) < 1e-10);
        assert!(rel(p.velocity.meters_per_second(), v) < 1e-10);
    }
}

fn realistic_shot(integrator: Integrator) -> Shot<DragTable, ArmyStandardMetro> {
    let projectile = Projectile::new(rifle_like_table(), bc(0.25));
    Shot::new(
        projectile,
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(30.0))
    .with_wind(Wind::new(
        Velocity::from_miles_per_hour(-3.0),
        Velocity::from_meters_per_second(0.0),
        Velocity::from_miles_per_hour(10.0),
    ))
    .with_integrator(integrator)
}

fn ranges_yd(max: u32) -> Vec<Length> {
    (1..=max / 100)
        .map(|k| Length::from_yards(100.0 * f64::from(k)))
        .collect()
}

#[test]
fn fixed_step_rk4_converges_at_fourth_order() {
    // Smooth right-hand side (constant C_D, Army Standard Metro density
    // varying with height) and steps large enough that round-off does not
    // dominate the differences.
    let run = |dt: f64| {
        let projectile = Projectile::new(ConstantDrag::new(0.3).unwrap(), bc(0.25));
        Shot::new(
            projectile,
            ArmyStandardMetro::standard(),
            Velocity::from_feet_per_second(2800.0),
        )
        .with_elevation(Angle::from_degrees(5.0))
        .with_integrator(Integrator::FixedRungeKutta4 {
            step: Time::from_seconds(dt),
        })
        .trajectory(&[Length::from_yards(1500.0)])
        .unwrap()[0]
            .height
            .meters()
    };
    let y1 = run(0.064);
    let y2 = run(0.032);
    let y3 = run(0.016);
    let ratio = (y1 - y2) / (y2 - y3);
    // Global error O(h⁴): successive differences shrink by 2⁴ = 16.
    assert!((ratio - 16.0).abs() < 1.0, "ratio {ratio}");
}

#[test]
fn adaptive_default_matches_tight_reference() {
    let reference = realistic_shot(Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-13)
            .with_position(Length::from_meters(1e-12))
            .with_velocity(Velocity::from_meters_per_second(1e-12))
            .with_spin(AngularVelocity::from_radians_per_second(1e-12)),
    ))
    .trajectory(&ranges_yd(1200))
    .unwrap();
    let default = realistic_shot(Integrator::default())
        .trajectory(&ranges_yd(1200))
        .unwrap();
    for (a, b) in default.iter().zip(reference.iter()) {
        // Drop at 1000 yd is several metres; 1 µm absolute is ~1e-7
        // relative, far below the effect of a 1 ft/s muzzle velocity change.
        assert!((a.height.meters() - b.height.meters()).abs() < 1e-6);
        assert!((a.windage.meters() - b.windage.meters()).abs() < 1e-6);
        assert!(rel(a.time.seconds(), b.time.seconds()) < 1e-9);
        assert!(
            rel(
                a.velocity.meters_per_second(),
                b.velocity.meters_per_second()
            ) < 1e-9
        );
    }
    // And the integration error is far below the effect of a 1 ft/s change
    // in muzzle velocity.
    let faster = {
        let projectile = Projectile::new(rifle_like_table(), bc(0.25));
        Shot::new(
            projectile,
            ArmyStandardMetro::standard(),
            Velocity::from_feet_per_second(2801.0),
        )
        .with_elevation(Angle::from_moa(30.0))
        .with_wind(Wind::new(
            Velocity::from_miles_per_hour(-3.0),
            Velocity::from_meters_per_second(0.0),
            Velocity::from_miles_per_hour(10.0),
        ))
        .trajectory(&ranges_yd(1000))
        .unwrap()
    };
    let effect = (faster[9].height.meters() - reference[9].height.meters()).abs();
    let error = (default[9].height.meters() - reference[9].height.meters()).abs();
    assert!(error * 100.0 < effect, "error {error}, effect {effect}");
}

#[test]
fn equal_bands_equal_single_bc() {
    // Mathematically identical problems; landing on the (inert) band
    // boundaries changes the step sequence, so compare at a tight tolerance
    // where integration error is negligible.
    let single = realistic_shot(tight())
        .trajectory(&ranges_yd(1000))
        .unwrap();
    let banded = {
        let b = BallisticCoefficient::banded(&[
            (
                Velocity::from_feet_per_second(0.0),
                ArealDensity::from_pounds_per_square_inch(0.25),
            ),
            (
                Velocity::from_feet_per_second(1800.0),
                ArealDensity::from_pounds_per_square_inch(0.25),
            ),
            (
                Velocity::from_feet_per_second(2400.0),
                ArealDensity::from_pounds_per_square_inch(0.25),
            ),
        ])
        .unwrap();
        Shot::new(
            Projectile::new(rifle_like_table(), b),
            ArmyStandardMetro::standard(),
            Velocity::from_feet_per_second(2800.0),
        )
        .with_elevation(Angle::from_moa(30.0))
        .with_integrator(tight())
        .with_wind(Wind::new(
            Velocity::from_miles_per_hour(-3.0),
            Velocity::from_meters_per_second(0.0),
            Velocity::from_miles_per_hour(10.0),
        ))
        .trajectory(&ranges_yd(1000))
        .unwrap()
    };
    for (a, b) in single.iter().zip(banded.iter()) {
        assert!((a.height.meters() - b.height.meters()).abs() < 1e-9);
        assert!(
            rel(
                a.velocity.meters_per_second(),
                b.velocity.meters_per_second()
            ) < 1e-10
        );
    }
}

#[test]
fn bands_switch_at_the_bound() {
    // Uniform air, no gravity, constant C_D: within each band the speed
    // follows v = v0 e^{−k s} along the path (see the no-gravity test). With
    // two bands the decay rate changes exactly where v crosses the bound,
    // so the speed at distance s is known in closed form.
    let rho = 1.225;
    let cd = 0.3;
    let (c_slow, c_fast) = (0.2, 0.3);
    let to_si = |c: f64| ArealDensity::from_pounds_per_square_inch(c).kilograms_per_square_meter();
    let k_slow = rho * std::f64::consts::PI * cd / (8.0 * to_si(c_slow));
    let k_fast = rho * std::f64::consts::PI * cd / (8.0 * to_si(c_fast));
    let v0: f64 = 900.0;
    let bound: f64 = 600.0;
    let s_switch = (v0 / bound).ln() / k_fast;
    let b = BallisticCoefficient::banded(&[
        (
            Velocity::from_meters_per_second(0.0),
            ArealDensity::from_pounds_per_square_inch(c_slow),
        ),
        (
            Velocity::from_meters_per_second(bound),
            ArealDensity::from_pounds_per_square_inch(c_fast),
        ),
    ])
    .unwrap();
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(cd).unwrap(), b),
        uniform_air(),
        Velocity::from_meters_per_second(v0),
    )
    .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
    .with_integrator(tight());
    let ranges: Vec<Length> = (1..=30)
        .map(|i| Length::from_meters(50.0 * f64::from(i)))
        .collect();
    for p in shot.trajectory(&ranges).unwrap() {
        let s = p.range.meters();
        let v = if s <= s_switch {
            v0 * (-k_fast * s).exp()
        } else {
            bound * (-k_slow * (s - s_switch)).exp()
        };
        assert!(
            rel(p.velocity.meters_per_second(), v) < 1e-10,
            "at {s}: {} vs {v}",
            p.velocity.meters_per_second()
        );
    }
}

#[test]
fn reports_muzzle_at_zero_range() {
    let table = realistic_shot(Integrator::default())
        .with_sight_height(Length::from_inches(1.5))
        .trajectory(&[Length::from_meters(0.0), Length::from_meters(100.0)])
        .unwrap();
    assert_eq!(table[0].time.seconds(), 0.0);
    assert!((table[0].height_above_line_of_sight.inches() + 1.5).abs() < 1e-12);
    assert!((table[0].velocity.feet_per_second() - 2800.0).abs() < 1e-9);
}

#[test]
fn rejects_invalid_inputs() {
    let shot = realistic_shot(Integrator::default());
    assert!(
        shot.trajectory(&[Length::from_meters(200.0), Length::from_meters(100.0)])
            .is_err()
    );
    assert!(shot.trajectory(&[Length::from_meters(-1.0)]).is_err());
    assert!(
        realistic_shot(Integrator::default())
            .with_elevation(Angle::from_degrees(90.0))
            .trajectory(&[Length::from_meters(100.0)])
            .is_err()
    );
}

#[test]
fn drag_table_range_errors_are_reported() {
    // A table that ends at Mach 2 cannot handle a Mach 2.5 launch.
    let table = DragTable::new(&[(0.0, 0.3), (2.0, 0.3)]).unwrap();
    let shot = Shot::new(
        Projectile::new(table, bc(0.3)),
        ArmyStandardMetro::standard(),
        Velocity::from_meters_per_second(850.0),
    );
    assert!(matches!(
        shot.trajectory(&[Length::from_meters(100.0)]),
        Err(openballistics::Error::MachOutOfRange { .. })
    ));
}

fn high_angle_shot(bc_value: BallisticCoefficient, integrator: Integrator) -> Vec<f64> {
    // Uniform air, constant C_D 0.3, 250 m/s at 45°: the airspeed falls to
    // a minimum near the summit and then rises.
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(0.3).unwrap(), bc_value),
        uniform_air(),
        Velocity::from_meters_per_second(250.0),
    )
    .with_elevation(Angle::from_degrees(45.0))
    .with_integrator(integrator);
    let ranges: Vec<Length> = (1..=13)
        .map(|i| Length::from_meters(300.0 * f64::from(i)))
        .collect();
    shot.trajectory(&ranges)
        .unwrap()
        .iter()
        .map(|p| p.height.meters())
        .collect()
}

#[test]
fn brief_dip_into_a_band_is_detected() {
    // Find the airspeed minimum with a single coefficient (C = 1.0 lb/in²)
    // by sampling densely, then put a band bound 1 mm/s above it: the
    // airspeed dips into the lower band only briefly, but once it does the
    // lower coefficient raises drag and keeps it there. Every integrator
    // setting must see the dip and agree; the no-dip answer differs by
    // hundreds of metres.
    let single = bc(1.0);
    let probe = Shot::new(
        Projectile::new(ConstantDrag::new(0.3).unwrap(), single.clone()),
        uniform_air(),
        Velocity::from_meters_per_second(250.0),
    )
    .with_elevation(Angle::from_degrees(45.0))
    .with_integrator(tight());
    let dense: Vec<Length> = (1..=40_000)
        .map(|i| Length::from_meters(0.1 * f64::from(i)))
        .collect();
    let v_min = probe
        .trajectory(&dense)
        .unwrap()
        .iter()
        .map(|p| p.airspeed.meters_per_second())
        .fold(f64::INFINITY, f64::min);
    let banded = BallisticCoefficient::banded(&[
        (
            Velocity::from_meters_per_second(0.0),
            ArealDensity::from_pounds_per_square_inch(0.5),
        ),
        (
            Velocity::from_meters_per_second(v_min + 1e-3),
            ArealDensity::from_pounds_per_square_inch(1.0),
        ),
    ])
    .unwrap();
    let no_dip = high_angle_shot(single, tight());
    let tight_result = high_angle_shot(banded.clone(), tight());
    let default_result = high_angle_shot(banded.clone(), Integrator::default());
    let fixed_fine = high_angle_shot(
        banded.clone(),
        Integrator::FixedRungeKutta4 {
            step: Time::from_seconds(1e-3),
        },
    );
    let fixed_coarse = high_angle_shot(
        banded,
        Integrator::FixedRungeKutta4 {
            step: Time::from_seconds(0.05),
        },
    );
    let last = tight_result.len() - 1;
    let scale = tight_result.iter().fold(0.0_f64, |m, h| m.max(h.abs()));
    assert!((tight_result[last] - no_dip[last]).abs() > 100.0);
    for i in 0..=last {
        // Default tolerance: about 1e-8 relative to the trajectory's size
        // over this 30 s flight.
        assert!((default_result[i] - tight_result[i]).abs() < 1e-7 * scale);
        assert!((fixed_fine[i] - tight_result[i]).abs() < 1e-5);
        assert!((fixed_coarse[i] - tight_result[i]).abs() < 0.1);
    }
}

#[test]
fn three_bands_closed_form_with_large_fixed_steps() {
    // No gravity, uniform air, constant C_D, three bands. Within band j the
    // speed decays as v = v_start e^{−k_j s} along the path (see
    // drag_without_gravity_matches_closed_form), so with bounds b2 > b1:
    // s1 = ln(v0/b2)/k3, s2 = s1 + ln(b2/b1)/k2, and
    // v(s) = v0 e^{−k3 s} (s ≤ s1), b2 e^{−k2 (s − s1)} (s1 < s ≤ s2),
    // b1 e^{−k1 (s − s2)} (s > s2). A 0.25 s step contains more than one
    // bound, which exercises successive crossings within one step.
    let rho = 1.225;
    let cd = 0.3;
    let (c1, c2, c3) = (0.15, 0.25, 0.4);
    let to_si = |c: f64| ArealDensity::from_pounds_per_square_inch(c).kilograms_per_square_meter();
    let k = |c: f64| rho * std::f64::consts::PI * cd / (8.0 * to_si(c));
    let (k1, k2, k3) = (k(c1), k(c2), k(c3));
    let v0: f64 = 900.0;
    let (b1, b2): (f64, f64) = (500.0, 520.0);
    let s1 = (v0 / b2).ln() / k3;
    let s2 = s1 + (b2 / b1).ln() / k2;
    let b = BallisticCoefficient::banded(&[
        (
            Velocity::from_meters_per_second(0.0),
            ArealDensity::from_pounds_per_square_inch(c1),
        ),
        (
            Velocity::from_meters_per_second(b1),
            ArealDensity::from_pounds_per_square_inch(c2),
        ),
        (
            Velocity::from_meters_per_second(b2),
            ArealDensity::from_pounds_per_square_inch(c3),
        ),
    ])
    .unwrap();
    for integrator in [
        tight(),
        Integrator::FixedRungeKutta4 {
            step: Time::from_seconds(0.25),
        },
    ] {
        let shot = Shot::new(
            Projectile::new(ConstantDrag::new(cd).unwrap(), b.clone()),
            uniform_air(),
            Velocity::from_meters_per_second(v0),
        )
        .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
        .with_integrator(integrator);
        let ranges: Vec<Length> = (1..=40)
            .map(|i| Length::from_meters(50.0 * f64::from(i)))
            .collect();
        let fixed = matches!(integrator, Integrator::FixedRungeKutta4 { .. });
        for p in shot.trajectory(&ranges).unwrap() {
            let s = p.range.meters();
            let v = if s <= s1 {
                v0 * (-k3 * s).exp()
            } else if s <= s2 {
                b2 * (-k2 * (s - s1)).exp()
            } else {
                b1 * (-k1 * (s - s2)).exp()
            };
            let tolerance = if fixed { 1e-6 } else { 1e-10 };
            assert!(rel(p.velocity.meters_per_second(), v) < tolerance, "at {s}");
        }
    }
}

#[test]
fn converted_ballistic_coefficient_gives_the_same_trajectory() {
    use openballistics::trajectory::convert_ballistic_coefficient;
    // With constant drag models the conversion is C_to = C_from · cd_to /
    // cd_from at any Mach, and both descriptions give the same drag factor
    // ρ π C_D / (8 C).
    let from = ConstantDrag::new(0.3).unwrap();
    let to = ConstantDrag::new(0.2).unwrap();
    let c_from = ArealDensity::from_pounds_per_square_inch(0.3);
    let c_to = convert_ballistic_coefficient(c_from, &from, &to, 1.5).unwrap();
    assert!(rel(c_to.pounds_per_square_inch(), 0.3 * 0.2 / 0.3) < 1e-15);
    let run = |drag: ConstantDrag, c: ArealDensity| {
        Shot::new(
            Projectile::new(drag, BallisticCoefficient::new(c).unwrap()),
            ArmyStandardMetro::standard(),
            Velocity::from_feet_per_second(2800.0),
        )
        .with_elevation(Angle::from_moa(20.0))
        .with_integrator(tight())
        .trajectory(&ranges_yd(800))
        .unwrap()
    };
    for (a, b) in run(from, c_from).iter().zip(run(to, c_to).iter()) {
        assert!((a.height.meters() - b.height.meters()).abs() < 1e-9);
        assert!(
            rel(
                a.velocity.meters_per_second(),
                b.velocity.meters_per_second()
            ) < 1e-12
        );
    }
}

#[test]
fn crosswind_without_gravity_matches_closed_form() {
    // In the frame of the air the motion is a straight line along
    // u0 = (v0, 0, −W_z) with |u0| = U and path length s(t) = ln(1 + k U t)/k.
    // Ground position = air-frame position + W t, so x = s v0 / U and
    // z = W_z (t − s/U). For a given x: s = x U / v0, t = (e^{k s} − 1)/(k U).
    let rho = 1.225;
    let cd = 0.3;
    let c_lb = 0.25;
    let c = ArealDensity::from_pounds_per_square_inch(c_lb).kilograms_per_square_meter();
    let k = rho * std::f64::consts::PI * cd / (8.0 * c);
    let v0: f64 = 850.0;
    let wz: f64 = 4.4704; // 10 mph, left to right
    let u = (v0 * v0 + wz * wz).sqrt();
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(cd).unwrap(), bc(c_lb)),
        uniform_air(),
        Velocity::from_meters_per_second(v0),
    )
    .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
    .with_integrator(tight())
    .with_wind(Wind::new(
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(wz),
    ));
    let ranges: Vec<Length> = (1..=10)
        .map(|i| Length::from_meters(100.0 * f64::from(i)))
        .collect();
    for p in shot.trajectory(&ranges).unwrap() {
        let x = p.range.meters();
        let s = x * u / v0;
        let t = ((k * s).exp() - 1.0) / (k * u);
        let z = wz * (t - s / u);
        assert!(rel(p.time.seconds(), t) < 1e-10);
        assert!(
            rel(p.windage.meters(), z) < 1e-8,
            "z at {x}: {} vs {z}",
            p.windage.meters()
        );
    }
}

#[test]
fn dense_and_sparse_output_agree() {
    // Landing on many output ranges must not degrade accuracy: the event
    // steps use the same error-controlled propagator as ordinary steps.
    let sparse = realistic_shot(Integrator::default())
        .trajectory(&[Length::from_yards(1000.0)])
        .unwrap();
    let dense_ranges: Vec<Length> = (1..=1000)
        .map(|i| Length::from_yards(f64::from(i)))
        .collect();
    let dense = realistic_shot(Integrator::default())
        .trajectory(&dense_ranges)
        .unwrap();
    let a = &sparse[0];
    let b = &dense[999];
    assert!((a.height.meters() - b.height.meters()).abs() < 5e-8);
    assert!(
        rel(
            a.velocity.meters_per_second(),
            b.velocity.meters_per_second()
        ) < 1e-9
    );
}

#[test]
fn kinetic_energy() {
    use openballistics::units::Mass;
    let projectile = Projectile::new(rifle_like_table(), bc(0.25))
        .with_mass(Mass::from_grains(168.0))
        .unwrap();
    let table = Shot::new(
        projectile,
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(2650.0),
    )
    .trajectory(&[Length::from_meters(0.0), Length::from_yards(500.0)])
    .unwrap();
    for p in table {
        let m = Mass::from_grains(168.0).kilograms();
        let v = p.velocity.meters_per_second();
        let e = p.energy.unwrap().joules();
        assert!(rel(e, 0.5 * m * v * v) < 1e-15);
    }
}

#[test]
fn bands_that_trap_the_speed_are_reported() {
    // Near the airspeed minimum of a high-angle shot, a slower band with a
    // much larger ballistic coefficient (less drag) would make the speed
    // rise again as soon as it enters the band, trapping it at the bound.
    let banded = BallisticCoefficient::banded(&[
        (
            Velocity::from_meters_per_second(0.0),
            ArealDensity::from_pounds_per_square_inch(5.0),
        ),
        (
            Velocity::from_meters_per_second(109.0),
            ArealDensity::from_pounds_per_square_inch(1.0),
        ),
    ])
    .unwrap();
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(0.3).unwrap(), banded),
        uniform_air(),
        Velocity::from_meters_per_second(250.0),
    )
    .with_elevation(Angle::from_degrees(45.0));
    match shot.trajectory(&[Length::from_meters(3900.0)]) {
        Err(openballistics::Error::BandBoundaryReversal { bound_m_s, time_s }) => {
            assert!((bound_m_s - 109.0).abs() < 1e-12);
            assert!(time_s > 0.0);
        }
        other => panic!("expected BandBoundaryReversal, got {other:?}"),
    }
}
