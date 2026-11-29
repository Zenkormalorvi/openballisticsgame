// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Aerodynamic jump due to a crosswind at the muzzle: the crosswind case
//! of R. L. McCoy, *Modern Exterior Ballistics*, Ch. 12, §12.9 (Table 12.2,
//! pp. 266–270), equations (12.93)–(12.98), reproduced with the book's
//! inputs; its signs; and its effect on a trajectory. Expected values come
//! from the book or from the closed form, never from the solver.

mod support;

use openballistics::Error;
use openballistics::atmosphere::StandardAtmosphere;
use openballistics::effects::{MuzzleConditions, aerodynamic_jump};
use openballistics::stability::{SpinProperties, Twist};
use openballistics::trajectory::{Projectile, Shot, Wind};
use openballistics::units::{Acceleration, Angle, Density, Length, Mass, Velocity};

/// McCoy's crosswind example: 10 mph = 14.667 ft/s from the left, MV
/// 2600 ft/s, launch Mach 2.33, sea-level air.
fn conditions(crosswind_fps: f64, vertical_fps: f64) -> MuzzleConditions {
    MuzzleConditions::new(
        Velocity::from_feet_per_second(2600.0),
        2.33,
        Density::from_pounds_per_cubic_foot(0.076_474),
    )
    .with_crosswind(Velocity::from_feet_per_second(crosswind_fps))
    .with_vertical_wind(Velocity::from_feet_per_second(vertical_fps))
}

fn bullet(twist: Twist) -> SpinProperties {
    support::spin_properties(support::printed_mass(), twist)
}

#[test]
fn reproduces_the_crosswind_jump_example() {
    // McCoy p. 269: J_A = −(0.108)(2π/38.96)(2.75/2.63)(14.667/2600)
    // = −0.000103 (12.98), downward for right-hand twist and a wind from
    // the left. The library takes k_x² = I_x/(m d²) from Table 9.2 and the
    // coefficients at Mach 2.33 from the Appendix A tables, which round to
    // the book's 0.108, 2.75 and 2.63. Over 300 ft the jump moves the
    // impact −(12)(300)(0.000103) = −0.37 in.
    let jump = aerodynamic_jump(&bullet(support::twist()), &conditions(14.667, 0.0)).unwrap();
    let tangent = jump.vertical.tan();
    assert!((tangent - -0.000_103).abs() <= 0.5e-6, "J_A = {tangent}");
    assert!(jump.horizontal.radians().abs() < 1e-18);
    let deflection_in = 12.0 * 300.0 * tangent;
    assert!((deflection_in - -0.37).abs() <= 0.005, "{deflection_in} in");
}

#[test]
fn jump_signs_follow_twist_and_wind() {
    // (12.98): J_A ∝ −(2π/n) W_z with n negative for a left-hand twist.
    let right = aerodynamic_jump(&bullet(support::twist()), &conditions(14.667, 0.0)).unwrap();
    let left_twist = aerodynamic_jump(
        &bullet(Twist::left_hand(Length::from_inches(12.0)).unwrap()),
        &conditions(14.667, 0.0),
    )
    .unwrap();
    let wind_from_right =
        aerodynamic_jump(&bullet(support::twist()), &conditions(-14.667, 0.0)).unwrap();
    assert!(right.vertical.radians() < 0.0);
    assert_eq!(left_twist.vertical.radians(), -right.vertical.radians());
    assert_eq!(
        wind_from_right.vertical.radians(),
        -right.vertical.radians()
    );
    // A vertical wind is the same yaw turned 90° in the complex plane:
    // (12.93) J_A = i k_y² (C_Lα/C_Mα) P ξ₀ with ξ₀ = (W_up + i W_z)/V₀
    // ((12.95) generalised; real part up, imaginary part right). An
    // updraft therefore throws a right-hand-twist bullet to the right,
    // by the same amount.
    let updraft = aerodynamic_jump(&bullet(support::twist()), &conditions(0.0, 14.667)).unwrap();
    assert!(updraft.vertical.radians().abs() < 1e-18);
    assert_eq!(updraft.horizontal.radians(), -right.vertical.radians());
}

#[test]
fn twist_changes_the_slant_of_the_impact_line() {
    // McCoy p. 270: the impacts for crosswinds lie on a line slanted 23°
    // to the horizontal for a 12 in twist, about 27° for 10 in and about
    // 20° for 14 in, from |J_A| X against the lag drift Z = 0.87 in at
    // 300 ft (t = 0.1203 s from the book's 6-DOF). The slant scales as
    // atan(|J_A| X / Z) with J_A ∝ 1/twist.
    let z_in = 12.0 * 14.667 * (0.1203 - 300.0 / 2600.0);
    for (inches, slant_book) in [(12.0, 23.0), (10.0, 27.0), (14.0, 20.0)] {
        let jump = aerodynamic_jump(
            &bullet(Twist::right_hand(Length::from_inches(inches)).unwrap()),
            &conditions(14.667, 0.0),
        )
        .unwrap();
        let y_in = 12.0 * 300.0 * jump.vertical.tan().abs();
        let slant = (y_in / z_in).atan().to_degrees();
        assert!((slant - slant_book).abs() <= 0.5, "{inches} in: {slant}°");
    }
}

fn sierra_shot(
    jump: bool,
    wind: Wind,
) -> Shot<openballistics::drag::DragTable, StandardAtmosphere> {
    let mass = Mass::from_grains(168.0);
    let projectile =
        Projectile::from_mass_and_diameter(support::drag_table(), mass, support::diameter(), 1.0)
            .unwrap()
            .with_spin(support::spin_properties(mass, support::twist()));
    Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_gravity(Acceleration::from_feet_per_second_squared(32.174))
    .with_wind(wind)
    .with_aerodynamic_jump(jump)
}

#[test]
fn jump_deflects_the_trajectory() {
    // The jump turns the launch direction by atan(J_A) about the rifle's
    // horizontal axis, so at range X it moves the point of impact by
    // X tan(atan J_A) = J_A X to first order; for this flat shot the
    // second-order change of the gravity drop is below 1e-3 of it.
    let wind = Wind::new(
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(0.0),
        Velocity::from_miles_per_hour(10.0),
    );
    let range = [Length::from_feet(300.0)];
    let with = sierra_shot(true, wind).trajectory(&range).unwrap();
    let without = sierra_shot(false, wind).trajectory(&range).unwrap();
    let mass = Mass::from_grains(168.0);
    let air = openballistics::atmosphere::Atmosphere::air_at(
        &StandardAtmosphere::new(),
        Length::from_meters(0.0),
    )
    .unwrap();
    let v0 = Velocity::from_feet_per_second(2600.0);
    // Muzzle Mach from the airspeed at the muzzle (crosswind included).
    let airspeed = (v0.meters_per_second().powi(2)
        + Velocity::from_miles_per_hour(10.0)
            .meters_per_second()
            .powi(2))
    .sqrt();
    let jump = aerodynamic_jump(
        &support::spin_properties(mass, support::twist()),
        &MuzzleConditions::new(
            v0,
            airspeed / air.speed_of_sound.meters_per_second(),
            air.density,
        )
        .with_crosswind(Velocity::from_miles_per_hour(10.0)),
    )
    .unwrap();
    let expected = Length::from_feet(300.0).meters() * jump.vertical.tan();
    let moved = with[0].height.meters() - without[0].height.meters();
    assert!(
        (moved - expected).abs() <= 1e-3 * expected.abs(),
        "{moved} vs {expected}"
    );
    // About the book's −0.37 in on the 100 yd target.
    assert!((Length::from_meters(moved).inches() - -0.37).abs() <= 0.01);
    // The lag drift is unchanged: the jump does not add to the windage.
    assert!((with[0].windage.meters() - without[0].windage.meters()).abs() < 1e-6);
}

#[test]
fn jump_requires_its_data_and_a_stable_projectile() {
    let wind = Wind::new(
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(4.0),
    );
    let range = [Length::from_meters(100.0)];
    // No spin properties.
    let plain = Shot::new(
        Projectile::from_mass_and_diameter(
            support::drag_table(),
            Mass::from_grains(168.0),
            support::diameter(),
            1.0,
        )
        .unwrap(),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_wind(wind)
    .with_aerodynamic_jump(true);
    assert!(matches!(
        plain.trajectory(&range),
        Err(Error::MissingProjectileData { .. })
    ));
    // Spin properties without the lift and overturning tables.
    let bare = SpinProperties::new(
        Mass::from_grains(168.0),
        support::diameter(),
        support::axial_inertia(),
        support::transverse_inertia(),
        support::twist(),
    )
    .unwrap();
    assert!(matches!(
        aerodynamic_jump(&bare, &conditions(14.667, 0.0)),
        Err(Error::MissingProjectileData { .. })
    ));
    // A 20 in twist leaves the bullet gyroscopically unstable at the
    // muzzle (S_g ∝ 1/twist²: 1.70 × (12/20)² < 1), outside the linear
    // theory.
    let slow = bullet(Twist::right_hand(Length::from_inches(20.0)).unwrap());
    assert!(matches!(
        aerodynamic_jump(&slow, &conditions(14.667, 0.0)),
        Err(Error::GyroscopicallyUnstable { .. })
    ));
    // Switched off, the same shot without spin data runs.
    assert!(sierra_shot(false, wind).trajectory(&range).is_ok());
}

fn crosswind() -> Wind {
    Wind::new(
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(0.0),
        Velocity::from_miles_per_hour(10.0),
    )
}

/// Position (x, y, z) at a range along the line of sight with the jump on
/// minus the same with it off.
fn jump_displacement(
    shot: impl Fn(bool) -> Shot<openballistics::drag::DragTable, StandardAtmosphere>,
    range: Length,
) -> [f64; 3] {
    let on = shot(true).trajectory(&[range]).unwrap();
    let off = shot(false).trajectory(&[range]).unwrap();
    [
        on[0].horizontal_range.meters() - off[0].horizontal_range.meters(),
        on[0].height.meters() - off[0].height.meters(),
        on[0].windage.meters() - off[0].windage.meters(),
    ]
}

#[test]
fn jump_is_independent_of_cant() {
    // The jump depends only on the wind relative to the bore of a
    // symmetric projectile. Canting the rifle by κ splits a horizontal
    // crosswind W into W cos κ along the rifle's right and W sin κ along
    // its top; (12.93) turns these into a deflection
    // −F W (cos κ u_b − sin κ r_b)/V₀ with u_b = cos κ u + sin κ r and
    // r_b = cos κ r − sin κ u, which is −F W u/V₀ for every κ: straight
    // down for a right-hand twist and a wind from the left. With the bore
    // along a level line of sight and no sight offset, the displacement at
    // 300 ft must be the same at 0°, 30° and 90° of cant and purely
    // vertical.
    let range = Length::from_feet(300.0);
    let reference = jump_displacement(|j| sierra_shot(j, crosswind()), range);
    assert!(reference[1] < 0.0);
    for cant in [30.0, 90.0] {
        let d = jump_displacement(
            |j| sierra_shot(j, crosswind()).with_cant(Angle::from_degrees(cant)),
            range,
        );
        for k in 0..3 {
            assert!(
                (d[k] - reference[k]).abs() <= 1e-9 * reference[1].abs(),
                "cant {cant}: component {k}: {} vs {}",
                d[k],
                reference[k]
            );
        }
        assert!(
            d[2].abs() <= 1e-6 * d[1].abs(),
            "cant {cant}: windage {}",
            d[2]
        );
    }
}

#[test]
fn jump_on_an_inclined_line_of_sight_is_normal_to_it() {
    // With the line of sight 30° uphill and the bore along it, the
    // crosswind is along the rifle's right and the jump turns the launch
    // direction about that axis, toward −u = (sin 30°, −cos 30°, 0). At a
    // fixed range along the line of sight the displacement is therefore
    // along u, split as Δx = −Δh sin 30° and Δy = Δh cos 30°, with no
    // horizontal component; Δh ≈ tan(J_v) ρ to first order (the change of
    // the gravity drop is below 1e-3 of it at 300 ft).
    let a: f64 = 30.0_f64.to_radians();
    let range = Length::from_feet(300.0);
    let shot = |j| sierra_shot(j, crosswind()).with_line_of_sight_angle(Angle::from_degrees(30.0));
    let d = jump_displacement(shot, range);
    let dh = d[1] / a.cos();
    assert!((d[0] - -dh * a.sin()).abs() <= 1e-6 * dh.abs(), "{d:?}");
    assert!(d[2].abs() <= 1e-6 * dh.abs(), "{d:?}");
    let level = jump_displacement(|j| sierra_shot(j, crosswind()), range);
    // The jump angle itself is the same (the muzzle air differs only by the
    // muzzle height, which is zero in both), so Δh matches the level shot.
    assert!(
        (dh - level[1]).abs() <= 1e-3 * level[1].abs(),
        "{dh} vs {}",
        level[1]
    );
    let below = shot(true).trajectory(&[range]).unwrap();
    let above = shot(false).trajectory(&[range]).unwrap();
    let dh_los =
        below[0].height_above_line_of_sight.meters() - above[0].height_above_line_of_sight.meters();
    assert!((dh_los - dh).abs() <= 1e-9 * dh.abs());
}
