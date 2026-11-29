// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Tests of the modified point-mass model of R. L. McCoy, *Modern Exterior
//! Ballistics*, Ch. 9, §9.7: the drift of the book's Example 9.1 (pp.
//! 194–198) and the yaw of repose of its Fig. 9.7 and Table 10.3, the
//! reduction to the point-mass model, the mirror symmetry of the twist
//! direction, the agreement of the three yaw-of-repose formulas, and the
//! accuracy of the default integrator. Expected values come from the book,
//! from exact relations between the models, or from a tight-tolerance
//! reference run, never from the solver's own output at the same settings.

mod support;

use openballistics::Error;
use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::DragTable;
use openballistics::effects::EarthRotation;
use openballistics::stability::{CoefficientTable, SpinProperties, Twist, YawCoefficientTable};
use openballistics::trajectory::{
    AdaptiveTolerances, HeightProfileWind, Integrator, Model, Projectile, Shot, TrajectoryPoint,
    Wind, YawOfRepose, ZeroOffset,
};
use openballistics::units::{Angle, AngularVelocity, Length, Mass, Velocity};

const VARIANTS: [YawOfRepose; 3] = [
    YawOfRepose::LieskeReiter,
    YawOfRepose::Classical,
    YawOfRepose::Bradley,
];

fn tight() -> Integrator {
    Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-13)
            .with_position(Length::from_meters(1e-12))
            .with_velocity(Velocity::from_meters_per_second(1e-12))
            .with_spin(AngularVelocity::from_radians_per_second(1e-12)),
    )
}

fn mass() -> Mass {
    // 168 gr exactly (the printed 0.024008 lb is a rounding slip; the
    // difference changes no printed digit of the example).
    Mass::from_grains(168.0)
}

fn projectile(spin: SpinProperties) -> Projectile<DragTable> {
    Projectile::from_mass_and_diameter(support::drag_table(), mass(), support::diameter(), 1.0)
        .unwrap()
        .with_spin(spin)
}

/// Example 9.1 as the book states it: the .308 in 168 gr bullet of Table
/// 9.2 with the Appendix A coefficients, MV 2600 ft/s, ICAO standard
/// sea-level atmosphere, no wind, no Coriolis, bore elevation 14.95 NATO
/// mils (50.46′), the zero at 1000 yd.
fn example_9_1(twist: Twist, yaw_of_repose: YawOfRepose) -> Shot<DragTable, StandardAtmosphere> {
    Shot::new(
        projectile(support::modified_point_mass_properties(mass(), twist)),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_elevation(Angle::from_nato_mils(14.95))
    .with_model(Model::ModifiedPointMass { yaw_of_repose })
}

fn right_hand(inches: f64) -> Twist {
    Twist::right_hand(Length::from_inches(inches)).unwrap()
}

fn at_yards(shot: &Shot<DragTable, StandardAtmosphere>, yards: &[f64]) -> Vec<TrajectoryPoint> {
    let ranges: Vec<Length> = yards.iter().map(|&y| Length::from_yards(y)).collect();
    shot.trajectory(&ranges).unwrap()
}

#[test]
fn reproduces_the_drift_of_example_9_1() {
    // McCoy p. 198: drift to the right at 1000 yd of 11.1, 9.3 and 8.0 in
    // for 10, 12 and 14 in twists (6-DOF). The book reports its MPM runs as
    // indistinguishable from the 6-DOF at the resolution of Figs. 9.7 and
    // 9.8 (§9.8, p. 216). The tolerance of 0.2 in covers the printed
    // resolution (±0.05 in) and a difference between the two models below
    // that plot resolution; all three yaw-of-repose formulas must meet it.
    //
    // Tighter cross-check: an independent implementation of the classical
    // and Bradley forms (written separately from this library, from the
    // same equations and data, and run outside this repository; fixed-step
    // RK4 at 1e-4 s) gives 11.19, 9.32 and 7.99 in. The classical and
    // Bradley forms here must agree within 0.03 in (its printed rounding
    // and the difference in integration method).
    for (twist, book, independent) in [(10.0, 11.1, 11.19), (12.0, 9.3, 9.32), (14.0, 8.0, 7.99)] {
        for variant in VARIANTS {
            let p = &at_yards(&example_9_1(right_hand(twist), variant), &[1000.0])[0];
            let drift = p.windage.inches();
            assert!(
                (drift - book).abs() <= 0.2,
                "{variant:?}, {twist} in twist: drift {drift} in vs the book's {book} in"
            );
            if variant != YawOfRepose::LieskeReiter {
                assert!(
                    (drift - independent).abs() <= 0.03,
                    "{variant:?}, {twist} in twist: drift {drift} in vs {independent} in"
                );
            }
        }
    }
}

#[test]
fn height_at_1000_yd_matches_a_six_degree_of_freedom_run_without_tip_off() {
    // The book's elevation of 14.95 mil zeroes its 6-DOF run at 1000 yd,
    // which starts with a 25 rad/s tip-off yaw rate (McCoy p. 196); the
    // ensuing coning motion of 1.7–5° adds yaw drag that the MPM, keeping
    // only the yaw of repose, does not have. An independent 6-DOF
    // implementation (written separately from this library from McCoy
    // (9.8), (9.9) and the Appendix A data, run outside this repository)
    // reproduces the zero with the tip-off (+0.055 in) and gives +7.2 in at
    // 1000 yd without it, the case the MPM represents. The point-mass model
    // gives about +7.75 in, so a tolerance of 0.4 in separates the models
    // while allowing for the rounding of the reference (0.05 in) and the
    // remaining yaw of the 6-DOF run.
    let p = &at_yards(
        &example_9_1(right_hand(12.0), YawOfRepose::LieskeReiter),
        &[1000.0],
    )[0];
    let height = p.height.inches();
    assert!((height - 7.2).abs() <= 0.4, "height {height} in vs 7.2 in");
}

#[test]
fn yaw_of_repose_is_to_the_right_and_of_the_books_size() {
    // McCoy p. 196: the yaw of repose of this right-hand spinning bullet
    // is a few hundredths of a degree, to the right and nearly horizontal.
    // Fig. 9.7 gives its horizontal component at 1000 yd as about 0.027°,
    // 0.022° and 0.019° for 10, 12 and 14 in twists; Table 10.3 gives
    // 0.009° at 600 yd for 12 in. These are read from a figure or printed
    // to one significant digit, so the check is loose: ±20 %. "Nearly
    // horizontal" is taken as within 20° of the horizontal.
    for (twist, at_1000, at_600) in [
        (10.0, 0.027, None),
        (12.0, 0.022, Some(0.009)),
        (14.0, 0.019, None),
    ] {
        for variant in VARIANTS {
            let table = at_yards(&example_9_1(right_hand(twist), variant), &[600.0, 1000.0]);
            let p = &table[1];
            let horizontal = p.yaw_of_repose_horizontal.unwrap().degrees();
            let vertical = p.yaw_of_repose_vertical.unwrap().degrees();
            let total = p.yaw_of_repose.unwrap().degrees();
            assert!(
                (horizontal - at_1000).abs() <= 0.2 * at_1000,
                "{variant:?}, {twist} in: β_R {horizontal}° vs about {at_1000}°"
            );
            assert!(vertical.abs() <= horizontal * 20f64.to_radians().tan());
            // The magnitude is the root sum of squares of the components
            // (to second order in these small angles).
            assert!((total - horizontal.hypot(vertical)).abs() <= 1e-6 * total);
            if let Some(book) = at_600 {
                let h600 = table[0].yaw_of_repose_horizontal.unwrap().degrees();
                assert!((h600 - book).abs() <= 0.2 * book, "β_R at 600 yd {h600}°");
            }
        }
    }
}

#[test]
fn yaw_of_repose_matches_an_independent_implementation() {
    // The independent classical and Bradley implementation described in
    // `reproduces_the_drift_of_example_9_1` gives β_R at 1000 yd of
    // 0.0268°, 0.0223° and 0.0191° for 10, 12 and 14 in twists; agreement
    // within 1 % (the rounding of those values is 0.2 %).
    for (twist, independent) in [(10.0, 0.0268), (12.0, 0.0223), (14.0, 0.0191)] {
        for variant in [YawOfRepose::Classical, YawOfRepose::Bradley] {
            let p = &at_yards(&example_9_1(right_hand(twist), variant), &[1000.0])[0];
            let horizontal = p.yaw_of_repose_horizontal.unwrap().degrees();
            assert!(
                (horizontal - independent).abs() <= 0.01 * independent,
                "{variant:?}, {twist} in: β_R {horizontal}° vs {independent}°"
            );
        }
    }
}

fn high_angle(
    elevation: f64,
    twist: f64,
    variant: YawOfRepose,
) -> Result<Vec<TrajectoryPoint>, Error> {
    let wind = HeightProfileWind::new(&[
        (
            Length::from_meters(-50.0),
            Wind::new(
                Velocity::from_meters_per_second(-2.0),
                Velocity::from_meters_per_second(0.3),
                Velocity::from_meters_per_second(3.0),
            ),
        ),
        (
            Length::from_meters(5000.0),
            Wind::new(
                Velocity::from_meters_per_second(1.0),
                Velocity::from_meters_per_second(0.0),
                Velocity::from_meters_per_second(6.0),
            ),
        ),
    ])
    .unwrap();
    example_9_1(right_hand(twist), variant)
        .with_elevation(Angle::from_degrees(elevation))
        .with_wind(wind)
        .with_earth_rotation(
            EarthRotation::new(Angle::from_degrees(45.0), Angle::from_degrees(60.0)).unwrap(),
        )
        .trajectory(&[Length::from_meters(50.0), Length::from_meters(400.0)])
}

#[test]
fn steep_fire_within_the_limits_is_solved() {
    // At 75° with an 8 in twist, in a height-varying wind with the
    // rotation of the earth, the yaw of repose stays small up to 400 m of
    // horizontal range and is solved by every formula.
    for variant in VARIANTS {
        let table = high_angle(75.0, 8.0, variant).unwrap();
        let yaw = table[1].yaw_of_repose.unwrap().degrees();
        assert!(yaw > 0.0 && yaw < 1.0, "{variant:?}: {yaw}°");
    }
}

#[test]
fn model_limits_are_reported_near_the_summit_of_steep_fire() {
    // Near the summit of a very steep trajectory the yaw of repose grows
    // large (McCoy p. 212): at 85° with a 12 in twist the classical and
    // Bradley forms exceed the default 5° limit.
    for variant in [YawOfRepose::Classical, YawOfRepose::Bradley] {
        assert!(matches!(
            high_angle(85.0, 12.0, variant),
            Err(Error::YawOfReposeTooLarge { limit_rad, .. })
                if (limit_rad - 5f64.to_radians()).abs() < 1e-12
        ));
    }
    // At 89° with an 8 in twist, near the summit the Lieske–Reiter balance
    // with the Appendix A Magnus moment (which changes steeply with the
    // yaw) has no self-consistent solution below the limit.
    assert!(matches!(
        high_angle(89.0, 8.0, YawOfRepose::LieskeReiter),
        Err(Error::YawOfReposeNotConverged { .. })
    ));
    // An invalid limit is refused.
    for limit in [0.0, 90.0, f64::NAN] {
        assert!(matches!(
            example_9_1(right_hand(12.0), YawOfRepose::Classical)
                .with_yaw_of_repose_limit(Angle::from_degrees(limit))
                .trajectory(&[Length::from_yards(100.0)]),
            Err(Error::InvalidParameter { parameter, .. }) if parameter == "yaw of repose limit"
        ));
    }
}

#[test]
fn point_mass_model_reports_no_yaw_of_repose() {
    let shot =
        example_9_1(right_hand(12.0), YawOfRepose::LieskeReiter).with_model(Model::PointMass);
    let p = &at_yards(&shot, &[1000.0])[0];
    assert_eq!(p.yaw_of_repose, None);
    assert_eq!(p.yaw_of_repose_vertical, None);
    assert_eq!(p.yaw_of_repose_horizontal, None);
    // No spin drift without the yaw of repose.
    assert_eq!(p.windage.meters(), 0.0);
    assert_eq!(
        Shot::new(
            projectile(support::spin_properties(mass(), right_hand(12.0))),
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2600.0)
        )
        .model(),
        Model::PointMass
    );
}

fn zero_table() -> CoefficientTable {
    CoefficientTable::new(&[(0.0, 0.0), (2.5, 0.0)]).unwrap()
}

#[test]
fn reduces_to_the_point_mass_model_without_lift_and_magnus_force() {
    // With C_Lα = C_Npα = 0 and no yaw drag, the yaw of repose (which is
    // not zero: it follows from the moment balance alone) exerts no force,
    // so (9.59) is the point-mass equation (8.1) with the Coriolis term
    // (McCoy §8.2 and §9.7). Wind varying with height and
    // the rotation of the earth are included.
    let spin = support::spin_properties(mass(), right_hand(12.0))
        .with_lift_force(zero_table())
        .with_magnus_force(zero_table())
        .with_overturning_moment_yaw_term(
            CoefficientTable::new(&support::OVERTURNING_MOMENT_YAW_TERM).unwrap(),
        );
    let wind = HeightProfileWind::new(&[
        (
            Length::from_meters(-50.0),
            Wind::new(
                Velocity::from_meters_per_second(-2.0),
                Velocity::from_meters_per_second(0.3),
                Velocity::from_meters_per_second(3.0),
            ),
        ),
        (
            Length::from_meters(50.0),
            Wind::new(
                Velocity::from_meters_per_second(-1.0),
                Velocity::from_meters_per_second(0.0),
                Velocity::from_meters_per_second(6.0),
            ),
        ),
    ])
    .unwrap();
    let base = Shot::new(
        projectile(spin),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_elevation(Angle::from_nato_mils(14.95))
    .with_wind(wind)
    .with_earth_rotation(
        EarthRotation::new(Angle::from_degrees(45.0), Angle::from_degrees(60.0)).unwrap(),
    )
    .with_integrator(tight());
    let ranges: Vec<Length> = (1..=10)
        .map(|k| Length::from_yards(100.0 * f64::from(k)))
        .collect();
    let point_mass = base.trajectory(&ranges).unwrap();
    for variant in VARIANTS {
        let modified = base
            .clone()
            .with_model(Model::ModifiedPointMass {
                yaw_of_repose: variant,
            })
            .trajectory(&ranges)
            .unwrap();
        for (a, b) in modified.iter().zip(&point_mass) {
            assert!(a.yaw_of_repose.unwrap().radians() > 0.0);
            for (x, y) in [
                (a.time.seconds(), b.time.seconds()),
                (a.height.meters(), b.height.meters()),
                (a.windage.meters(), b.windage.meters()),
                (
                    a.velocity.meters_per_second(),
                    b.velocity.meters_per_second(),
                ),
                (
                    a.spin_rate.unwrap().radians_per_second(),
                    b.spin_rate.unwrap().radians_per_second(),
                ),
            ] {
                assert!(
                    (x - y).abs() <= 1e-12 * y.abs().max(1e-3),
                    "{variant:?}: {x} vs point mass {y}"
                );
            }
        }
    }
}

#[test]
fn left_hand_twist_mirrors_the_drift() {
    // With no wind and no Coriolis the problem is symmetric under the
    // reflection z → −z combined with p → −p: drift and the horizontal
    // yaw of repose change sign, everything else is unchanged.
    for variant in VARIANTS {
        let rh = at_yards(
            &example_9_1(right_hand(12.0), variant),
            &[300.0, 600.0, 1000.0],
        );
        let lh = at_yards(
            &example_9_1(
                Twist::left_hand(Length::from_inches(12.0)).unwrap(),
                variant,
            ),
            &[300.0, 600.0, 1000.0],
        );
        for (r, l) in rh.iter().zip(&lh) {
            assert!(r.windage.meters() > 0.0);
            assert!((r.windage.meters() + l.windage.meters()).abs() <= 1e-12 * r.windage.meters());
            assert!(
                (r.height.meters() - l.height.meters()).abs() <= 1e-12 * r.height.meters().abs()
            );
            let (hr, hl) = (
                r.yaw_of_repose_horizontal.unwrap().radians(),
                l.yaw_of_repose_horizontal.unwrap().radians(),
            );
            assert!((hr + hl).abs() <= 1e-12 * hr);
            let (vr, vl) = (
                r.yaw_of_repose_vertical.unwrap().radians(),
                l.yaw_of_repose_vertical.unwrap().radians(),
            );
            assert!((vr - vl).abs() <= 1e-12 * hr);
        }
    }
}

#[test]
fn yaw_of_repose_formulas_agree_in_flat_fire() {
    // McCoy p. 214: for flat fire, where h_L and h_M are small, (9.56),
    // (9.57) and (9.61) are essentially equivalent. They differ in this
    // example by the Magnus moment, which only (9.56) includes and which
    // turns the yaw of repose by about (pd/v)(C_Mpα/C_Mα) out of the
    // horizontal but changes the drift little because it is large only at
    // low speed; drifts are required to agree within 1 %.
    for twist in [10.0, 12.0, 14.0] {
        let drifts: Vec<f64> = VARIANTS
            .iter()
            .map(|&v| {
                at_yards(&example_9_1(right_hand(twist), v), &[1000.0])[0]
                    .windage
                    .meters()
            })
            .collect();
        for d in &drifts[1..] {
            assert!(((d - drifts[0]) / drifts[0]).abs() <= 0.01, "{drifts:?}");
        }
    }
}

#[test]
fn bradley_form_equals_the_iterated_forms_where_it_is_exact() {
    // (9.61) is the closed-form solution of the balance without the Magnus
    // moment: substituting dV/dt from (9.59) into (9.57) and solving the
    // resulting linear equation for α_R gives it term by term. So with C_Mpα = 0 and a non-zero Magnus force it gives the
    // same trajectory as (9.56), and with C_Npα = 0 as well (the Appendix A
    // data) the same as (9.57); only the iteration's convergence (1e-15)
    // and the integrator's response to it separate them.
    let no_magnus_moment = support::modified_point_mass_properties(mass(), right_hand(12.0))
        .with_yaw_dependent_magnus_moment(
            YawCoefficientTable::new(&[
                (
                    0.0,
                    [
                        (Angle::from_degrees(0.0), 0.0),
                        (Angle::from_degrees(20.0), 0.0),
                    ],
                ),
                (
                    2.5,
                    [
                        (Angle::from_degrees(0.0), 0.0),
                        (Angle::from_degrees(20.0), 0.0),
                    ],
                ),
            ])
            .unwrap(),
        )
        .with_magnus_force(CoefficientTable::new(&[(0.0, 0.5), (2.5, 0.3)]).unwrap());
    let shot = |spin: SpinProperties, variant| {
        Shot::new(
            projectile(spin),
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2600.0),
        )
        .with_elevation(Angle::from_nato_mils(14.95))
        .with_model(Model::ModifiedPointMass {
            yaw_of_repose: variant,
        })
        .with_integrator(tight())
    };
    let ranges = [Length::from_yards(500.0), Length::from_yards(1000.0)];
    let compare = |a: &[TrajectoryPoint], b: &[TrajectoryPoint]| {
        for (x, y) in a.iter().zip(b) {
            let (wx, wy) = (x.windage.meters(), y.windage.meters());
            assert!((wx - wy).abs() <= 1e-9 * wy.abs(), "{wx} vs {wy}");
            let (hx, hy) = (x.height.meters(), y.height.meters());
            assert!((hx - hy).abs() <= 1e-9 * hy.abs().max(0.01));
        }
    };
    let lr = shot(no_magnus_moment.clone(), YawOfRepose::LieskeReiter)
        .trajectory(&ranges)
        .unwrap();
    let br = shot(no_magnus_moment, YawOfRepose::Bradley)
        .trajectory(&ranges)
        .unwrap();
    compare(&lr, &br);
    let appendix = support::modified_point_mass_properties(mass(), right_hand(12.0));
    let cl = shot(appendix.clone(), YawOfRepose::Classical)
        .trajectory(&ranges)
        .unwrap();
    let br = shot(appendix, YawOfRepose::Bradley)
        .trajectory(&ranges)
        .unwrap();
    compare(&cl, &br);
}

#[test]
fn default_integrator_resolves_the_drift() {
    // The default tolerances must leave the integration error of the drift
    // at most 1 % of the effect of a 0.01 % change of C_Lα, measured against
    // a tight-tolerance reference. Measured lift coefficients are uncertain
    // by about 1 %, so this is 100 times stricter than the requirement that
    // integration error stay two orders of magnitude below the effect of
    // realistic input uncertainty.
    let shot = example_9_1(right_hand(12.0), YawOfRepose::LieskeReiter);
    let yards = [200.0, 500.0, 800.0, 1000.0];
    let default = at_yards(&shot, &yards);
    let reference = at_yards(&shot.clone().with_integrator(tight()), &yards);
    let lift: Vec<(f64, f64)> = support::LIFT_FORCE
        .iter()
        .map(|&(m, c)| (m, c * 1.0001))
        .collect();
    let perturbed = Shot::new(
        projectile(
            support::modified_point_mass_properties(mass(), right_hand(12.0)).with_lift_force(
                CoefficientTable::with_interpolation(
                    &lift,
                    openballistics::drag::Interpolation::Linear,
                )
                .unwrap(),
            ),
        ),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_elevation(Angle::from_nato_mils(14.95))
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    })
    .with_integrator(tight());
    let perturbed = at_yards(&perturbed, &yards);
    for ((d, r), q) in default.iter().zip(&reference).zip(&perturbed) {
        let error = (d.windage.meters() - r.windage.meters()).abs();
        let effect = (q.windage.meters() - r.windage.meters()).abs();
        assert!(effect > 0.0);
        assert!(
            error <= 1e-2 * effect,
            "drift error {error} m vs effect {effect} m"
        );
        let yaw_error =
            (d.yaw_of_repose.unwrap().radians() - r.yaw_of_repose.unwrap().radians()).abs();
        assert!(yaw_error <= 1e-8 * r.yaw_of_repose.unwrap().radians());
    }
}

#[test]
fn zeroing_uses_the_model() {
    // Zeroing at 1000 yd with the modified point-mass model must cancel
    // the spin drift with the windage angle, to within 0.01 mrad, with the
    // default integrator.
    let shot = example_9_1(right_hand(12.0), YawOfRepose::LieskeReiter);
    let distance = Length::from_yards(1000.0);
    let zero = shot.zero(distance, ZeroOffset::default()).unwrap();
    assert!(zero.windage.radians() < 0.0);
    let p = &shot
        .clone()
        .with_elevation(zero.elevation)
        .with_windage(zero.windage)
        .trajectory(&[distance])
        .unwrap()[0];
    let miss = p
        .windage
        .meters()
        .hypot(p.height_above_line_of_sight.meters());
    assert!(miss / distance.meters() <= 1e-5, "miss {miss} m");
}

#[test]
fn missing_projectile_data_is_reported() {
    let model = Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    };
    let bare = Shot::new(
        Projectile::from_mass_and_diameter(support::drag_table(), mass(), support::diameter(), 1.0)
            .unwrap(),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_model(model);
    assert!(matches!(
        bare.trajectory(&[Length::from_yards(100.0)]),
        Err(Error::MissingProjectileData { data }) if data.contains("spin properties")
    ));
    // The zero-yaw data of Ch. 10 lack the Magnus force coefficient.
    let no_force = Shot::new(
        projectile(support::spin_properties(mass(), right_hand(12.0))),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_model(model);
    assert!(matches!(
        no_force.trajectory(&[Length::from_yards(100.0)]),
        Err(Error::MissingProjectileData { data }) if data.contains("Magnus force")
    ));
    // The classical form does not need it.
    assert!(
        no_force
            .with_model(Model::ModifiedPointMass {
                yaw_of_repose: YawOfRepose::Classical
            })
            .trajectory(&[Length::from_yards(100.0)])
            .is_ok()
    );
}

#[test]
fn gyroscopically_unstable_projectile_is_refused() {
    // A 20 in twist gives S_g ≈ 0.6 at the muzzle (S_g ∝ p², and 1.70 for
    // 12 in, McCoy p. 196): the yaw of repose does not exist.
    let shot = example_9_1(right_hand(20.0), YawOfRepose::LieskeReiter);
    assert!(matches!(
        shot.trajectory(&[Length::from_yards(100.0)]),
        Err(Error::GyroscopicallyUnstable { .. })
    ));
}

#[test]
fn yaw_dependent_table_interpolates_linearly_in_the_square_of_the_angle() {
    let deg = Angle::from_degrees;
    let table = YawCoefficientTable::new(&[
        (0.0, [(deg(0.0), -2.6), (deg(29.2f64.sqrt()), 0.06)]),
        (1.0, [(deg(0.0), -1.0), (deg(2.0), 0.0)]),
    ])
    .unwrap();
    // Table points are reproduced.
    assert_eq!(table.coefficient(0.0, deg(0.0)).unwrap(), -2.6);
    assert!((table.coefficient(0.0, deg(29.2f64.sqrt())).unwrap() - 0.06).abs() < 1e-15);
    // Linear in α_t²: at α_t² = 29.2/4 deg² a quarter of the way.
    let quarter = table.coefficient(0.0, deg((29.2f64 / 4.0).sqrt())).unwrap();
    assert!((quarter - (-2.6 + 0.25 * 2.66)).abs() < 1e-14);
    // Linear in Mach between rows at a common angle (1°: a quarter of
    // row 1's α_t² range).
    let mid = table.coefficient(0.5, deg(1.0)).unwrap();
    let row0 = -2.6 + 2.66 / 29.2;
    let row1 = -1.0 + 0.25;
    assert!((mid - 0.5 * (row0 + row1)).abs() < 1e-14);
    // The sign of the angle does not matter.
    assert_eq!(table.coefficient(0.5, deg(-1.0)).unwrap(), mid);
    // Never extrapolated.
    assert!(matches!(
        table.coefficient(1.5, deg(0.0)),
        Err(Error::MachOutOfRange { .. })
    ));
    assert!(matches!(
        table.coefficient(0.5, deg(3.0)),
        Err(Error::YawOutOfRange { .. })
    ));
    // Validation.
    for (rows, why) in [
        (
            vec![(0.0, vec![(deg(0.0), 1.0), (deg(1.0), 1.0)])],
            "two Mach rows",
        ),
        (
            vec![
                (0.0, vec![(deg(1.0), 1.0), (deg(2.0), 1.0)]),
                (1.0, vec![(deg(0.0), 1.0), (deg(1.0), 1.0)]),
            ],
            "start at a total angle of attack of zero",
        ),
        (
            vec![
                (1.0, vec![(deg(0.0), 1.0), (deg(1.0), 1.0)]),
                (0.5, vec![(deg(0.0), 1.0), (deg(1.0), 1.0)]),
            ],
            "strictly increasing",
        ),
        (
            vec![
                (0.0, vec![(deg(0.0), 1.0)]),
                (1.0, vec![(deg(0.0), 1.0), (deg(1.0), 1.0)]),
            ],
            "at least two angle points",
        ),
        (
            vec![
                (0.0, vec![(deg(0.0), 1.0), (deg(1.0), f64::NAN)]),
                (1.0, vec![(deg(0.0), 1.0), (deg(1.0), 1.0)]),
            ],
            "finite",
        ),
    ] {
        assert!(
            matches!(YawCoefficientTable::new(&rows), Err(Error::InvalidCoefficientTable { reason, .. }) if reason.contains(why)),
            "{why}"
        );
    }
}
