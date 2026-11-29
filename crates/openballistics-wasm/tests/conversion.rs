// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! The conversion of input objects to the core library's types, checked
//! natively: an input read through the binding must give exactly the
//! result of the same shot built with the core API, and malformed input
//! must be rejected.

use openballistics::atmosphere::{Humidity, SiteAtmosphere, SiteConditions, StandardAtmosphere};
use openballistics::drag::{DragTable, Interpolation};
use openballistics::effects::EarthRotation;
use openballistics::stability::{CoefficientTable, SpinProperties, Twist, YawCoefficientTable};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Model, Projectile, Shot, SixDofLaunch,
    Wind, YawOfRepose, ZeroOffset,
};
use openballistics::units::{
    Angle, AngularVelocity, ArealDensity, Length, Mass, MomentOfInertia, Pressure, Temperature,
    Velocity,
};
use openballistics_wasm::api;
use openballistics_wasm::error::{BindingError, ErrorObject};
use openballistics_wasm::input::{ShotInput, ZeroOffsetInput};
use openballistics_wasm::value::Value;
use serde::Deserialize;

/// Reads JSON the way the binding reads a JavaScript object: into a
/// [`Value`] tree first, then into the typed input.
fn read<T: for<'de> Deserialize<'de>>(json: &str) -> Result<T, String> {
    let tree: Value = serde_json::from_str(json).map_err(|e| e.to_string())?;
    T::deserialize(tree).map_err(|e| e.to_string())
}

const SHOT: &str = r#"{
    "projectile": {
        "drag": { "kind": "table", "points": [[0, 0.2], [1, 0.4], [3, 0.3]], "interpolation": "linear" },
        "ballisticCoefficient": { "value": 210.5 },
        "mass": 0.01
    },
    "atmosphere": {
        "kind": "site", "altitude": 800, "pressure": 92000, "temperature": 290,
        "relativeHumidity": 0.4
    },
    "muzzleVelocity": 850,
    "elevation": 0.003,
    "sightHeight": 0.05,
    "muzzleAltitude": 800,
    "cant": 0.01,
    "wind": { "kind": "clock", "speed": 4, "hours": 2.5 }
}"#;

fn core_shot() -> Shot<DragTable, SiteAtmosphere> {
    let drag =
        DragTable::with_interpolation(&[(0.0, 0.2), (1.0, 0.4), (3.0, 0.3)], Interpolation::Linear)
            .unwrap();
    let bc =
        BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(210.5)).unwrap();
    let projectile = Projectile::new(drag, bc)
        .with_mass(Mass::from_kilograms(0.01))
        .unwrap();
    let site = SiteAtmosphere::new(SiteConditions::new(
        Length::from_meters(800.0),
        Pressure::from_pascals(92_000.0),
        Temperature::from_kelvin(290.0),
        Humidity::Relative(0.4),
    ))
    .unwrap();
    Shot::new(projectile, site, Velocity::from_meters_per_second(850.0))
        .with_elevation(Angle::from_radians(0.003))
        .with_sight_height(Length::from_meters(0.05))
        .with_muzzle_altitude(Length::from_meters(800.0))
        .with_cant(Angle::from_radians(0.01))
        .with_wind(Wind::from_clock(Velocity::from_meters_per_second(4.0), 2.5))
}

#[test]
fn trajectory_equals_the_core_result() {
    let input: ShotInput = read(SHOT).unwrap();
    let ranges = [0.0, 100.0, 300.0, 600.0];
    let bound = api::trajectory(&input, &ranges).unwrap();
    let ranges: Vec<Length> = ranges.iter().map(|&r| Length::from_meters(r)).collect();
    let core = core_shot().trajectory(&ranges).unwrap();
    assert_eq!(bound.len(), core.len());
    for (b, c) in bound.iter().zip(&core) {
        assert_eq!(b.range.to_bits(), c.range.meters().to_bits());
        assert_eq!(b.time.to_bits(), c.time.seconds().to_bits());
        assert_eq!(
            b.height_above_line_of_sight.to_bits(),
            c.height_above_line_of_sight.meters().to_bits()
        );
        assert_eq!(b.windage.to_bits(), c.windage.meters().to_bits());
        assert_eq!(
            b.velocity.to_bits(),
            c.velocity.meters_per_second().to_bits()
        );
        assert_eq!(
            b.energy.map(f64::to_bits),
            c.energy.map(|e| e.joules().to_bits())
        );
    }
}

#[test]
fn zero_equals_the_core_result() {
    let input: ShotInput = read(SHOT).unwrap();
    let offset: ZeroOffsetInput = read(r#"{ "height": 0.02 }"#).unwrap();
    let bound = api::zero(&input, 200.0, offset).unwrap();
    let core = core_shot()
        .zero(
            Length::from_meters(200.0),
            ZeroOffset::new(Length::from_meters(0.02), Length::from_meters(0.0)),
        )
        .unwrap();
    assert_eq!(
        bound.elevation.to_bits(),
        core.elevation.radians().to_bits()
    );
    assert_eq!(bound.windage.to_bits(), core.windage.radians().to_bits());
}

#[test]
fn unknown_fields_are_rejected() {
    let misspelled = SHOT.replace("\"sightHeight\"", "\"sightHieght\"");
    let error = read::<ShotInput>(&misspelled).unwrap_err();
    assert!(error.contains("unknown field `sightHieght`"), "{error}");
    let nested = SHOT.replace("\"hours\": 2.5", "\"hours\": 2.5, \"gust\": 1");
    assert!(read::<ShotInput>(&nested).is_err());
    let standard = SHOT.replace(
        r#""kind": "site", "altitude": 800, "pressure": 92000, "temperature": 290,
        "relativeHumidity": 0.4"#,
        r#""kind": "standard", "altitude": 800"#,
    );
    assert!(read::<ShotInput>(&standard).is_err());
}

#[test]
fn inconsistent_fields_are_invalid_input() {
    let both = SHOT.replace(
        "\"relativeHumidity\": 0.4",
        "\"relativeHumidity\": 0.4, \"dewPoint\": 280",
    );
    let input: ShotInput = read(&both).unwrap();
    let error = api::trajectory(&input, &[100.0]).unwrap_err();
    assert!(matches!(error, BindingError::InvalidInput(_)));
    assert_eq!(ErrorObject::from(&error).kind, "InvalidInput");
}

#[test]
fn core_errors_keep_their_kind_and_fields() {
    let slow = SHOT.replace("\"muzzleVelocity\": 850", "\"muzzleVelocity\": -1");
    let input: ShotInput = read(&slow).unwrap();
    let error = api::trajectory(&input, &[100.0]).unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "InvalidParameter");
    assert_eq!(object.parameter, Some("muzzle velocity"));
    assert_eq!(object.value, Some(-1.0));
    assert_eq!(object.message, error.to_string());
}

#[test]
fn wind_boundary_sliding_keeps_its_fields() {
    // Practically unreachable through the bound wind models: it needs the
    // projectile to reach a discontinuity (a range-segment start, at least
    // 1e-9 m from the muzzle) at a horizontal speed that the wind beyond
    // stops within about 1e-13 m, so the mapping is checked on a
    // constructed error.
    let error = BindingError::Core(openballistics::Error::WindBoundarySliding {
        horizontal_range_m: 12.5,
        time_s: 0.25,
    });
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "WindBoundarySliding");
    assert_eq!(object.horizontal_range, Some(12.5));
    assert_eq!(object.time, Some(0.25));
    assert_eq!(object.message, error.to_string());
}

const SPIN_SHOT: &str = r#"{
    "projectile": {
        "drag": { "kind": "table", "points": [[0, 0.14], [1, 0.43], [2.5, 0.32]] },
        "mass": 0.0109,
        "diameter": 0.0078232,
        "formFactor": 1.0,
        "spin": {
            "mass": 0.0109,
            "diameter": 0.0078232,
            "axialMomentOfInertia": 7.2e-8,
            "transverseMomentOfInertia": 5.4e-7,
            "twist": { "length": 0.3048, "direction": "right" },
            "spinDamping": { "points": [[0, -0.015], [2.5, -0.007]] },
            "overturningMoment": { "points": [[0, 3.0], [2.5, 2.6]], "interpolation": "linear" },
            "liftForce": { "points": [[0, 1.7], [2.5, 2.8]] },
            "pitchDamping": { "points": [[0, 1.2], [1.2, -3.6], [2.5, -8.2]] },
            "magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] }
        }
    },
    "atmosphere": { "kind": "standard" },
    "muzzleVelocity": 800,
    "elevation": 0.002,
    "wind": { "kind": "constant", "crossrange": 4, "vertical": 0.5 },
    "earthRotation": { "latitude": 0.8, "azimuth": 1.2 },
    "aerodynamicJump": true,
    "integrator": { "kind": "adaptive", "spinTolerance": 1e-8 }
}"#;

fn core_spin_shot() -> Shot<DragTable, StandardAtmosphere> {
    core_spin_shot_with(|spin| spin, Model::PointMass)
}

fn core_spin_shot_with(
    extra: impl Fn(SpinProperties) -> SpinProperties,
    model: Model,
) -> Shot<DragTable, StandardAtmosphere> {
    let drag = DragTable::new(&[(0.0, 0.14), (1.0, 0.43), (2.5, 0.32)]).unwrap();
    let d = Length::from_meters(0.007_823_2);
    let m = Mass::from_kilograms(0.0109);
    let spin = SpinProperties::new(
        m,
        d,
        MomentOfInertia::from_kilogram_square_meters(7.2e-8),
        MomentOfInertia::from_kilogram_square_meters(5.4e-7),
        Twist::right_hand(Length::from_meters(0.3048)).unwrap(),
    )
    .unwrap()
    .with_spin_damping(CoefficientTable::new(&[(0.0, -0.015), (2.5, -0.007)]).unwrap())
    .with_overturning_moment(
        CoefficientTable::with_interpolation(&[(0.0, 3.0), (2.5, 2.6)], Interpolation::Linear)
            .unwrap(),
    )
    .with_lift_force(CoefficientTable::new(&[(0.0, 1.7), (2.5, 2.8)]).unwrap())
    .with_pitch_damping(CoefficientTable::new(&[(0.0, 1.2), (1.2, -3.6), (2.5, -8.2)]).unwrap())
    .with_magnus_moment(CoefficientTable::new(&[(0.0, -2.6), (2.5, -0.3)]).unwrap());
    let spin = extra(spin);
    let projectile = Projectile::from_mass_and_diameter(drag, m, d, 1.0)
        .unwrap()
        .with_spin(spin);
    Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(800.0),
    )
    .with_elevation(Angle::from_radians(0.002))
    .with_wind(Wind::new(
        Velocity::from_meters_per_second(0.0),
        Velocity::from_meters_per_second(0.5),
        Velocity::from_meters_per_second(4.0),
    ))
    .with_earth_rotation(
        EarthRotation::new(Angle::from_radians(0.8), Angle::from_radians(1.2)).unwrap(),
    )
    .with_aerodynamic_jump(true)
    // The input gives only the spin tolerance; the others keep the
    // documented defaults.
    .with_integrator(Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-10)
            .with_position(Length::from_meters(1e-9))
            .with_velocity(Velocity::from_meters_per_second(1e-9))
            .with_spin(AngularVelocity::from_radians_per_second(1e-8)),
    ))
    .with_model(model)
}

#[test]
fn spin_shot_equals_the_core_result() {
    let input: ShotInput = read(SPIN_SHOT).unwrap();
    let ranges = [0.0, 200.0, 600.0];
    let bound = api::trajectory(&input, &ranges).unwrap();
    let ranges: Vec<Length> = ranges.iter().map(|&r| Length::from_meters(r)).collect();
    let core = core_spin_shot().trajectory(&ranges).unwrap();
    assert_eq!(bound.len(), core.len());
    for (b, c) in bound.iter().zip(&core) {
        assert_eq!(b.time.to_bits(), c.time.seconds().to_bits());
        assert_eq!(b.height.to_bits(), c.height.meters().to_bits());
        assert_eq!(b.windage.to_bits(), c.windage.meters().to_bits());
        assert_eq!(
            b.spin_rate.map(f64::to_bits),
            c.spin_rate.map(|w| w.radians_per_second().to_bits())
        );
        assert_eq!(
            b.gyroscopic_stability.map(f64::to_bits),
            c.gyroscopic_stability.map(f64::to_bits)
        );
        assert_eq!(
            b.dynamic_stability.map(f64::to_bits),
            c.dynamic_stability.map(f64::to_bits)
        );
        assert!(b.spin_rate.is_some() && b.dynamic_stability.is_some());
    }
}

#[test]
fn spin_errors_keep_their_kind_and_fields() {
    let no_lift = SPIN_SHOT.replace(r#""liftForce": { "points": [[0, 1.7], [2.5, 2.8]] },"#, "");
    let input: ShotInput = read(&no_lift).unwrap();
    let error = api::trajectory(&input, &[100.0]).unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "MissingProjectileData");
    assert!(object.data.is_some());
    let bad_table = SPIN_SHOT.replace("[[0, -0.015], [2.5, -0.007]]", "[[0, -0.015]]");
    let input: ShotInput = read(&bad_table).unwrap();
    let object = ErrorObject::from(&api::trajectory(&input, &[100.0]).unwrap_err());
    assert_eq!(object.kind, "InvalidCoefficientTable");
    assert_eq!(object.row, Some(0));
    let slow = SPIN_SHOT.replace("\"length\": 0.3048", "\"length\": 1.5");
    let input: ShotInput = read(&slow).unwrap();
    let object = ErrorObject::from(&api::trajectory(&input, &[100.0]).unwrap_err());
    assert_eq!(object.kind, "GyroscopicallyUnstable");
    assert!(object.stability_factor.unwrap() < 1.0);
    let typo = SPIN_SHOT.replace("\"direction\": \"right\"", "\"direction\": \"clockwise\"");
    assert!(read::<ShotInput>(&typo).is_err());
}

#[test]
fn modified_point_mass_shot_equals_the_core_result() {
    let extra = r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] },
            "magnusForce": { "points": [[0, 0.4], [2.5, 0.2]], "interpolation": "linear" },
            "yawDrag": { "points": [[0, 2.9], [2.5, 4.4]] },
            "overturningMomentYawTerm": { "points": [[0, -4.3], [2.5, -4.4]] },
            "yawDependentMagnusMoment": { "rows": [
                { "mach": 0, "points": [[0, -2.6], [0.1, 0.06]] },
                { "mach": 2.5, "points": [[0, -0.33], [0.05, 0.1]] }
            ] }"#;
    let core_extra = |spin: SpinProperties| {
        spin.with_magnus_force(
            CoefficientTable::with_interpolation(&[(0.0, 0.4), (2.5, 0.2)], Interpolation::Linear)
                .unwrap(),
        )
        .with_yaw_drag(CoefficientTable::new(&[(0.0, 2.9), (2.5, 4.4)]).unwrap())
        .with_overturning_moment_yaw_term(
            CoefficientTable::new(&[(0.0, -4.3), (2.5, -4.4)]).unwrap(),
        )
        .with_yaw_dependent_magnus_moment(
            YawCoefficientTable::new(&[
                (
                    0.0,
                    [
                        (Angle::from_radians(0.0), -2.6),
                        (Angle::from_radians(0.1), 0.06),
                    ],
                ),
                (
                    2.5,
                    [
                        (Angle::from_radians(0.0), -0.33),
                        (Angle::from_radians(0.05), 0.1),
                    ],
                ),
            ])
            .unwrap(),
        )
    };
    let ranges = [0.0, 200.0, 600.0];
    let core_ranges: Vec<Length> = ranges.iter().map(|&r| Length::from_meters(r)).collect();
    for (name, variant) in [
        (None, YawOfRepose::LieskeReiter),
        (Some("lieskeReiter"), YawOfRepose::LieskeReiter),
        (Some("classical"), YawOfRepose::Classical),
        (Some("bradley"), YawOfRepose::Bradley),
    ] {
        let model = match name {
            None => r#""model": { "kind": "modifiedPointMass" },"#.to_string(),
            Some(n) => {
                format!(r#""model": {{ "kind": "modifiedPointMass", "yawOfRepose": "{n}" }},"#)
            }
        };
        let json = SPIN_SHOT
            .replace(
                r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] }"#,
                extra,
            )
            .replace(
                r#""aerodynamicJump": true,"#,
                &format!("{model} \"aerodynamicJump\": true,"),
            );
        let input: ShotInput = read(&json).unwrap();
        let bound = api::trajectory(&input, &ranges).unwrap();
        let core = core_spin_shot_with(
            core_extra,
            Model::ModifiedPointMass {
                yaw_of_repose: variant,
            },
        )
        .trajectory(&core_ranges)
        .unwrap();
        for (b, c) in bound.iter().zip(&core) {
            assert_eq!(b.windage.to_bits(), c.windage.meters().to_bits());
            assert_eq!(b.height.to_bits(), c.height.meters().to_bits());
            assert_eq!(
                b.yaw_of_repose.map(f64::to_bits),
                c.yaw_of_repose.map(|a| a.radians().to_bits())
            );
            assert_eq!(
                b.yaw_of_repose_vertical.map(f64::to_bits),
                c.yaw_of_repose_vertical.map(|a| a.radians().to_bits())
            );
            assert_eq!(
                b.yaw_of_repose_horizontal.map(f64::to_bits),
                c.yaw_of_repose_horizontal.map(|a| a.radians().to_bits())
            );
            assert!(b.yaw_of_repose.is_some());
        }
    }
    // The point-mass model can be named explicitly.
    let json = SPIN_SHOT.replace(
        r#""aerodynamicJump": true,"#,
        r#""model": { "kind": "pointMass" }, "aerodynamicJump": true,"#,
    );
    let bound = api::trajectory(&read(&json).unwrap(), &ranges).unwrap();
    assert!(bound.iter().all(|p| p.yaw_of_repose.is_none()));
    // A missing table is reported by name, an unknown formula rejected.
    let json = SPIN_SHOT.replace(
        r#""aerodynamicJump": true,"#,
        r#""model": { "kind": "modifiedPointMass" }, "aerodynamicJump": true,"#,
    );
    let object = ErrorObject::from(&api::trajectory(&read(&json).unwrap(), &ranges).unwrap_err());
    assert_eq!(object.kind, "MissingProjectileData");
    assert!(object.data.unwrap().contains("Magnus force"));
    // The yaw-of-repose limit is passed through.
    let json = SPIN_SHOT
        .replace(
            r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] }"#,
            extra,
        )
        .replace(
            r#""aerodynamicJump": true,"#,
            r#""model": { "kind": "classical" }, "aerodynamicJump": true,"#,
        );
    assert!(read::<ShotInput>(&json).is_err());
    let json = SPIN_SHOT
        .replace(r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] }"#, extra)
        .replace(
            r#""aerodynamicJump": true,"#,
            r#""model": { "kind": "modifiedPointMass" }, "yawOfReposeLimit": 1e-9, "aerodynamicJump": true,"#,
        );
    let object = ErrorObject::from(&api::trajectory(&read(&json).unwrap(), &ranges).unwrap_err());
    assert_eq!(object.kind, "YawOfReposeTooLarge");
    assert!((object.max.unwrap() - 1e-9).abs() < 1e-20);
    let json = SPIN_SHOT.replace(
        r#""aerodynamicJump": true,"#,
        r#""model": { "kind": "modifiedPointMass", "yawOfRepose": "empirical" }, "aerodynamicJump": true,"#,
    );
    assert!(read::<ShotInput>(&json).is_err());
}

#[test]
fn six_degree_of_freedom_shot_equals_the_core_result() {
    let extra = r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] },
            "magnusForce": { "points": [[0, 0.3], [2.5, 0.1]] },
            "pitchDampingForce": { "points": [[0, 0.2], [2.5, -0.4]] },
            "yawDrag": { "points": [[0, 2.9], [2.5, 4.4]] },
            "overturningMomentYawTerm": { "points": [[0, -4.3], [2.5, -4.4]] }"#;
    let json = SPIN_SHOT
        .replace(
            r#""magnusMoment": { "points": [[0, -2.6], [2.5, -0.3]] }"#,
            extra,
        )
        .replace(
            r#""aerodynamicJump": true,"#,
            r#""model": { "kind": "sixDegreesOfFreedom", "pitch": 0.001, "yaw": -0.002,
                "angularVelocityAboutY": 12.0, "angularVelocityAboutZ": -3.0 },"#,
        )
        .replace(
            r#""spinTolerance": 1e-8"#,
            r#""spinTolerance": 1e-8, "axisTolerance": 1e-9, "angularMomentumTolerance": 1e-8"#,
        );
    let input: ShotInput = read(&json).unwrap();
    let ranges = [100.0, 200.0];
    let bound = api::trajectory(&input, &ranges).unwrap();
    let launch = SixDofLaunch::default()
        .with_pitch(Angle::from_radians(0.001))
        .with_yaw(Angle::from_radians(-0.002))
        .with_angular_velocity_about_y(AngularVelocity::from_radians_per_second(12.0))
        .with_angular_velocity_about_z(AngularVelocity::from_radians_per_second(-3.0));
    let core = core_spin_shot_with(
        |spin| {
            spin.with_magnus_force(CoefficientTable::new(&[(0.0, 0.3), (2.5, 0.1)]).unwrap())
                .with_pitch_damping_force(
                    CoefficientTable::new(&[(0.0, 0.2), (2.5, -0.4)]).unwrap(),
                )
                .with_yaw_drag(CoefficientTable::new(&[(0.0, 2.9), (2.5, 4.4)]).unwrap())
                .with_overturning_moment_yaw_term(
                    CoefficientTable::new(&[(0.0, -4.3), (2.5, -4.4)]).unwrap(),
                )
        },
        Model::SixDegreesOfFreedom(launch),
    )
    .with_aerodynamic_jump(false)
    .with_integrator(Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_spin(AngularVelocity::from_radians_per_second(1e-8))
            .with_axis(1e-9)
            .with_angular_momentum(AngularVelocity::from_radians_per_second(1e-8)),
    ))
    .trajectory(&ranges.map(Length::from_meters))
    .unwrap();
    for (b, c) in bound.iter().zip(&core) {
        assert_eq!(b.windage.to_bits(), c.windage.meters().to_bits());
        assert_eq!(
            b.angle_of_attack.map(f64::to_bits),
            c.angle_of_attack.map(|a| a.radians().to_bits())
        );
        assert_eq!(
            b.angle_of_attack_vertical.map(f64::to_bits),
            c.angle_of_attack_vertical.map(|a| a.radians().to_bits())
        );
        assert_eq!(
            b.angle_of_attack_horizontal.map(f64::to_bits),
            c.angle_of_attack_horizontal.map(|a| a.radians().to_bits())
        );
        assert_eq!(b.axis, c.axis);
        assert_eq!(
            b.angular_velocity,
            c.angular_velocity
                .map(|w| w.map(|x| x.radians_per_second()))
        );
        assert_eq!(b.axis_length_error, c.axis_length_error);
        assert!(b.angle_of_attack.is_some());
    }
    // A missing table is reported by name.
    let json = SPIN_SHOT.replace(
        r#""aerodynamicJump": true,"#,
        r#""model": { "kind": "sixDegreesOfFreedom" },"#,
    );
    let error = api::trajectory(&read(&json).unwrap(), &ranges).unwrap_err();
    assert!(
        format!("{error:?}").contains("MissingProjectileData"),
        "{error:?}"
    );
}

#[test]
fn truing_equals_the_core_result() {
    use openballistics::truing::{Configuration, Observation, Truing};
    use openballistics_wasm::analysis::{self, ConfigurationInput, TruingInput};
    // Observations from the same shot fired 10 m/s slower.
    let m = Length::from_meters;
    let slower = Shot::new(
        core_shot().projectile().clone(),
        core_shot_atmosphere(),
        Velocity::from_meters_per_second(840.0),
    )
    .with_elevation(Angle::from_radians(0.003))
    .with_sight_height(m(0.05))
    .with_muzzle_altitude(m(800.0))
    .with_cant(Angle::from_radians(0.01))
    .with_wind(Wind::from_clock(Velocity::from_meters_per_second(4.0), 2.5));
    let p = slower.trajectory(&[m(100.0), m(200.0), m(300.0)]).unwrap();
    let (h1, h3, w3) = (
        p[0].height_above_line_of_sight.meters(),
        p[2].height_above_line_of_sight.meters(),
        p[2].windage.meters(),
    );
    let (v2, t3) = (p[1].velocity.meters_per_second(), p[2].time.seconds());
    let configuration: ConfigurationInput = read(&format!(
        r#"{{ "shot": {SHOT}, "observations": [
            {{ "distance": 100, "kind": "height", "value": {h1}, "uncertainty": 0.005 }},
            {{ "distance": 300, "kind": "height", "value": {h3}, "uncertainty": 0.005 }},
            {{ "distance": 300, "kind": "windage", "value": {w3}, "uncertainty": 0.005 }},
            {{ "distance": 200, "kind": "velocity", "value": {v2}, "uncertainty": 1 }},
            {{ "distance": 300, "kind": "timeOfFlight", "value": {t3}, "uncertainty": 0.001 }}
        ] }}"#
    ))
    .unwrap();
    let settings: TruingInput =
        read(r#"{ "muzzleVelocity": true, "ballisticCoefficientScale": true }"#).unwrap();
    // The values as parsed (JSON parsing may differ from the literals in
    // the last place; JavaScript passes numbers exactly).
    let parsed: Vec<f64> = configuration.observations.iter().map(|o| o.value).collect();
    let (h1, h3, w3, v2, t3) = (parsed[0], parsed[1], parsed[2], parsed[3], parsed[4]);
    let got = analysis::fit_truing(&[configuration], &settings).unwrap();
    let mps = Velocity::from_meters_per_second;
    let observations = [
        Observation::height(m(100.0), m(h1), m(0.005)),
        Observation::height(m(300.0), m(h3), m(0.005)),
        Observation::windage(m(300.0), m(w3), m(0.005)),
        Observation::velocity(m(200.0), mps(v2), mps(1.0)),
        Observation::time_of_flight(
            m(300.0),
            openballistics::units::Time::from_seconds(t3),
            openballistics::units::Time::from_seconds(0.001),
        ),
    ];
    let shot = core_shot();
    let expected = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&[Configuration::new(&shot, &observations)])
        .unwrap();
    assert_eq!(got.estimates.len(), 2);
    let v = expected.muzzle_velocity().unwrap();
    let k = expected.ballistic_coefficient_scale().unwrap();
    assert_eq!(got.estimates[0].value, v.value.meters_per_second());
    assert_eq!(
        got.estimates[0].standard_error,
        v.standard_error.meters_per_second()
    );
    assert_eq!(got.estimates[1].value, k.value);
    assert_eq!(got.estimates[1].standard_error, k.standard_error);
    assert_eq!(got.chi_squared, expected.chi_squared);
    // The slower shot is recovered.
    assert!((got.estimates[0].value - 840.0).abs() < 1e-5);
}

fn core_shot_atmosphere() -> SiteAtmosphere {
    SiteAtmosphere::new(SiteConditions::new(
        Length::from_meters(800.0),
        Pressure::from_pascals(92_000.0),
        Temperature::from_kelvin(290.0),
        Humidity::Relative(0.4),
    ))
    .unwrap()
}

#[test]
fn analysis_inputs_are_checked() {
    use openballistics_wasm::analysis::{self, AnalysisInput, TruingInput};
    assert!(read::<TruingInput>(r#"{ "muzzleVelocity": true, "knots": [1, 2] }"#).is_err());
    assert!(
        read::<AnalysisInput>(&format!(
            r#"{{ "shot": {SHOT}, "target": {{ "distance": 100, "shape": {{ "kind": "circle", "radius": 1 }} }},
                 "inputs": {{ "muzzleVelocity": {{ "kind": "normal", "mean": 850, "sd": 1 }} }} }}"#
        ))
        .is_err()
    );
    let input: AnalysisInput = read(&format!(
        r#"{{ "shot": {SHOT}, "target": {{ "distance": 100, "shape": {{ "kind": "circle", "radius": 1 }} }},
             "inputs": {{ "muzzleVelocity": {{ "kind": "normal", "mean": 850, "standardDeviation": 1 }} }} }}"#
    ))
    .unwrap();
    for seed in [-1.0, 0.5, 1e16, f64::NAN] {
        assert!(matches!(
            analysis::monte_carlo(&input, 4.0, seed, &[]),
            Err(BindingError::InvalidInput(_))
        ));
    }
    let a = analysis::monte_carlo(&input, 4.0, 7.0, &[0.5]).unwrap();
    let b = analysis::monte_carlo(&input, 4.0, 7.0, &[0.5]).unwrap();
    assert_eq!(a, b);
    let error = analysis::monte_carlo(&input, 1.0, 7.0, &[]).unwrap_err();
    assert_eq!(ErrorObject::from(&error).kind, "InvalidParameter");
}

#[test]
fn drag_estimate_equals_the_core_result() {
    use openballistics::estimation::{BoundaryLayer, ProjectileGeometry, estimate_drag};
    use openballistics_wasm::input::ProjectileGeometryInput;

    let input: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.155, "totalLength": 5.65, "noseLength": 3.01,
             "headshape": 0.5, "boundaryLayer": "turbulentTurbulent",
             "boattailLength": 0.58, "baseDiameter": 0.848, "meplatDiameter": 0.09,
             "bandDiameter": 1.02 }"#,
    )
    .unwrap();
    let mach = [0.7, 1.0, 2.5];
    let output = api::estimate_drag(&input, &mach).unwrap();
    let core = ProjectileGeometry::new(
        Length::from_meters(0.155),
        5.65,
        3.01,
        0.5,
        BoundaryLayer::TurbulentTurbulent,
    )
    .unwrap()
    .with_boattail(0.58, 0.848)
    .unwrap()
    .with_meplat_diameter(0.09)
    .unwrap()
    .with_band_diameter(1.02)
    .unwrap();
    let expected = estimate_drag(&core, &mach).unwrap();
    for (o, c) in output.components.iter().zip(expected.components()) {
        assert_eq!(o.total.to_bits(), c.total.to_bits());
        assert_eq!(o.head.to_bits(), c.head.to_bits());
        assert_eq!(
            o.base_pressure_ratio.to_bits(),
            c.base_pressure_ratio.to_bits()
        );
    }
    assert!(output.warnings.is_empty());

    // Half a boattail is invalid input; the unverified band keeps its kind.
    let half: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.155, "totalLength": 5.65, "noseLength": 3.01,
             "headshape": 0.5, "boundaryLayer": "laminarTurbulent", "boattailLength": 0.58 }"#,
    )
    .unwrap();
    assert!(matches!(
        api::estimate_drag(&half, &[2.0]),
        Err(BindingError::InvalidInput(_))
    ));
    let error = api::estimate_drag(&input, &[1.01]).unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "DragEstimateMachUnverified");
    assert_eq!(object.mach, Some(1.01));
    assert_eq!(object.min, Some(1.0));
}

#[test]
fn estimated_drag_table_guards_the_unverified_band() {
    use openballistics_wasm::input::{EstimatedDragTableOptions, ProjectileGeometryInput};

    let geometry: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.00569, "totalLength": 5.48, "noseLength": 3.0,
             "headshape": 0.5, "boundaryLayer": "laminarTurbulent",
             "boattailLength": 1.0, "baseDiameter": 0.754 }"#,
    )
    .unwrap();
    let band = api::unverified_mach_band(&geometry).unwrap();
    assert_eq!(band[0], 1.0);
    let spanning = [0.9, 1.0, 1.1, 2.0];
    let error =
        api::estimated_drag_table(&geometry, &spanning, EstimatedDragTableOptions::default())
            .unwrap_err();
    let object = ErrorObject::from(&error);
    assert_eq!(object.kind, "DragTableSpansUnverifiedBand");
    assert_eq!(object.max, Some(band[1]));
    let options: EstimatedDragTableOptions =
        read(r#"{ "interpolation": "linear", "interpolateUnverifiedBand": true }"#).unwrap();
    let table = api::estimated_drag_table(&geometry, &spanning, options).unwrap();
    assert_eq!(table.kind, "table");
    assert_eq!(table.interpolation, "linear");
    assert_eq!(table.points.len(), 4);
    let one_side =
        api::estimated_drag_table(&geometry, &[1.1, 2.0], EstimatedDragTableOptions::default())
            .unwrap();
    assert_eq!(one_side.interpolation, "monotoneCubic");

    // A zero-length boattail with a cylinder base means no boattail, as in
    // the core and its serde form.
    let none: ProjectileGeometryInput = read(
        r#"{ "referenceDiameter": 0.00569, "totalLength": 5.48, "noseLength": 3.0,
             "headshape": 0.5, "boundaryLayer": "laminarTurbulent",
             "boattailLength": 0, "baseDiameter": 1 }"#,
    )
    .unwrap();
    assert!(api::estimate_drag(&none, &[2.0]).is_ok());
}
