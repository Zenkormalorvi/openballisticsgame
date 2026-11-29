// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! The conversion of input objects to the core library's types, checked
//! natively: an input read through the binding must give exactly the
//! result of the same shot built with the core API, and malformed input
//! must be rejected.

use openballistics::atmosphere::{Humidity, SiteAtmosphere, SiteConditions};
use openballistics::drag::{DragTable, Interpolation};
use openballistics::trajectory::{BallisticCoefficient, Projectile, Shot, Wind, ZeroOffset};
use openballistics::units::{Angle, ArealDensity, Length, Mass, Pressure, Temperature, Velocity};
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
