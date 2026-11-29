// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Deserialization must apply the same validation as the constructors.

#![cfg(feature = "serde")]
#![allow(clippy::unwrap_used)]

use openballistics::atmosphere::{ArmyStandardMetro, UniformAtmosphere};
use openballistics::drag::{ConstantDrag, DragTable};
use openballistics::trajectory::{BallisticCoefficient, HeightProfileWind, RangeSegmentedWind};

#[test]
fn rejects_invalid_ballistic_coefficients() {
    for json in [
        r#"{"bands":[]}"#,
        r#"{"bands":[[0.0,-100.0]]}"#,
        r#"{"bands":[[10.0,100.0]]}"#,
        r#"{"bands":[[0.0,100.0],[300.0,120.0],[200.0,110.0]]}"#,
    ] {
        assert!(
            serde_json::from_str::<BallisticCoefficient>(json).is_err(),
            "{json}"
        );
    }
    let ok: BallisticCoefficient =
        serde_json::from_str(r#"{"bands":[[0.0,100.0],[300.0,120.0]]}"#).unwrap();
    let round_trip: BallisticCoefficient =
        serde_json::from_str(&serde_json::to_string(&ok).unwrap()).unwrap();
    assert_eq!(ok, round_trip);
}

#[test]
fn rejects_invalid_drag_models() {
    assert!(serde_json::from_str::<ConstantDrag>(r#"{"drag_coefficient":-0.1}"#).is_err());
    assert!(
        serde_json::from_str::<DragTable>(
            r#"{"points":[[1.0,0.2],[0.5,0.3]],"interpolation":"Linear"}"#
        )
        .is_err()
    );
}

#[test]
fn rejects_invalid_atmospheres() {
    assert!(
        serde_json::from_str::<UniformAtmosphere>(
            r#"{"density":-1.0,"speed_of_sound":340.0,"temperature":288.15}"#
        )
        .is_err()
    );
    assert!(
        serde_json::from_str::<ArmyStandardMetro>(
            r#"{"site_altitude":0.0,"temperature":288.15,"pressure":-5.0}"#
        )
        .is_err()
    );
    let metro = ArmyStandardMetro::standard();
    let round_trip: ArmyStandardMetro =
        serde_json::from_str(&serde_json::to_string(&metro).unwrap()).unwrap();
    assert!(
        (round_trip.site_density().kilograms_per_cubic_meter()
            - metro.site_density().kilograms_per_cubic_meter())
        .abs()
            < 1e-12
    );
}

#[test]
fn rejects_invalid_wind_profiles() {
    let w = r#"{"downrange":1.0,"vertical":0.0,"crossrange":2.0}"#;
    let segments_bad = [
        r#"{"points":[]}"#.to_string(),
        format!(r#"{{"points":[[5.0,{w}]]}}"#),
        format!(r#"{{"points":[[0.0,{w}],[0.0,{w}]]}}"#),
    ];
    for json in &segments_bad {
        assert!(
            serde_json::from_str::<RangeSegmentedWind>(json).is_err(),
            "{json}"
        );
    }
    let profile_bad = [
        format!(r#"{{"points":[[0.0,{w}]]}}"#),
        format!(r#"{{"points":[[1.0,{w}],[0.0,{w}]]}}"#),
    ];
    for json in &profile_bad {
        assert!(
            serde_json::from_str::<HeightProfileWind>(json).is_err(),
            "{json}"
        );
    }
    let ok: RangeSegmentedWind =
        serde_json::from_str(&format!(r#"{{"points":[[0.0,{w}],[100.0,{w}]]}}"#)).unwrap();
    let round_trip: RangeSegmentedWind =
        serde_json::from_str(&serde_json::to_string(&ok).unwrap()).unwrap();
    assert_eq!(ok, round_trip);
    let ok: HeightProfileWind =
        serde_json::from_str(&format!(r#"{{"points":[[-1.0,{w}],[10.0,{w}]]}}"#)).unwrap();
    let round_trip: HeightProfileWind =
        serde_json::from_str(&serde_json::to_string(&ok).unwrap()).unwrap();
    assert_eq!(ok, round_trip);
}

#[test]
fn rejects_invalid_normal_gravity() {
    use openballistics::gravity::NormalGravity;
    for json in [
        r#"{"latitude":1.6,"ellipsoidal_height":0.0,"azimuth":0.0}"#,
        r#"{"latitude":0.5,"ellipsoidal_height":100001.0,"azimuth":0.0}"#,
        r#"{"latitude":0.5,"ellipsoidal_height":-1001.0,"azimuth":0.0}"#,
    ] {
        assert!(
            serde_json::from_str::<NormalGravity>(json).is_err(),
            "{json}"
        );
    }
    let ok: NormalGravity =
        serde_json::from_str(r#"{"latitude":0.5,"ellipsoidal_height":350.0,"azimuth":2.0}"#)
            .unwrap();
    let round_trip: NormalGravity =
        serde_json::from_str(&serde_json::to_string(&ok).unwrap()).unwrap();
    assert_eq!(ok, round_trip);
}

#[test]
fn projectile_geometry_round_trips_and_is_validated() {
    use openballistics::estimation::{BoundaryLayer, ProjectileGeometry};
    use openballistics::units::Length;

    let plain = ProjectileGeometry::new(
        Length::from_millimeters(7.82),
        4.0,
        2.0,
        0.8,
        BoundaryLayer::LaminarTurbulent,
    )
    .unwrap();
    let full = plain
        .with_boattail(0.6, 0.8)
        .unwrap()
        .with_meplat_diameter(0.1)
        .unwrap()
        .with_band_diameter(1.01)
        .unwrap();
    for geometry in [plain, full] {
        let json = serde_json::to_string(&geometry).unwrap();
        let back: ProjectileGeometry = serde_json::from_str(&json).unwrap();
        assert_eq!(back, geometry);
    }
    let json = serde_json::to_string(&full).unwrap();
    for (from, to) in [
        ("\"nose_length\":2.0", "\"nose_length\":0.0"),
        ("\"boattail_length\":0.6", "\"boattail_length\":0.0"),
        ("\"meplat_diameter\":0.1", "\"meplat_diameter\":1.0"),
        ("\"band_diameter\":1.01", "\"band_diameter\":0.5"),
        ("\"headshape\":0.8", "\"headshape\":1.5"),
    ] {
        assert!(json.contains(from), "{json}");
        let bad = json.replace(from, to);
        assert!(
            serde_json::from_str::<ProjectileGeometry>(&bad).is_err(),
            "{bad}"
        );
    }
}
