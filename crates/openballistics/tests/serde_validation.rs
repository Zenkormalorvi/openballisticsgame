// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Deserialization must apply the same validation as the constructors.

#![cfg(feature = "serde")]
#![allow(clippy::unwrap_used)]

use openballistics::atmosphere::{ArmyStandardMetro, UniformAtmosphere};
use openballistics::drag::{ConstantDrag, DragTable};
use openballistics::trajectory::BallisticCoefficient;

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
