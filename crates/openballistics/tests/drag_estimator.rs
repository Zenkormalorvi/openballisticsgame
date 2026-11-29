// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! The drag estimator against the three sample outputs published in
//! R. L. McCoy, *"MC DRAG" – A Computer Program for Estimating the Drag
//! Coefficients of Projectiles*, BRL Technical Report ARBRL-TR-02293
//! (1981): Fig. 26 (5.56 mm BRL-1), Fig. 27 (55 mm Minuteman model) and
//! Fig. 28 (155 mm M549). Inputs are the report's input echo above each
//! table (and, for BRL-1's diameter, the text on p. 27).
//!
//! The expected values are the printed tables, columns M, CD0, CDH, CDSF,
//! CDBND, CDBT, CDB, PB/P1. Every column is printed with three decimals
//! (FORMAT F7.3), so each estimate must lie within half a unit in the third
//! decimal, 0.0005, of the printed value.

use openballistics::Error;
use openballistics::drag::{DragModel, Interpolation};
use openballistics::estimation::{
    BoundaryLayer, DragComponents, DragEstimateWarning, ProjectileGeometry, REPORT_MACH_NUMBERS,
    estimate_drag,
};
use openballistics::units::Length;

/// Half a unit in the third printed decimal, plus a margin for the binary
/// representation of the printed decimals.
const PRINTED_TOLERANCE: f64 = 0.0005 + 1e-12;

const COLUMNS: [&str; 7] = ["CD0", "CDH", "CDSF", "CDBND", "CDBT", "CDB", "PB/P1"];

/// ARBRL-TR-02293, Fig. 26 (p. 57).
const BRL_1_PRINTED: [[f64; 8]; 24] = [
    [0.5, 0.112, 0.0, 0.069, 0.0, 0.0, 0.043, 0.987],
    [0.6, 0.111, 0.0, 0.065, 0.0, 0.0, 0.046, 0.98],
    [0.7, 0.111, 0.0, 0.062, 0.0, 0.0, 0.049, 0.97],
    [0.8, 0.112, 0.0, 0.059, 0.0, 0.0, 0.053, 0.958],
    [0.85, 0.113, 0.0, 0.058, 0.0, 0.0, 0.055, 0.951],
    [0.9, 0.118, 0.0, 0.057, 0.0, 0.004, 0.056, 0.944],
    [0.925, 0.135, 0.013, 0.057, 0.0, 0.008, 0.057, 0.94],
    [0.95, 0.158, 0.027, 0.056, 0.0, 0.016, 0.058, 0.935],
    [0.975, 0.198, 0.039, 0.056, 0.0, 0.044, 0.059, 0.931],
    [1.0, 0.281, 0.051, 0.055, 0.0, 0.09, 0.084, 0.896],
    [1.1, 0.313, 0.119, 0.053, 0.0, 0.056, 0.084, 0.875],
    [1.2, 0.316, 0.106, 0.052, 0.0, 0.075, 0.083, 0.853],
    [1.3, 0.308, 0.099, 0.05, 0.0, 0.077, 0.082, 0.829],
    [1.4, 0.297, 0.093, 0.049, 0.0, 0.074, 0.081, 0.804],
    [1.5, 0.286, 0.09, 0.047, 0.0, 0.07, 0.08, 0.779],
    [1.6, 0.276, 0.086, 0.046, 0.0, 0.066, 0.078, 0.754],
    [1.7, 0.267, 0.084, 0.045, 0.0, 0.062, 0.077, 0.728],
    [1.8, 0.258, 0.081, 0.044, 0.0, 0.058, 0.075, 0.702],
    [2.0, 0.242, 0.078, 0.042, 0.0, 0.052, 0.071, 0.652],
    [2.2, 0.228, 0.075, 0.04, 0.0, 0.047, 0.066, 0.604],
    [2.5, 0.209, 0.071, 0.037, 0.0, 0.041, 0.06, 0.538],
    [3.0, 0.183, 0.066, 0.033, 0.0, 0.034, 0.05, 0.449],
    [3.5, 0.162, 0.063, 0.03, 0.0, 0.028, 0.041, 0.383],
    [4.0, 0.145, 0.06, 0.028, 0.0, 0.023, 0.034, 0.334],
];

/// ARBRL-TR-02293, Fig. 27 (p. 58).
const MINUTEMAN_PRINTED: [[f64; 8]; 24] = [
    [0.5, 1.058, 0.0, 0.043, 0.0, 0.0, 1.014, 0.933],
    [0.6, 1.059, 0.0, 0.042, 0.0, 0.0, 1.017, 0.904],
    [0.7, 1.059, 0.0, 0.04, 0.0, 0.0, 1.019, 0.869],
    [0.8, 1.057, 0.0, 0.039, 0.0, 0.0, 1.018, 0.828],
    [0.85, 1.106, 0.05, 0.039, 0.0, 0.0, 1.017, 0.806],
    [0.9, 1.207, 0.132, 0.038, 0.0, 0.021, 1.016, 0.783],
    [0.925, 1.262, 0.171, 0.038, 0.0, 0.04, 1.014, 0.771],
    [0.95, 1.344, 0.207, 0.037, 0.0, 0.087, 1.013, 0.759],
    [0.975, 1.523, 0.241, 0.037, 0.0, 0.234, 1.011, 0.747],
    [1.0, 1.885, 0.272, 0.037, 0.0, 0.476, 1.1, 0.71],
    [1.1, 1.948, 0.543, 0.036, 0.0, 0.296, 1.073, 0.658],
    [1.2, 2.565, 0.551, 0.035, 0.0, 0.936, 1.043, 0.604],
    [1.3, 2.291, 0.544, 0.034, 0.0, 0.702, 1.011, 0.55],
    [1.4, 2.131, 0.523, 0.033, 0.0, 0.596, 0.978, 0.495],
    [1.5, 2.016, 0.505, 0.032, 0.0, 0.535, 0.944, 0.441],
    [1.6, 1.925, 0.49, 0.032, 0.0, 0.495, 0.909, 0.387],
    [1.7, 1.846, 0.477, 0.031, 0.0, 0.466, 0.873, 0.335],
    [1.8, 1.776, 0.466, 0.03, 0.0, 0.443, 0.837, 0.285],
    [2.0, 1.652, 0.448, 0.029, 0.0, 0.41, 0.766, 0.193],
    [2.2, 1.544, 0.433, 0.028, 0.0, 0.386, 0.698, 0.11],
    [2.5, 1.404, 0.415, 0.026, 0.0, 0.36, 0.604, 0.006],
    [3.0, 1.217, 0.392, 0.023, 0.0, 0.33, 0.472, -0.12],
    [3.5, 1.075, 0.374, 0.021, 0.0, 0.308, 0.372, -0.201],
    [4.0, 0.967, 0.36, 0.02, 0.0, 0.291, 0.297, -0.253],
];

/// ARBRL-TR-02293, Fig. 28 (p. 59).
const M549_PRINTED: [[f64; 8]; 24] = [
    [0.5, 0.129, 0.0, 0.052, 0.0, 0.0, 0.077, 0.981],
    [0.6, 0.131, 0.0, 0.05, 0.0, 0.0, 0.08, 0.972],
    [0.7, 0.133, 0.0, 0.049, 0.0, 0.0, 0.084, 0.96],
    [0.8, 0.137, 0.0, 0.047, 0.001, 0.0, 0.088, 0.945],
    [0.85, 0.139, 0.0, 0.047, 0.003, 0.0, 0.09, 0.937],
    [0.9, 0.147, 0.0, 0.046, 0.005, 0.004, 0.092, 0.927],
    [0.925, 0.162, 0.009, 0.046, 0.008, 0.007, 0.093, 0.922],
    [0.95, 0.187, 0.022, 0.045, 0.01, 0.015, 0.094, 0.917],
    [0.975, 0.225, 0.034, 0.045, 0.01, 0.041, 0.095, 0.912],
    [1.0, 0.309, 0.045, 0.045, 0.01, 0.084, 0.126, 0.877],
    [1.1, 0.336, 0.107, 0.044, 0.009, 0.052, 0.125, 0.853],
    [1.2, 0.327, 0.097, 0.042, 0.008, 0.056, 0.123, 0.827],
    [1.3, 0.319, 0.092, 0.041, 0.008, 0.057, 0.121, 0.801],
    [1.4, 0.309, 0.088, 0.04, 0.007, 0.054, 0.119, 0.773],
    [1.5, 0.298, 0.085, 0.039, 0.007, 0.05, 0.117, 0.745],
    [1.6, 0.288, 0.083, 0.039, 0.006, 0.047, 0.114, 0.716],
    [1.7, 0.279, 0.08, 0.038, 0.006, 0.043, 0.111, 0.688],
    [1.8, 0.27, 0.079, 0.037, 0.006, 0.041, 0.108, 0.659],
    [2.0, 0.254, 0.075, 0.035, 0.006, 0.036, 0.102, 0.605],
    [2.2, 0.239, 0.073, 0.034, 0.005, 0.032, 0.095, 0.553],
    [2.5, 0.22, 0.07, 0.032, 0.005, 0.028, 0.085, 0.484],
    [3.0, 0.192, 0.066, 0.029, 0.005, 0.023, 0.07, 0.39],
    [3.5, 0.169, 0.063, 0.026, 0.005, 0.019, 0.057, 0.322],
    [4.0, 0.152, 0.061, 0.024, 0.005, 0.016, 0.047, 0.272],
];
fn values(c: &DragComponents) -> [f64; 7] {
    [
        c.total,
        c.head,
        c.skin_friction,
        c.rotating_band,
        c.boattail,
        c.base,
        c.base_pressure_ratio,
    ]
}

/// Checks every printed column at every printed Mach number not in
/// `skip`, and returns the largest deviation per column.
fn check(geometry: &ProjectileGeometry, printed: &[[f64; 8]; 24], skip: &[f64]) -> [f64; 7] {
    let rows: Vec<&[f64; 8]> = printed
        .iter()
        .filter(|row| !skip.contains(&row[0]))
        .collect();
    let mach: Vec<f64> = rows.iter().map(|row| row[0]).collect();
    let estimate = estimate_drag(geometry, &mach).unwrap();
    let mut worst = [0.0_f64; 7];
    for (c, row) in estimate.components().iter().zip(&rows) {
        assert_eq!(c.mach.to_bits(), row[0].to_bits());
        for (j, value) in values(c).iter().enumerate() {
            let deviation = (value - row[j + 1]).abs();
            assert!(
                deviation <= PRINTED_TOLERANCE,
                "{} at M {}: estimated {value}, printed {}",
                COLUMNS[j],
                row[0],
                row[j + 1]
            );
            worst[j] = worst[j].max(deviation);
        }
    }
    println!("largest deviation per column {COLUMNS:?}: {worst:?}");
    worst
}

fn brl_1(diameter_mm: f64) -> ProjectileGeometry {
    ProjectileGeometry::new(
        Length::from_millimeters(diameter_mm),
        5.48,
        3.0,
        0.5,
        BoundaryLayer::LaminarTurbulent,
    )
    .unwrap()
    .with_boattail(1.0, 0.754)
    .unwrap()
}

fn minuteman() -> ProjectileGeometry {
    ProjectileGeometry::new(
        Length::from_millimeters(55.6),
        3.25,
        0.967,
        0.0,
        BoundaryLayer::TurbulentTurbulent,
    )
    .unwrap()
    .with_boattail(1.18, 1.63)
    .unwrap()
    .with_meplat_diameter(0.2)
    .unwrap()
}

fn m549() -> ProjectileGeometry {
    ProjectileGeometry::new(
        Length::from_millimeters(155.0),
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
    .unwrap()
}

#[test]
fn report_mach_numbers_are_the_printed_ones() {
    for (m, row) in REPORT_MACH_NUMBERS.iter().zip(&BRL_1_PRINTED) {
        assert_eq!(m.to_bits(), row[0].to_bits());
    }
}

#[test]
fn reproduces_brl_1() {
    // The report's text gives 5.69 mm (p. 27); the input echo prints 5.7
    // (format F6.1). Only the Reynolds number depends on it, and both
    // reproduce the printed table.
    check(&brl_1(5.69), &BRL_1_PRINTED, &[]);
    check(&brl_1(5.7), &BRL_1_PRINTED, &[]);
    assert!(
        estimate_drag(&brl_1(5.69), &REPORT_MACH_NUMBERS)
            .unwrap()
            .warnings()
            .is_empty()
    );
}

#[test]
fn reproduces_minuteman_outside_the_unverified_band() {
    let geometry = minuteman();
    // Mach 1.1 and 1.2 lie in the band where the head drag is not
    // estimated.
    check(&geometry, &MINUTEMAN_PRINTED, &[1.1, 1.2]);
    for mach in [1.1, 1.2] {
        assert!(matches!(
            estimate_drag(&geometry, &[mach]),
            Err(Error::DragEstimateMachUnverified { .. })
        ));
    }
    // The report prints the nose warning for this case (p. 58).
    let estimate = estimate_drag(&geometry, &[2.0]).unwrap();
    assert_eq!(
        estimate.warnings(),
        &[DragEstimateWarning::NoseTooShortOrBlunt]
    );
}

#[test]
fn reproduces_m549() {
    check(&m549(), &M549_PRINTED, &[]);
    assert!(
        estimate_drag(&m549(), &REPORT_MACH_NUMBERS)
            .unwrap()
            .warnings()
            .is_empty()
    );
}

#[test]
fn unverified_band_follows_the_thickness_ratio() {
    // τ = (1 − 0.2)/0.967 for the Minuteman nose.
    let tau: f64 = 0.8 / 0.967;
    let (low, high) = minuteman().unverified_mach_band();
    assert_eq!(low.to_bits(), 1.0_f64.to_bits());
    assert!((high - (1.0 + 0.37 * tau.powf(1.85))).abs() < 1e-15);
    // Mach 1 itself and the upper end are estimated.
    assert!(estimate_drag(&minuteman(), &[1.0, high]).is_ok());
    assert!(estimate_drag(&minuteman(), &[1.0 + 1e-9]).is_err());
}

#[test]
fn total_is_the_sum_of_the_components() {
    let mach: Vec<f64> = (0..=450).map(|i| 0.5 + 0.01 * f64::from(i)).collect();
    for geometry in [brl_1(5.69), m549(), minuteman()] {
        let (low, high) = geometry.unverified_mach_band();
        let mach: Vec<f64> = mach
            .iter()
            .copied()
            .filter(|&m| !(m > low && m < high))
            .collect();
        for c in estimate_drag(&geometry, &mach).unwrap().components() {
            let sum = c.head + c.skin_friction + c.rotating_band + c.boattail + c.base;
            assert_eq!(c.total.to_bits(), sum.to_bits(), "at M {}", c.mach);
        }
    }
}

#[test]
fn cone_without_meplat_boattail_or_band() {
    // A pure cone (report p. 26): no meplat, boattail or band drag, and
    // no head drag below the critical Mach number of Eq. 8,
    // M_c = (1 + .552 τ^0.8)^(-1/2).
    let cone = ProjectileGeometry::new(
        Length::from_millimeters(20.0),
        3.0,
        3.0,
        0.0,
        BoundaryLayer::TurbulentTurbulent,
    )
    .unwrap();
    let tau: f64 = 1.0 / 3.0;
    let critical = (1.0 + 0.552 * tau.powf(0.8)).powf(-0.5);
    let estimate = estimate_drag(&cone, &[0.5, critical - 1e-9, 0.99, 2.0]).unwrap();
    for c in estimate.components() {
        assert_eq!(c.rotating_band.to_bits(), 0.0_f64.to_bits());
        assert_eq!(c.boattail.to_bits(), 0.0_f64.to_bits());
    }
    assert_eq!(estimate.components()[1].head.to_bits(), 0.0_f64.to_bits());
    // Above M_c, Eq. 8 with γ = 1.4 (and no meplat term).
    let m2: f64 = 0.99 * 0.99;
    let eq8 = 0.368 * tau.powf(1.8) + 1.6 * tau * (m2 - 1.0) / (2.4 * m2);
    assert!((estimate.components()[2].head - eq8).abs() < 1e-15);
    // Supersonic, Eq. 2 with R_T/R = 0: C_DH (M²−1) = (C1 − C2 τ²)
    // [τ √(M²−1)]^(C3 + C4 τ).
    let beta: f64 = 3.0_f64.sqrt();
    let eq2 = (0.7156 - 0.0796 * tau * tau) * (tau * beta).powf(1.587 + 0.1122 * tau) / 3.0;
    assert!((estimate.components()[3].head - eq2).abs() < 1e-15);
}

#[test]
fn rejects_geometry_outside_the_valid_ranges() {
    let new = |d_mm: f64, lt: f64, ln: f64, rtr: f64| {
        ProjectileGeometry::new(
            Length::from_millimeters(d_mm),
            lt,
            ln,
            rtr,
            BoundaryLayer::TurbulentTurbulent,
        )
    };
    let invalid =
        |r: Result<ProjectileGeometry, Error>| matches!(r, Err(Error::InvalidParameter { .. }));
    assert!(new(4.0, 4.0, 2.0, 0.5).is_ok());
    assert!(new(400.0, 4.0, 2.0, 0.5).is_ok());
    assert!(invalid(new(3.99, 4.0, 2.0, 0.5)));
    assert!(invalid(new(400.01, 4.0, 2.0, 0.5)));
    assert!(invalid(new(f64::NAN, 4.0, 2.0, 0.5)));
    assert!(invalid(new(10.0, 4.0, 0.0, 0.5)));
    assert!(invalid(new(10.0, 1.9, 2.0, 0.5)));
    assert!(invalid(new(10.0, 4.0, 2.0, -0.1)));
    assert!(invalid(new(10.0, 4.0, 2.0, 1.1)));
    assert!(invalid(new(10.0, f64::INFINITY, 2.0, 0.5)));
    let body = new(10.0, 4.0, 2.0, 0.5).unwrap();
    assert!(body.with_boattail(2.0, 0.7).is_ok());
    assert!(invalid(body.with_boattail(2.01, 0.7)));
    assert!(invalid(body.with_boattail(0.0, 0.7)));
    assert!(body.with_boattail(0.0, 1.0).is_ok());
    assert!(invalid(body.with_boattail(1.0, 0.0)));
    assert!(invalid(body.with_meplat_diameter(1.0)));
    assert!(invalid(body.with_meplat_diameter(-0.01)));
    assert!(invalid(body.with_band_diameter(0.99)));
    assert!(body.with_band_diameter(1.0).is_ok());
}

#[test]
fn rejects_mach_numbers_outside_the_valid_range() {
    let g = brl_1(5.69);
    assert!(estimate_drag(&g, &[0.5, 5.0]).is_ok());
    for mach in [0.499, 5.001, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            estimate_drag(&g, &[1.0, mach]),
            Err(Error::InvalidParameter { .. })
        ));
    }
    assert!(matches!(
        estimate_drag(&g, &[]),
        Err(Error::InvalidParameter { .. })
    ));
}

#[test]
fn warns_where_the_report_prints_warnings() {
    let body = || {
        ProjectileGeometry::new(
            Length::from_millimeters(7.82),
            4.0,
            2.0,
            0.8,
            BoundaryLayer::LaminarTurbulent,
        )
        .unwrap()
    };
    let warnings = |g: ProjectileGeometry| estimate_drag(&g, &[2.0]).unwrap().warnings().to_vec();
    assert!(warnings(body()).is_empty());
    assert_eq!(
        warnings(body().with_meplat_diameter(0.51).unwrap()),
        [DragEstimateWarning::NoseTooShortOrBlunt]
    );
    assert_eq!(
        warnings(body().with_boattail(1.51, 0.8).unwrap()),
        [DragEstimateWarning::BoattailTooLongOrSteep]
    );
    assert_eq!(
        warnings(body().with_boattail(1.0, 0.64).unwrap()),
        [DragEstimateWarning::BoattailTooLongOrSteep]
    );
    let short = ProjectileGeometry::new(
        Length::from_millimeters(7.82),
        4.0,
        0.99,
        0.8,
        BoundaryLayer::LaminarTurbulent,
    )
    .unwrap()
    .with_boattail(1.6, 0.8)
    .unwrap();
    assert_eq!(
        warnings(short),
        [
            DragEstimateWarning::NoseTooShortOrBlunt,
            DragEstimateWarning::BoattailTooLongOrSteep
        ]
    );
}

#[test]
fn drag_table_drives_the_estimated_curve() {
    // Supersonic points only: all at or above the band's upper end.
    let mach: Vec<f64> = REPORT_MACH_NUMBERS
        .iter()
        .copied()
        .filter(|&m| m > 1.0)
        .collect();
    let estimate = estimate_drag(&m549(), &mach).unwrap();
    let table = estimate.drag_table(Interpolation::Linear).unwrap();
    for c in estimate.components() {
        assert_eq!(
            table.drag_coefficient(c.mach).unwrap().to_bits(),
            c.total.to_bits()
        );
    }
    assert_eq!(table.mach_range(), (1.1, 4.0));
    // Subsonic points only (Mach 1 itself is outside the band).
    let below = estimate_drag(&m549(), &[0.5, 0.8, 1.0]).unwrap();
    assert!(below.drag_table(Interpolation::Linear).is_ok());
    // Out of order Mach numbers cannot form a table.
    let unordered = estimate_drag(&m549(), &[2.0, 1.5]).unwrap();
    assert!(matches!(
        unordered.drag_table(Interpolation::Linear),
        Err(Error::InvalidDragTable { .. })
    ));
}

#[test]
fn drag_table_refuses_to_bridge_the_unverified_band() {
    let estimate = estimate_drag(&m549(), &REPORT_MACH_NUMBERS).unwrap();
    let band = m549().unverified_mach_band();
    assert_eq!(estimate.unverified_mach_band(), band);
    match estimate.drag_table(Interpolation::MonotoneCubic) {
        Err(Error::DragTableSpansUnverifiedBand { min, max }) => {
            assert_eq!((min, max), band);
        }
        other => panic!("expected DragTableSpansUnverifiedBand, got {other:?}"),
    }
    // The explicit method bridges it: inside the band the value is the
    // linear interpolation between Mach 1.0 and 1.1.
    let table = estimate
        .drag_table_interpolating_unverified_band(Interpolation::Linear)
        .unwrap();
    let c = estimate.components();
    let (at_1, at_1_1) = (c[9].total, c[10].total);
    let mid = table.drag_coefficient(1.02).unwrap();
    assert!((mid - (at_1 + 0.2 * (at_1_1 - at_1))).abs() < 1e-15);
}

#[test]
fn refuses_noses_blunter_than_a_hemisphere() {
    let nose = |ln: f64, dm: f64| {
        let g = ProjectileGeometry::new(
            Length::from_millimeters(9.0),
            1.5,
            ln,
            1.0,
            BoundaryLayer::TurbulentTurbulent,
        )
        .unwrap()
        .with_meplat_diameter(dm)
        .unwrap();
        estimate_drag(&g, &[0.8, 3.0])
    };
    // Hemisphere, τ = 2: allowed by the report (p. 26), with the warning.
    assert_eq!(
        nose(0.5, 0.0).unwrap().warnings(),
        &[DragEstimateWarning::NoseTooShortOrBlunt]
    );
    // τ = 0.7/0.4 = 1.75 with a meplat: allowed.
    assert!(nose(0.4, 0.3).is_ok());
    for (ln, dm) in [(0.49, 0.0), (0.01, 0.0), (0.3, 0.3)] {
        assert!(
            matches!(nose(ln, dm), Err(Error::InvalidParameter { .. })),
            "L_N {ln}, d_M {dm}"
        );
    }
}

#[test]
fn refuses_degenerate_bodies_instead_of_non_finite_results() {
    // τ ≈ 1, but a body 2e-7 calibres long: Re far below 1.
    let g = ProjectileGeometry::new(
        Length::from_millimeters(4.0),
        2e-7,
        2e-7,
        0.0,
        BoundaryLayer::LaminarTurbulent,
    )
    .unwrap()
    .with_meplat_diameter(1.0 - 2e-7)
    .unwrap();
    assert!(matches!(
        estimate_drag(&g, &[0.5, 0.95, 1.0]),
        Err(Error::InvalidParameter {
            parameter: "Reynolds number",
            ..
        })
    ));
    // Every accepted geometry gives finite components: a sweep over the
    // allowed extremes.
    for &(d, lt, ln, rtr, dm) in &[
        (4.0, 0.5, 0.5, 1.0, 0.0),
        (400.0, 20.0, 10.0, 0.0, 0.0),
        (4.0, 0.6, 0.06, 0.5, 0.88),
        (4.0, 1.0, 0.5, 0.0, 0.99),
    ] {
        let g = ProjectileGeometry::new(
            Length::from_millimeters(d),
            lt,
            ln,
            rtr,
            BoundaryLayer::LaminarTurbulent,
        )
        .unwrap()
        .with_meplat_diameter(dm)
        .unwrap();
        let (_, high) = g.unverified_mach_band();
        let mach: Vec<f64> = (0..=450)
            .map(|i| 0.5 + 0.01 * f64::from(i))
            .filter(|&m| m <= 1.0 || m >= high)
            .collect();
        if let Ok(estimate) = estimate_drag(&g, &mach) {
            for c in estimate.components() {
                assert!(c.total.is_finite() && c.head.is_finite() && c.skin_friction.is_finite());
            }
        }
    }
}

#[test]
fn zero_length_boattail_with_cylinder_base_means_none() {
    let body = ProjectileGeometry::new(
        Length::from_millimeters(7.82),
        4.0,
        2.0,
        0.8,
        BoundaryLayer::LaminarTurbulent,
    )
    .unwrap();
    assert_eq!(body.with_boattail(0.0, 1.0).unwrap(), body);
    assert!(matches!(
        body.with_boattail(0.0, 0.9),
        Err(Error::InvalidParameter { .. })
    ));
}
