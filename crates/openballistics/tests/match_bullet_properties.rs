// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! The physical properties of the .30 calibre (7.62 mm) 168 grain Sierra
//! International match bullet used by the worked examples come from McCoy,
//! *Modern Exterior Ballistics*, Table 9.2 (p. 194). They are the measured
//! averages of R. L. McCoy, *The Aerodynamic Characteristics of 7.62mm Match
//! Bullets*, BRL Memorandum Report BRL-MR-3733 (1988, approved for public
//! release), Table 1, which gives them in metric units: reference diameter
//! 7.82 mm, mass 10.89 g, centre of gravity 1.54 calibres from the base,
//! axial and transverse moments of inertia 0.722 and 5.38 g·cm².
//!
//! This test converts the report's values with the library's unit types
//! and checks that they round to the book's printed values, so that the
//! test inputs in `support` rest on a public primary source. It also
//! compares the book's Ch. 9 Appendix A coefficient curves (the `support`
//! tables) with the report's round-by-round range measurements for this
//! bullet (Table 4), as a loose consistency check on those test inputs.

mod support;

use openballistics::drag::{DragModel, Interpolation};
use openballistics::stability::CoefficientTable;
use openballistics::units::{Length, Mass, MomentOfInertia};

/// g·cm² to kg·m²: 1e-3 kg × 1e-4 m² (exact).
const KILOGRAM_SQUARE_METERS_PER_GRAM_SQUARE_CENTIMETER: f64 = 1e-7;

/// True when `value` rounds to `printed`, which is given to `decimals`
/// decimal places: |value − printed| ≤ half a unit in the last place.
fn rounds_to(value: f64, printed: f64, decimals: i32) -> bool {
    (value - printed).abs() <= 0.5 * 10f64.powi(-decimals) + 1e-15
}

#[test]
fn report_moments_of_inertia_round_to_the_book_values() {
    let axial = MomentOfInertia::from_kilogram_square_meters(
        0.722 * KILOGRAM_SQUARE_METERS_PER_GRAM_SQUARE_CENTIMETER,
    );
    let transverse = MomentOfInertia::from_kilogram_square_meters(
        5.38 * KILOGRAM_SQUARE_METERS_PER_GRAM_SQUARE_CENTIMETER,
    );
    // Table 9.2 prints 0.000247 and 0.001838 lb·in² (six decimals).
    let axial_book = support::axial_inertia().pound_square_inches();
    let transverse_book = support::transverse_inertia().pound_square_inches();
    assert!(
        rounds_to(axial.pound_square_inches(), axial_book, 6),
        "axial {} vs {axial_book}",
        axial.pound_square_inches()
    );
    assert!(
        rounds_to(transverse.pound_square_inches(), transverse_book, 6),
        "transverse {} vs {transverse_book}",
        transverse.pound_square_inches()
    );
}

#[test]
fn report_mass_and_centre_of_gravity_match_the_book() {
    // 10.89 g is 168.06 gr: the nominal 168 gr to the report's 0.01 g
    // resolution (0.005 g is 0.077 gr).
    let mass = Mass::from_grams(10.89);
    assert!((mass.grains() - 168.0).abs() < 0.005 / 0.064_798_91 + 1e-9);
    // Centre of gravity 1.54 cal × 7.82 mm from the base; Table 9.2 prints
    // 0.474 in (three decimals).
    let cg = Length::from_millimeters(1.54 * 7.82);
    assert!(rounds_to(cg.inches(), 0.474, 3), "cg {} in", cg.inches());
    // Reference diameter: 7.82 mm is 0.30787 in; Table 9.2 uses the
    // nominal 0.308 in (three decimals).
    let d = Length::from_millimeters(7.82);
    assert!(rounds_to(d.inches(), support::diameter().inches(), 3));
}

/// One round of BRL-MR-3733, Table 4 (168 grain Sierra International):
/// Mach number, total angle of attack α_t (degrees), and the range values
/// of C_D, C_Mα and C_Lα (`None` where the report prints "--").
struct Round {
    number: u32,
    mach: f64,
    total_yaw_degrees: f64,
    drag: f64,
    overturning_moment: f64,
    lift_force: Option<f64>,
}

/// The supersonic rounds of Table 4 (Mach 1.4 to 2.2), in printed order.
const SUPERSONIC_ROUNDS: [Round; 10] = [
    Round {
        number: 12135,
        mach: 2.219,
        total_yaw_degrees: 6.24,
        drag: 0.3995,
        overturning_moment: 2.61,
        lift_force: Some(2.69),
    },
    Round {
        number: 12130,
        mach: 2.217,
        total_yaw_degrees: 1.63,
        drag: 0.3404,
        overturning_moment: 2.69,
        lift_force: None,
    },
    Round {
        number: 12129,
        mach: 2.210,
        total_yaw_degrees: 1.04,
        drag: 0.3371,
        overturning_moment: 2.66,
        lift_force: None,
    },
    Round {
        number: 12136,
        mach: 2.202,
        total_yaw_degrees: 6.95,
        drag: 0.4099,
        overturning_moment: 2.62,
        lift_force: Some(2.69),
    },
    Round {
        number: 12138,
        mach: 1.826,
        total_yaw_degrees: 1.29,
        drag: 0.3664,
        overturning_moment: 2.89,
        lift_force: None,
    },
    Round {
        number: 12137,
        mach: 1.817,
        total_yaw_degrees: 1.30,
        drag: 0.3678,
        overturning_moment: 2.88,
        lift_force: Some(2.30),
    },
    Round {
        number: 12144,
        mach: 1.775,
        total_yaw_degrees: 6.60,
        drag: 0.4496,
        overturning_moment: 2.84,
        lift_force: Some(2.53),
    },
    Round {
        number: 12145,
        mach: 1.773,
        total_yaw_degrees: 6.81,
        drag: 0.4503,
        overturning_moment: 2.84,
        lift_force: Some(2.49),
    },
    Round {
        number: 12151,
        mach: 1.450,
        total_yaw_degrees: 1.75,
        drag: 0.4111,
        overturning_moment: 3.06,
        lift_force: None,
    },
    Round {
        number: 12152,
        mach: 1.412,
        total_yaw_degrees: 2.08,
        drag: 0.4182,
        overturning_moment: 3.06,
        lift_force: Some(2.02),
    },
];

fn linear(points: &[(f64, f64)]) -> CoefficientTable {
    CoefficientTable::with_interpolation(points, Interpolation::Linear).unwrap()
}

/// Loose check: the Appendix A curves, evaluated at each supersonic round's
/// Mach number and yaw (C_D = C_D0 + C_Dδ² sin²α_t and
/// C_Mα = C_Mα0 + C_Mα2 sin²α_t, the book's forms; C_Lα has no yaw term),
/// agree with the measured range values of BRL-MR-3733 Table 4.
///
/// Agreement found (computed independently from the printed numbers):
/// C_D within 3.1 % (largest at the high-yaw rounds, where the yaw-drag
/// term carries the difference; the report gives the round-to-round
/// spread of C_D0 as 0.7–0.8 %), C_Mα within 0.02, C_Lα within 0.16 (the
/// report fits one C_Lα curve to all three bullets, Fig. 30). The bounds
/// below are those values rounded up; they are loose, and are meant to
/// catch a misread digit in the `support` tables, not to validate the
/// curves to measurement precision.
///
/// Rounds below Mach 1.4 are not asserted: there the book's curves differ
/// from these single rounds by up to 20 % in C_D (round 13959, Mach 0.866)
/// and 0.15 in C_Mα (round 13923, Mach 1.119), as expected where the
/// coefficients change rapidly with Mach number and the book's curves are
/// a smoothed synthesis.
#[test]
fn appendix_a_curves_agree_loosely_with_the_supersonic_range_data() {
    let drag = support::drag_table();
    let yaw_drag = linear(&support::YAW_DRAG);
    let overturning = linear(&support::OVERTURNING_MOMENT);
    let overturning_yaw = linear(&support::OVERTURNING_MOMENT_YAW_TERM);
    let lift = linear(&support::LIFT_FORCE);
    for round in &SUPERSONIC_ROUNDS {
        let sin_yaw = round.total_yaw_degrees.to_radians().sin();
        let yaw_squared = sin_yaw * sin_yaw;
        let book_drag = drag.drag_coefficient(round.mach).unwrap()
            + yaw_drag.coefficient(round.mach).unwrap() * yaw_squared;
        let relative = (book_drag / round.drag - 1.0).abs();
        assert!(
            relative < 0.035,
            "round {}: C_D {book_drag} vs {}",
            round.number,
            round.drag
        );
        let book_moment = overturning.coefficient(round.mach).unwrap()
            + overturning_yaw.coefficient(round.mach).unwrap() * yaw_squared;
        assert!(
            (book_moment - round.overturning_moment).abs() < 0.03,
            "round {}: C_Mα {book_moment} vs {}",
            round.number,
            round.overturning_moment
        );
        if let Some(measured) = round.lift_force {
            let book_lift = lift.coefficient(round.mach).unwrap();
            assert!(
                (book_lift - measured).abs() < 0.2,
                "round {}: C_Lα {book_lift} vs {measured}",
                round.number
            );
        }
    }
}
