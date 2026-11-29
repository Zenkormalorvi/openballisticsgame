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
//! test inputs in `support` rest on a public primary source.

mod support;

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
