// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Worked examples from R. L. McCoy, *Modern Exterior Ballistics*, Ch. 8,
//! §8.6, reproduced with the book's stated inputs: English units,
//! g = 32.174 ft/s², the book's atmospheres, and linear interpolation of the
//! drag table (the book's printed values are reproduced with linear
//! interpolation of its coarse 15-point tables).
//!
//! Expected values are the printed values of the book's program printouts
//! (Figs. 8.3, 8.5, 8.6). Agreement is required to within half a unit in the
//! last printed digit, plus 0.01 in / 0.01 ft/s / 0.0002 s to allow for the
//! book's second-order integrator.

use openballistics::atmosphere::{ArmyStandardMetro, UniformAtmosphere};
use openballistics::drag::{DragTable, Interpolation};
use openballistics::trajectory::{BallisticCoefficient, Projectile, Shot};
use openballistics::units::{
    Acceleration, Angle, ArealDensity, Density, Length, Temperature, Velocity,
};

/// (range yd, height in, velocity ft/s, time s)
type Row = (f64, f64, f64, f64);

fn check(table: &[openballistics::trajectory::TrajectoryPoint], book: &[Row], line_of_sight: bool) {
    for (p, &(range, height, velocity, time)) in table.iter().zip(book) {
        let h = if line_of_sight {
            p.height_above_line_of_sight.inches()
        } else {
            p.height.inches()
        };
        assert!(
            (h - height).abs() <= 0.05 + 0.01,
            "height at {range} yd: {h} vs {height}"
        );
        let v = p.velocity.feet_per_second();
        assert!(
            (v - velocity).abs() <= 0.05 + 0.01,
            "velocity at {range} yd: {v} vs {velocity}"
        );
        let t = p.time.seconds();
        assert!(
            (t - time).abs() <= 0.0005 + 0.0002,
            "time at {range} yd: {t} vs {time}"
        );
    }
}

fn ranges(book: &[Row]) -> Vec<Length> {
    book.iter().map(|r| Length::from_yards(r.0)).collect()
}

fn book_gravity() -> Acceleration {
    // McCoy uses g = 32.174 ft/s² (Ch. 3 p. 43; Ch. 5 p. 89).
    Acceleration::from_feet_per_second_squared(32.174)
}

fn thirty_m2(points: &[(f64, f64)], c: f64, book: &[Row]) {
    let drag = DragTable::with_interpolation(points, Interpolation::Linear).unwrap();
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(c)).unwrap();
    let shot = Shot::new(
        Projectile::new(drag, bc),
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(19.0))
    .with_gravity(book_gravity());
    check(&shot.trajectory(&ranges(book)).unwrap(), book, false);
}

#[test]
fn example_8_3_thirty_m2_measured_drag() {
    // McCoy Example 8.3, Fig. 8.5 (p. 171): .30 Ball M2, spark-range C_D
    // table (identical to Table 6.2), C = 0.226 lb/in², 2800 ft/s, 19 min
    // elevation, Army Standard Metro, sight height 0.
    let cd = [
        (0.0, 0.25),
        (0.8, 0.25),
        (0.9, 0.252),
        (0.95, 0.288),
        (1.0, 0.362),
        (1.05, 0.443),
        (1.1, 0.464),
        (1.2, 0.456),
        (1.4, 0.427),
        (1.6, 0.399),
        (1.8, 0.373),
        (2.0, 0.351),
        (2.2, 0.331),
        (2.5, 0.305),
        (3.0, 0.271),
    ];
    let book = [
        (100.0, 17.6, 2570.8, 0.112),
        (200.0, 29.8, 2349.0, 0.234),
        (300.0, 35.8, 2135.1, 0.368),
        (400.0, 34.1, 1929.8, 0.516),
        (500.0, 23.0, 1733.4, 0.680),
        (600.0, 0.3, 1547.1, 0.863),
    ];
    thirty_m2(&cd, 0.226, &book);
}

#[test]
fn example_8_3_thirty_m2_with_g8() {
    // McCoy Example 8.3, Fig. 8.6 (p. 171): same shot with the G8 drag
    // function at the 15 Mach numbers printed in the figure (equal to the
    // G8 column of Table 6.1 there), C = 0.21 lb/in².
    let cd = [
        (0.0, 0.211),
        (0.8, 0.21),
        (0.9, 0.211),
        (0.95, 0.257),
        (1.0, 0.407),
        (1.05, 0.448),
        (1.1, 0.448),
        (1.2, 0.435),
        (1.4, 0.406),
        (1.6, 0.378),
        (1.8, 0.352),
        (2.0, 0.329),
        (2.2, 0.308),
        (2.5, 0.28),
        (3.0, 0.243),
    ];
    let book = [
        (100.0, 17.6, 2572.5, 0.112),
        (200.0, 29.8, 2350.3, 0.234),
        (300.0, 35.8, 2134.5, 0.368),
        (400.0, 34.1, 1926.2, 0.516),
        (500.0, 23.0, 1726.3, 0.680),
        (600.0, 0.2, 1536.4, 0.864),
    ];
    thirty_m2(&cd, 0.21, &book);
}

#[test]
fn example_8_2_pistol_fifty_yard_zero() {
    // McCoy Example 8.2, Fig. 8.3 (p. 170): .45 M1911 230 gr ball, C_D
    // constant 0.205 from Mach 0 to 0.85, C = 0.161 lb/in², 860 ft/s,
    // elevation 12.59 min, sight 0.56 in above the bore, ICAO sea level.
    // The book's ICAO atmosphere at sea level, 59 °F: ρ = 0.0764742 lb/ft³
    // (McCoy (8.18)), a = 1116.45 ft/s (Table 8.3). The trajectory stays
    // within about 7 ft of the muzzle height, over which the book's density
    // decay factor (8.19), about 2.9e-5 per ft, changes density by less than
    // 2e-4; averaged over the flight that moves the printed quantities far
    // less than their last digit, so a uniform atmosphere with those
    // sea-level values stands in for it.
    let air = UniformAtmosphere::new(
        Density::from_pounds_per_cubic_foot(0.076_474_2),
        Velocity::from_feet_per_second(1116.45),
        Temperature::from_fahrenheit(59.0),
    )
    .unwrap();
    let drag = DragTable::with_interpolation(&[(0.0, 0.205), (0.85, 0.205)], Interpolation::Linear)
        .unwrap();
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.161)).unwrap();
    let shot = Shot::new(
        Projectile::new(drag, bc),
        air,
        Velocity::from_feet_per_second(860.0),
    )
    .with_elevation(Angle::from_moa(12.59))
    .with_sight_height(Length::from_inches(0.56))
    .with_gravity(book_gravity());
    let book = [
        (25.0, 1.2, 843.0, 0.088),
        (50.0, 0.0, 826.4, 0.178),
        (75.0, -4.4, 810.1, 0.270),
        (100.0, -12.2, 794.2, 0.363),
        (125.0, -23.3, 778.6, 0.458),
        (150.0, -38.1, 763.3, 0.556),
        (175.0, -56.6, 748.3, 0.655),
        (200.0, -79.0, 733.6, 0.756),
    ];
    check(&shot.trajectory(&ranges(&book)).unwrap(), &book, true);
}
