// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Trues a rifle load: fits the muzzle velocity and a ballistic-coefficient
//! scale factor to drops observed at four distances and a chronograph
//! reading, then prints the fitted values with their standard errors and
//! 95 % confidence intervals. The drag curve is an arbitrary illustrative
//! table (not a published drag function); the observations are made up for
//! the example.
//!
//! Run with `cargo run --example truing`.

use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::DragTable;
use openballistics::trajectory::{BallisticCoefficient, Projectile, Shot};
use openballistics::truing::{Configuration, Observation, Truing};
use openballistics::units::{Angle, ArealDensity, Length, Velocity};

fn main() -> Result<(), openballistics::Error> {
    let drag = DragTable::new(&[
        (0.0, 0.2),
        (0.8, 0.23),
        (1.0, 0.38),
        (1.2, 0.39),
        (2.0, 0.32),
        (3.0, 0.27),
    ])?;
    let nominal_bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.3))?;
    // The shot as described before truing: the box muzzle velocity and
    // ballistic coefficient.
    let shot = Shot::new(
        Projectile::new(drag, nominal_bc.clone()),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(850.0),
    )
    .with_sight_height(Length::from_millimeters(50.0))
    .with_elevation(Angle::from_milliradians(2.5));

    // Heights above the line of sight (±5 mm) and a chronograph reading 5 m
    // from the muzzle (±2 m/s).
    let m = Length::from_meters;
    let mm = Length::from_millimeters;
    let observations = [
        Observation::height(m(100.0), mm(127.0), mm(5.0)),
        Observation::height(m(200.0), mm(140.0), mm(5.0)),
        Observation::height(m(300.0), mm(-30.0), mm(5.0)),
        Observation::height(m(400.0), mm(-420.0), mm(5.0)),
        Observation::velocity(
            m(5.0),
            Velocity::from_meters_per_second(838.0),
            Velocity::from_meters_per_second(2.0),
        ),
    ];

    let fit = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&[Configuration::new(&shot, &observations)])?;

    if let Some(v) = fit.muzzle_velocity() {
        println!(
            "muzzle velocity      {:7.2} m/s  ± {:.2}  (95 %: {:.2} to {:.2})",
            v.value.meters_per_second(),
            v.standard_error.meters_per_second(),
            v.lower.meters_per_second(),
            v.upper.meters_per_second()
        );
    }
    if let Some(k) = fit.ballistic_coefficient_scale() {
        println!(
            "BC scale factor      {:7.4}      ± {:.4} (95 %: {:.4} to {:.4})",
            k.value, k.standard_error, k.lower, k.upper
        );
    }
    let trued = fit.ballistic_coefficient(&nominal_bc)?;
    if let Some((_, c)) = trued.bands().next() {
        println!(
            "trued BC             {:7.4} lb/in²",
            c.pounds_per_square_inch()
        );
    }
    if let Some(r) = fit.correlation.first().and_then(|row| row.get(1)) {
        println!("correlation          {r:7.3}");
    }
    println!(
        "chi-squared          {:7.3} with {} degrees of freedom",
        fit.chi_squared, fit.degrees_of_freedom
    );
    Ok(())
}
