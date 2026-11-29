// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! A trajectory table for a .45 pistol bullet with a constant drag
//! coefficient of 0.205 below Mach 0.85 and a ballistic coefficient of
//! 0.161 lb/in² (inputs from R. L. McCoy, *Modern Exterior Ballistics*,
//! Example 8.2), fired at 860 ft/s with the sight 0.56 in above the bore and
//! 12.59 MOA of elevation, in the Army Standard Metro atmosphere.
//!
//! Run with `cargo run --example pistol_trajectory`.

use openballistics::atmosphere::ArmyStandardMetro;
use openballistics::drag::DragTable;
use openballistics::trajectory::{BallisticCoefficient, Projectile, Shot};
use openballistics::units::{Angle, ArealDensity, Length, Mass, Velocity};

fn main() -> Result<(), openballistics::Error> {
    let drag = DragTable::new(&[(0.0, 0.205), (0.85, 0.205)])?;
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.161))?;
    let projectile = Projectile::new(drag, bc).with_mass(Mass::from_grains(230.0))?;

    let shot = Shot::new(
        projectile,
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(860.0),
    )
    .with_elevation(Angle::from_moa(12.59))
    .with_sight_height(Length::from_inches(0.56));

    let ranges: Vec<Length> = (0..=8)
        .map(|i| Length::from_yards(25.0 * f64::from(i)))
        .collect();

    println!("range (yd)  height (in)  velocity (ft/s)  energy (ft·lbf)  time (s)");
    for point in shot.trajectory(&ranges)? {
        let energy = point.energy.map_or(f64::NAN, |e| e.foot_pounds());
        println!(
            "{:>10.0}  {:>11.2}  {:>15.1}  {:>15.0}  {:>8.3}",
            point.range.yards(),
            point.height_above_line_of_sight.inches(),
            point.velocity.feet_per_second(),
            energy,
            point.time.seconds(),
        );
    }
    Ok(())
}
