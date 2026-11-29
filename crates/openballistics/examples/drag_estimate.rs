// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Estimates a drag curve from projectile geometry and flies it.
//!
//! The geometry is the 5.56 mm BRL-1 projectile of R. L. McCoy's MC DRAG
//! report (BRL Technical Report ARBRL-TR-02293, 1981, pp. 26–27). The mass
//! (3.6 g) and muzzle velocity (930 m/s) are illustrative values chosen for
//! this example, not taken from the report.
//!
//! The estimate is the method's correlation, with a stated 1σ uncertainty
//! of about 3 % supersonic, up to 11 % near Mach 0.95, and 6 % subsonic;
//! the trajectory carries that uncertainty.
//!
//! Run with `cargo run --example drag_estimate`.

use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::Interpolation;
use openballistics::estimation::{BoundaryLayer, ProjectileGeometry, estimate_drag};
use openballistics::trajectory::{Projectile, Shot};
use openballistics::units::{Angle, Length, Mass, Velocity};

fn main() -> Result<(), openballistics::Error> {
    let diameter = Length::from_millimeters(5.69);
    let geometry =
        ProjectileGeometry::new(diameter, 5.48, 3.0, 0.5, BoundaryLayer::LaminarTurbulent)?
            .with_boattail(1.0, 0.754)?;

    // Every 0.05 in Mach from 0.5 to 4, leaving out the band just above
    // Mach 1 where the estimator does not give a value.
    let (band_low, band_high) = geometry.unverified_mach_band();
    let mach: Vec<f64> = (0..=70)
        .map(|i| 0.5 + 0.05 * f64::from(i))
        .filter(|&m| !(m > band_low && m < band_high))
        .collect();
    let estimate = estimate_drag(&geometry, &mach)?;
    for warning in estimate.warnings() {
        println!("warning: {warning:?}");
    }

    println!("  Mach    C_D0    head   skin   boattail  base");
    for c in estimate.components().iter().step_by(5) {
        println!(
            "{:>6.2}  {:>6.3}  {:>6.3}  {:>5.3}  {:>8.3}  {:>5.3}",
            c.mach, c.total, c.head, c.skin_friction, c.boattail, c.base
        );
    }

    // The estimated curve as the projectile's own drag table (form
    // factor 1). This shot stays supersonic (above Mach 1.4) over its
    // 600 m, so the table uses only the points at or above the band's
    // upper end: a table spanning the band would fill it by interpolation
    // rather than by the method, which `drag_table` refuses.
    let supersonic: Vec<f64> = mach.iter().copied().filter(|&m| m >= band_high).collect();
    let drag = estimate_drag(&geometry, &supersonic)?.drag_table(Interpolation::MonotoneCubic)?;
    let projectile =
        Projectile::from_mass_and_diameter(drag, Mass::from_grams(3.6), diameter, 1.0)?;
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(930.0),
    )
    .with_elevation(Angle::from_milliradians(2.0));
    let ranges: Vec<Length> = (0..=6)
        .map(|i| Length::from_meters(100.0 * f64::from(i)))
        .collect();

    println!();
    println!("range (m)  height (cm)  velocity (m/s)  Mach   time (s)");
    for point in shot.trajectory(&ranges)? {
        println!(
            "{:>9.0}  {:>11.1}  {:>14.1}  {:>5.2}  {:>8.3}",
            point.range.meters(),
            point.height_above_line_of_sight.centimeters(),
            point.velocity.meters_per_second(),
            point.mach,
            point.time.seconds(),
        );
    }
    Ok(())
}
