// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Monte Carlo hit probability on a 30 cm circle at 500 m, with uncertain
//! muzzle velocity, ballistic coefficient, crosswind and aim, and the
//! error budget ranking which input contributes most to the miss. The drag
//! curve is an arbitrary illustrative table (not a published drag
//! function); the input uncertainties are made up for the example.
//!
//! The library ships no random number generator: any source of random
//! 64-bit integers works. This example uses ChaCha20 from the `rand_chacha`
//! crate, seeded so the output is reproducible.
//!
//! Run with `cargo run --example hit_probability`.

use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::DragTable;
use openballistics::trajectory::{BallisticCoefficient, Projectile, Shot, ZeroOffset};
use openballistics::uncertainty::{
    Distribution, Target, TargetShape, UncertainInputs, UncertaintyAnalysis,
};
use openballistics::units::{Angle, ArealDensity, Length, Velocity};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

fn main() -> Result<(), openballistics::Error> {
    let drag = DragTable::new(&[
        (0.0, 0.2),
        (0.8, 0.23),
        (1.0, 0.38),
        (1.2, 0.39),
        (2.0, 0.32),
        (3.0, 0.27),
    ])?;
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.3))?;
    let shot = Shot::new(
        Projectile::new(drag, bc),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(850.0),
    )
    .with_sight_height(Length::from_millimeters(50.0));
    let distance = Length::from_meters(500.0);
    // Zero on the target centre.
    let zero = shot.zero(distance, ZeroOffset::default())?;
    let shot = shot
        .with_elevation(zero.elevation)
        .with_windage(zero.windage);

    let mps = Velocity::from_meters_per_second;
    let inputs = UncertainInputs::new()
        .with_muzzle_velocity(Distribution::normal(mps(850.0), mps(5.0)))
        .with_ballistic_coefficient_scale(Distribution::normal(1.0, 0.02))
        .with_wind_crossrange(Distribution::normal(mps(0.0), mps(1.0)))
        .with_elevation(Distribution::normal(
            Angle::from_radians(0.0),
            Angle::from_milliradians(0.15),
        ))
        .with_windage(Distribution::normal(
            Angle::from_radians(0.0),
            Angle::from_milliradians(0.15),
        ));
    let target = Target::new(
        distance,
        TargetShape::Circle {
            radius: Length::from_centimeters(15.0),
        },
    );
    let analysis = UncertaintyAnalysis::new(&shot, target, inputs);

    let mut rng = ChaCha20Rng::seed_from_u64(2024);
    let result = analysis.monte_carlo(2000, &mut || rng.next_u64())?;
    let p = result.hit_probability;
    println!(
        "hit probability {:.3} ({} of {}); 95 % interval {:.3} to {:.3}",
        p.estimate,
        p.hits,
        p.samples,
        p.interval().0,
        p.interval().1
    );
    println!(
        "dispersion: height σ {:.1} cm, windage σ {:.1} cm",
        result.height_standard_deviation().centimeters(),
        result.windage_standard_deviation().centimeters()
    );

    let budget = analysis.error_budget()?;
    println!("error budget (share of the linearised mean-square miss):");
    for c in &budget.contributions {
        println!(
            "  {:<28} {:5.1} %",
            format!("{:?}", c.input),
            100.0 * c.fraction
        );
    }
    let show = |ratio: Option<f64>| ratio.map_or_else(|| "undefined".into(), |r| format!("{r:.3}"));
    let (height, windage) = budget.variance_ratio(&result);
    println!(
        "linearised / Monte Carlo variance: height {}, windage {}",
        show(height),
        show(windage)
    );
    Ok(())
}
