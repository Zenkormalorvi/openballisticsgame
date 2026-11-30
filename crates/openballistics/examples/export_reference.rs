// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Prints native results for a fixed set of scenarios as JSON.
//!
//! The tests of the JavaScript package run this program and check that the
//! WebAssembly build, called through the package, gives the same numbers.
//! The scenarios are built here directly with the Rust API; the package's
//! tests describe the same scenarios with its own input objects, so the
//! comparison also checks the conversion of every input kind.
//!
//! All values are printed in SI units (metres, seconds, radians, m/s, rad/s, J,
//! kg/m³, K, kg/m²).
//!
//! Run with `cargo run --example export_reference --features six-dof` (the
//! six-degree-of-freedom scenario is printed only with that feature, which
//! the JavaScript package always includes).

use openballistics::Error;
use openballistics::atmosphere::{
    ArmyStandardMetro, Atmosphere, Humidity, SiteAtmosphere, SiteConditions, StandardAtmosphere,
    UniformAtmosphere,
};
use openballistics::drag::{
    ConstantDrag, DragModel, DragTable, G1Drag, G2Drag, G5Drag, G6Drag, G7Drag, G8Drag,
    IngallsDrag, Interpolation, SmallSphereDrag,
};
use openballistics::effects::{EarthRotation, MuzzleConditions, aerodynamic_jump};
use openballistics::estimation::{
    BoundaryLayer, DragEstimate, DragEstimateWarning, ProjectileGeometry, REPORT_MACH_NUMBERS,
    estimate_drag,
};
use openballistics::gravity::{NormalGravity, normal_gravity};
use openballistics::stability::{
    AerodynamicCoefficients, CoefficientTable, LinearStability, SpinProperties,
    StabilityParameters, Twist, YawCoefficientTable, linear_stability,
};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, HeightProfileWind, Integrator, Model, MuzzleVelocity,
    Projectile, RangeSegmentedWind, Shot, TrajectoryPoint, Wind, WindModel, YawOfRepose,
    ZeroOffset, convert_ballistic_coefficient,
};
use openballistics::truing::{
    Configuration, Observation, ObservationUncertainty, Parameter, ParameterEstimate, Truing,
    TruingResult, ballistic_coefficient_from_velocities,
};
use openballistics::uncertainty::{
    Distribution, Impact, Input, Target, TargetShape, UncertainInputs, UncertaintyAnalysis,
};
use openballistics::units::{
    Acceleration, Angle, AngularVelocity, ArealDensity, Density, Length, Mass, MomentOfInertia,
    Pressure, Temperature, TemperatureSensitivity, Time, Velocity,
};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};
use serde_json::{Map, Value, json};

/// An arbitrary smooth drag curve (not a published drag function), used
/// only to exercise the solver across the transonic range.
const DRAG_POINTS: [(f64, f64); 9] = [
    (0.0, 0.2),
    (0.5, 0.21),
    (0.8, 0.23),
    (0.9, 0.28),
    (1.0, 0.38),
    (1.1, 0.4),
    (1.5, 0.36),
    (2.0, 0.32),
    (3.0, 0.27),
];

fn table(interpolation: Interpolation) -> Result<DragTable, Error> {
    DragTable::with_interpolation(&DRAG_POINTS, interpolation)
}

fn points(table: &[TrajectoryPoint]) -> Value {
    Value::Array(
        table
            .iter()
            .map(|p| {
                let mut row = Map::new();
                row.insert("range".into(), json!(p.range.meters()));
                row.insert("horizontalRange".into(), json!(p.horizontal_range.meters()));
                row.insert("time".into(), json!(p.time.seconds()));
                row.insert("height".into(), json!(p.height.meters()));
                row.insert(
                    "heightAboveLineOfSight".into(),
                    json!(p.height_above_line_of_sight.meters()),
                );
                row.insert("windage".into(), json!(p.windage.meters()));
                row.insert("velocity".into(), json!(p.velocity.meters_per_second()));
                row.insert("airspeed".into(), json!(p.airspeed.meters_per_second()));
                row.insert("mach".into(), json!(p.mach));
                if let Some(e) = p.energy {
                    row.insert("energy".into(), json!(e.joules()));
                }
                if let Some(w) = p.spin_rate {
                    row.insert("spinRate".into(), json!(w.radians_per_second()));
                }
                if let Some(x) = p.gyroscopic_stability {
                    row.insert("gyroscopicStability".into(), json!(x));
                }
                if let Some(x) = p.dynamic_stability {
                    row.insert("dynamicStability".into(), json!(x));
                }
                if let Some(a) = p.yaw_of_repose {
                    row.insert("yawOfRepose".into(), json!(a.radians()));
                }
                if let Some(a) = p.yaw_of_repose_vertical {
                    row.insert("yawOfReposeVertical".into(), json!(a.radians()));
                }
                if let Some(a) = p.yaw_of_repose_horizontal {
                    row.insert("yawOfReposeHorizontal".into(), json!(a.radians()));
                }
                #[cfg(feature = "six-dof")]
                {
                    if let Some(a) = p.angle_of_attack {
                        row.insert("angleOfAttack".into(), json!(a.radians()));
                    }
                    if let Some(a) = p.angle_of_attack_vertical {
                        row.insert("angleOfAttackVertical".into(), json!(a.radians()));
                    }
                    if let Some(a) = p.angle_of_attack_horizontal {
                        row.insert("angleOfAttackHorizontal".into(), json!(a.radians()));
                    }
                    if let Some(x) = p.axis {
                        row.insert("axis".into(), json!(x));
                    }
                    if let Some(w) = p.angular_velocity {
                        row.insert(
                            "angularVelocity".into(),
                            json!(w.map(|c| c.radians_per_second())),
                        );
                    }
                    if let Some(e) = p.axis_length_error {
                        row.insert("axisLengthError".into(), json!(e));
                    }
                }
                Value::Object(row)
            })
            .collect(),
    )
}

fn meters(step: f64, count: u32) -> Vec<Length> {
    (0..=count)
        .map(|i| Length::from_meters(step * f64::from(i)))
        .collect()
}

fn yards(step: f64, count: u32) -> Vec<Length> {
    (0..=count)
        .map(|i| Length::from_yards(step * f64::from(i)))
        .collect()
}

fn trajectory<D: DragModel, A: Atmosphere, W: WindModel>(
    shot: &Shot<D, A, W>,
    ranges: &[Length],
) -> Result<Value, Error> {
    Ok(points(&shot.trajectory(ranges)?))
}

/// The rifle scenario shared by several entries: monotone-cubic table,
/// standard Army Standard Metro.
fn rifle() -> Result<Shot<DragTable, ArmyStandardMetro>, Error> {
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.25))?;
    let projectile = Projectile::new(table(Interpolation::MonotoneCubic)?, bc)
        .with_mass(Mass::from_grains(150.0))?;
    Ok(Shot::new(
        projectile,
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(5.0))
    .with_sight_height(Length::from_inches(1.5)))
}

/// Arbitrary coefficient curves (not data for any real bullet), used only to
/// exercise spin decay, stability and aerodynamic jump.
fn spin_properties() -> Result<SpinProperties, Error> {
    Ok(SpinProperties::new(
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        MomentOfInertia::from_pound_square_inches(0.000_25),
        MomentOfInertia::from_pound_square_inches(0.0018),
        Twist::right_hand(Length::from_inches(11.0))?,
    )?
    .with_spin_damping(CoefficientTable::new(&[
        (0.0, -0.015),
        (1.0, -0.010),
        (3.0, -0.006),
    ])?)
    .with_overturning_moment(CoefficientTable::with_interpolation(
        &[(0.0, 3.0), (0.95, 3.45), (1.2, 3.1), (3.0, 2.5)],
        Interpolation::Linear,
    )?)
    .with_lift_force(CoefficientTable::new(&[
        (0.0, 1.7),
        (1.0, 1.4),
        (3.0, 3.0),
    ])?)
    .with_pitch_damping(CoefficientTable::new(&[
        (0.0, 1.0),
        (1.2, -3.0),
        (3.0, -8.0),
    ])?)
    .with_magnus_moment(CoefficientTable::new(&[(0.0, -2.0), (3.0, -0.3)])?))
}

/// [`spin_properties`] with the further (equally arbitrary) data of the
/// modified point-mass model.
fn modified_point_mass_properties() -> Result<SpinProperties, Error> {
    let deg = Angle::from_degrees;
    Ok(spin_properties()?
        .with_magnus_force(CoefficientTable::new(&[(0.0, 0.4), (3.0, 0.2)])?)
        .with_yaw_drag(CoefficientTable::new(&[
            (0.0, 2.9),
            (1.2, 6.5),
            (3.0, 4.0),
        ])?)
        .with_overturning_moment_yaw_term(CoefficientTable::new(&[(0.0, -4.3), (3.0, -4.4)])?)
        .with_yaw_dependent_magnus_moment(YawCoefficientTable::new(&[
            (0.0, [(deg(0.0), -2.0), (deg(5.0), 0.05), (deg(20.0), 0.05)]),
            (1.1, [(deg(0.0), -1.3), (deg(4.0), 0.05), (deg(20.0), 0.05)]),
            (3.0, [(deg(0.0), -0.3), (deg(2.0), 0.1), (deg(20.0), 0.1)]),
        ])?))
}

fn stability_json(s: &LinearStability) -> Value {
    let mut v = json!({
        "spinTerm": s.spin_term,
        "overturningTerm": s.overturning_term,
        "dampingTerm": s.damping_term,
        "magnusLiftTerm": s.magnus_lift_term,
        "gyroscopicStability": s.gyroscopic_stability,
        "dynamicStability": s.dynamic_stability,
        "fastMode": { "frequency": s.fast_mode.frequency, "damping": s.fast_mode.damping },
        "slowMode": { "frequency": s.slow_mode.frequency, "damping": s.slow_mode.damping },
        "dynamicallyStable": s.is_dynamically_stable(),
    });
    if let (Ok((f, sl)), Some(map)) = (s.approximate_modes(), v.as_object_mut()) {
        map.insert(
            "approximateFastMode".into(),
            json!({ "frequency": f.frequency, "damping": f.damping }),
        );
        map.insert(
            "approximateSlowMode".into(),
            json!({ "frequency": sl.frequency, "damping": sl.damping }),
        );
    }
    v
}

fn main() -> Result<(), Error> {
    let mut out = Map::new();
    out.insert("version".into(), json!(openballistics::VERSION));

    // Vacuum.
    let vacuum = UniformAtmosphere::new(
        Density::from_kilograms_per_cubic_meter(0.0),
        Velocity::from_meters_per_second(340.0),
        Temperature::from_kelvin(288.15),
    )?;
    let shot = Shot::new(
        Projectile::new(
            ConstantDrag::new(0.3)?,
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(350.0))?,
        ),
        vacuum,
        Velocity::from_meters_per_second(800.0),
    )
    .with_elevation(Angle::from_radians(0.01))
    .with_sight_height(Length::from_meters(0.05));
    out.insert("vacuum".into(), trajectory(&shot, &meters(100.0, 10))?);

    // Drag table, Army Standard Metro.
    out.insert(
        "tableMetro".into(),
        trajectory(&rifle()?, &yards(100.0, 10))?,
    );

    // Linear table, site atmosphere (relative humidity, CO₂), compass wind,
    // cant, inclined line of sight, lateral sight offset, windage angle.
    let site = SiteAtmosphere::new(
        SiteConditions::new(
            Length::from_meters(1500.0),
            Pressure::from_pascals(85_000.0),
            Temperature::from_celsius(10.0),
            Humidity::Relative(0.5),
        )
        .with_carbon_dioxide_fraction(0.00045),
    )?;
    let projectile = Projectile::new(
        table(Interpolation::Linear)?,
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.3))?,
    )
    .with_mass(Mass::from_grams(11.0))?;
    let shot = Shot::new(projectile, site, Velocity::from_meters_per_second(850.0))
        .with_muzzle_altitude(Length::from_meters(1500.0))
        .with_wind(Wind::from_compass(
            Velocity::from_meters_per_second(5.0),
            Angle::from_degrees(45.0),
            Angle::from_degrees(10.0),
        ))
        .with_cant(Angle::from_degrees(2.0))
        .with_line_of_sight_angle(Angle::from_degrees(8.0))
        .with_lateral_sight_offset(Length::from_meters(0.01))
        .with_windage(Angle::from_radians(0.0005))
        .with_elevation(Angle::from_radians(0.004))
        .with_sight_height(Length::from_meters(0.04));
    out.insert(
        "siteWindCantInclined".into(),
        trajectory(&shot, &meters(100.0, 8))?,
    );

    // Banded ballistic coefficient, dew point, wind varying with height.
    let site = SiteAtmosphere::new(SiteConditions::new(
        Length::from_meters(300.0),
        Pressure::from_hectopascals(980.0),
        Temperature::from_fahrenheit(75.0),
        Humidity::DewPoint(Temperature::from_fahrenheit(55.0)),
    ))?;
    let bc = BallisticCoefficient::banded(&[
        (
            Velocity::from_meters_per_second(0.0),
            ArealDensity::from_pounds_per_square_inch(0.22),
        ),
        (
            Velocity::from_meters_per_second(500.0),
            ArealDensity::from_pounds_per_square_inch(0.24),
        ),
        (
            Velocity::from_meters_per_second(700.0),
            ArealDensity::from_pounds_per_square_inch(0.25),
        ),
    ])?;
    let wind = HeightProfileWind::new(&[
        (
            Length::from_meters(-50.0),
            Wind::new(
                Velocity::from_meters_per_second(0.0),
                Velocity::from_meters_per_second(0.0),
                Velocity::from_meters_per_second(2.0),
            ),
        ),
        (
            Length::from_meters(50.0),
            Wind::from_clock(Velocity::from_miles_per_hour(10.0), 3.5),
        ),
    ])?;
    let shot = Shot::new(
        Projectile::new(table(Interpolation::MonotoneCubic)?, bc),
        site,
        Velocity::from_meters_per_second(820.0),
    )
    .with_muzzle_altitude(Length::from_meters(300.0))
    .with_wind(wind)
    .with_elevation(Angle::from_milliradians(3.0))
    .with_sight_height(Length::from_meters(0.045));
    out.insert(
        "bandedHeightProfileWind".into(),
        trajectory(&shot, &meters(100.0, 10))?,
    );

    // Density altitude, range-segmented wind.
    let site = SiteAtmosphere::from_density_altitude(
        Length::from_meters(1000.0),
        Length::from_feet(5000.0),
        Temperature::from_celsius(25.0),
    )?;
    let wind = RangeSegmentedWind::new(&[
        (
            Length::from_meters(0.0),
            Wind::from_clock(Velocity::from_meters_per_second(3.0), 9.0),
        ),
        (
            Length::from_meters(250.0),
            Wind::new(
                Velocity::from_meters_per_second(-1.0),
                Velocity::from_meters_per_second(0.5),
                Velocity::from_meters_per_second(4.0),
            ),
        ),
        (
            Length::from_meters(600.0),
            Wind::from_compass(
                Velocity::from_meters_per_second(6.0),
                Angle::from_degrees(270.0),
                Angle::from_degrees(0.0),
            ),
        ),
    ])?;
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.28))?;
    let shot = Shot::new(
        Projectile::new(table(Interpolation::MonotoneCubic)?, bc),
        site,
        Velocity::from_meters_per_second(800.0),
    )
    .with_muzzle_altitude(Length::from_meters(1000.0))
    .with_wind(wind)
    .with_elevation(Angle::from_milliradians(4.0));
    out.insert(
        "densityAltitudeSegmentedWind".into(),
        trajectory(&shot, &meters(100.0, 9))?,
    );

    // Army Standard Metro at a site, constant drag, projectile from mass and
    // diameter, constant wind, fixed step, gravity and step limit.
    let metro = ArmyStandardMetro::at_site(
        Length::from_feet(4000.0),
        Temperature::from_fahrenheit(40.0),
        Pressure::from_inches_of_mercury(25.8),
    )?;
    let projectile = Projectile::from_mass_and_diameter(
        ConstantDrag::new(0.25)?,
        Mass::from_grains(230.0),
        Length::from_inches(0.452),
        1.1,
    )?;
    let shot = Shot::new(projectile, metro, Velocity::from_feet_per_second(860.0))
        .with_muzzle_altitude(Length::from_feet(4000.0))
        .with_wind(Wind::new(
            Velocity::from_meters_per_second(1.0),
            Velocity::from_meters_per_second(-0.2),
            Velocity::from_meters_per_second(-2.0),
        ))
        .with_integrator(Integrator::FixedRungeKutta4 {
            step: Time::from_seconds(1e-3),
        })
        .with_gravity(Acceleration::from_meters_per_second_squared(9.80))
        .with_max_steps(100_000)
        .with_elevation(Angle::from_degrees(0.3));
    out.insert(
        "metroSiteFixedStep".into(),
        trajectory(&shot, &yards(25.0, 8))?,
    );

    // Standard atmosphere, adaptive integrator with custom tolerances.
    let shot = Shot::new(
        Projectile::new(
            table(Interpolation::MonotoneCubic)?,
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.2))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(900.0),
    )
    .with_integrator(Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-8)
            .with_position(Length::from_meters(1e-6))
            .with_velocity(Velocity::from_meters_per_second(1e-6))
            .with_spin(AngularVelocity::from_radians_per_second(1e-6)),
    ))
    .with_elevation(Angle::from_degrees(30.0));
    out.insert(
        "standardSteep".into(),
        trajectory(&shot, &meters(500.0, 6))?,
    );

    // Spin decay, stability, earth rotation and aerodynamic jump.
    let projectile = Projectile::from_mass_and_diameter(
        table(Interpolation::MonotoneCubic)?,
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        1.05,
    )?
    .with_spin(spin_properties()?);
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2650.0),
    )
    .with_muzzle_altitude(Length::from_meters(400.0))
    .with_wind(Wind::new(
        Velocity::from_meters_per_second(-1.0),
        Velocity::from_meters_per_second(0.3),
        Velocity::from_meters_per_second(4.5),
    ))
    .with_earth_rotation(EarthRotation::new(
        Angle::from_degrees(47.0),
        Angle::from_degrees(250.0),
    )?)
    .with_aerodynamic_jump(true)
    .with_elevation(Angle::from_milliradians(2.5))
    .with_sight_height(Length::from_inches(1.7));
    out.insert(
        "spinRotationJump".into(),
        trajectory(&shot, &meters(100.0, 10))?,
    );

    // The modified point-mass model with each yaw-of-repose formula, in a
    // wind that varies with height, with the rotation of the earth.
    let projectile = Projectile::from_mass_and_diameter(
        table(Interpolation::MonotoneCubic)?,
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        1.05,
    )?
    .with_spin(modified_point_mass_properties()?);
    let wind = HeightProfileWind::new(&[
        (
            Length::from_meters(-20.0),
            Wind::new(
                Velocity::from_meters_per_second(-1.0),
                Velocity::from_meters_per_second(0.0),
                Velocity::from_meters_per_second(2.0),
            ),
        ),
        (
            Length::from_meters(40.0),
            Wind::new(
                Velocity::from_meters_per_second(1.0),
                Velocity::from_meters_per_second(0.2),
                Velocity::from_meters_per_second(5.0),
            ),
        ),
    ])?;
    let mut modified = Map::new();
    for (name, yaw_of_repose) in [
        ("lieskeReiter", YawOfRepose::LieskeReiter),
        ("classical", YawOfRepose::Classical),
        ("bradley", YawOfRepose::Bradley),
    ] {
        let shot = Shot::new(
            projectile.clone(),
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2650.0),
        )
        .with_wind(wind.clone())
        .with_earth_rotation(EarthRotation::new(
            Angle::from_degrees(47.0),
            Angle::from_degrees(250.0),
        )?)
        .with_elevation(Angle::from_milliradians(9.0))
        .with_model(Model::ModifiedPointMass { yaw_of_repose });
        modified.insert(name.into(), trajectory(&shot, &yards(100.0, 10))?);
    }
    out.insert("modifiedPointMass".into(), Value::Object(modified));

    // WGS 84 normal gravity along the path, with the point-mass and the
    // modified point-mass models, and the function itself.
    let gravity = NormalGravity::new(
        Angle::from_degrees(47.0),
        Length::from_meters(450.0),
        Angle::from_degrees(250.0),
    )?;
    let modified_shot = Shot::new(
        projectile.clone(),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2650.0),
    )
    .with_earth_rotation(EarthRotation::new(
        Angle::from_degrees(47.0),
        Angle::from_degrees(250.0),
    )?)
    .with_normal_gravity(gravity)
    .with_elevation(Angle::from_milliradians(9.0))
    .with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    });
    out.insert(
        "normalGravity".into(),
        json!({
            "pointMass": trajectory(&rifle()?.with_normal_gravity(gravity), &yards(100.0, 10))?,
            "modifiedPointMass": trajectory(&modified_shot, &yards(100.0, 10))?,
            "equator": normal_gravity(Angle::from_radians(0.0), Length::from_meters(0.0))?
                .meters_per_second_squared(),
            "site": normal_gravity(Angle::from_radians(0.8), Length::from_meters(1200.0))?
                .meters_per_second_squared(),
        }),
    );

    #[cfg(feature = "six-dof")]
    {
        use openballistics::trajectory::SixDofLaunch;
        // The modified point-mass data plus an (equally arbitrary) pitch
        // damping force, with a tip-off, an initial yaw and custom
        // tolerances.
        let rigid = Projectile::from_mass_and_diameter(
            table(Interpolation::MonotoneCubic)?,
            Mass::from_grains(168.0),
            Length::from_inches(0.308),
            1.05,
        )?
        .with_spin(
            modified_point_mass_properties()?
                .with_pitch_damping_force(CoefficientTable::new(&[(0.0, 0.5), (3.0, -0.5)])?),
        );
        let shot = Shot::new(
            rigid,
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2650.0),
        )
        .with_wind(wind.clone())
        .with_earth_rotation(EarthRotation::new(
            Angle::from_degrees(47.0),
            Angle::from_degrees(250.0),
        )?)
        .with_elevation(Angle::from_milliradians(9.0))
        .with_integrator(Integrator::AdaptiveRungeKutta4(
            AdaptiveTolerances::default()
                .with_axis(1e-9)
                .with_angular_momentum(AngularVelocity::from_radians_per_second(1e-8)),
        ))
        .with_model(Model::SixDegreesOfFreedom(
            SixDofLaunch::default()
                .with_pitch(Angle::from_milliradians(2.0))
                .with_yaw(Angle::from_milliradians(-1.0))
                .with_angular_velocity_about_y(AngularVelocity::from_radians_per_second(10.0))
                .with_angular_velocity_about_z(AngularVelocity::from_radians_per_second(-4.0)),
        ));
        out.insert(
            "sixDegreesOfFreedom".into(),
            trajectory(&shot, &yards(100.0, 8))?,
        );
    }

    let coefficients = AerodynamicCoefficients::default()
        .with_drag(0.33)
        .with_lift_force(2.7)
        .with_overturning_moment(2.6)
        .with_pitch_damping(-8.0)
        .with_magnus_moment(-0.2);
    let state = linear_stability(
        &spin_properties()?,
        &coefficients,
        Density::from_kilograms_per_cubic_meter(1.2),
        Velocity::from_meters_per_second(780.0),
        AngularVelocity::from_radians_per_second(17_000.0),
    )?;
    let parameters = LinearStability::from_parameters(
        &StabilityParameters::default()
            .with_density_factor(2.1e-5)
            .with_axial_inertia_factor(9.2)
            .with_transverse_inertia_factor(1.24)
            .with_spin_ratio(0.05)
            .with_coefficients(coefficients),
    )?;
    out.insert(
        "linearStability".into(),
        json!({ "state": stability_json(&state), "unstable": stability_json(&parameters) }),
    );
    let jump = aerodynamic_jump(
        &spin_properties()?,
        &MuzzleConditions::new(
            Velocity::from_meters_per_second(800.0),
            2.3,
            Density::from_kilograms_per_cubic_meter(1.2),
        )
        .with_crosswind(Velocity::from_meters_per_second(4.0))
        .with_vertical_wind(Velocity::from_meters_per_second(-1.5)),
    )?;
    out.insert(
        "aerodynamicJump".into(),
        json!({ "vertical": jump.vertical.radians(), "horizontal": jump.horizontal.radians() }),
    );

    // Drag estimates from geometry: the 155 mm shell of the estimator's
    // report at its 24 Mach numbers, and a blunt flared body (which draws a
    // warning) at Mach numbers outside its unverified band.
    let shell = ProjectileGeometry::new(
        Length::from_millimeters(155.0),
        5.65,
        3.01,
        0.5,
        BoundaryLayer::TurbulentTurbulent,
    )?
    .with_boattail(0.58, 0.848)?
    .with_meplat_diameter(0.09)?
    .with_band_diameter(1.02)?;
    let flared = ProjectileGeometry::new(
        Length::from_millimeters(12.7),
        3.25,
        0.967,
        0.3,
        BoundaryLayer::LaminarTurbulent,
    )?
    .with_boattail(1.18, 1.63)?
    .with_meplat_diameter(0.2)?;
    out.insert(
        "dragEstimate".into(),
        json!({
            "shell": estimate_json(&estimate_drag(&shell, &REPORT_MACH_NUMBERS)?),
            "flared": estimate_json(&estimate_drag(&flared, &[0.55, 0.93, 1.0, 1.3, 2.7, 4.6])?),
            "shellTable": estimate_drag(&shell, &REPORT_MACH_NUMBERS)?
                .drag_table_interpolating_unverified_band(Interpolation::Linear)?
                .points()
                .map(|(m, c)| json!([m, c]))
                .collect::<Vec<_>>(),
            "flaredSupersonicTable": estimate_drag(&flared, &[1.3, 2.7, 4.6])?
                .drag_table(Interpolation::MonotoneCubic)?
                .points()
                .map(|(m, c)| json!([m, c]))
                .collect::<Vec<_>>(),
        }),
    );

    let rifle = rifle()?;
    let z = rifle.zero(
        Length::from_yards(100.0),
        ZeroOffset::new(Length::from_meters(0.01), Length::from_meters(-0.005)),
    )?;
    out.insert(
        "zero".into(),
        json!({ "elevation": z.elevation.radians(), "windage": z.windage.radians() }),
    );
    let z = rifle.zero(Length::from_meters(300.0), ZeroOffset::default())?;
    out.insert(
        "zeroDefaultOffset".into(),
        json!({ "elevation": z.elevation.radians(), "windage": z.windage.radians() }),
    );
    let crossings = rifle
        .clone()
        .with_elevation(Angle::from_milliradians(3.0))
        .zero_ranges(Length::from_meters(1000.0), Length::from_meters(0.0))?;
    out.insert(
        "zeroRanges".into(),
        json!(crossings.iter().map(|r| r.meters()).collect::<Vec<_>>()),
    );
    let crossings = rifle
        .clone()
        .with_elevation(Angle::from_milliradians(3.0))
        .zero_ranges(Length::from_meters(600.0), Length::from_meters(0.1))?;
    out.insert(
        "zeroRangesOffset".into(),
        json!(crossings.iter().map(|r| r.meters()).collect::<Vec<_>>()),
    );
    let lead = rifle.lead(
        Length::from_meters(500.0),
        Velocity::from_meters_per_second(3.0),
    )?;
    out.insert(
        "lead".into(),
        json!({
            "windage": lead.windage.radians(),
            "angle": lead.angle.radians(),
            "distance": lead.distance.meters(),
            "timeOfFlight": lead.time_of_flight.seconds(),
        }),
    );

    // Atmosphere evaluation.
    let air = |a: &dyn Atmosphere, z: f64| -> Result<Value, Error> {
        let air = a.air_at(Length::from_meters(z))?;
        Ok(json!({
            "density": air.density.kilograms_per_cubic_meter(),
            "speedOfSound": air.speed_of_sound.meters_per_second(),
            "temperature": air.temperature.kelvin(),
        }))
    };
    let site = SiteAtmosphere::new(SiteConditions::new(
        Length::from_meters(500.0),
        Pressure::from_pascals(95_000.0),
        Temperature::from_kelvin(295.0),
        Humidity::Relative(0.8),
    ))?;
    out.insert(
        "air".into(),
        json!({
            "standard": air(&StandardAtmosphere::new(), 2000.0)?,
            "site": air(&site, 1200.0)?,
            "metro": air(&ArmyStandardMetro::standard(), 300.0)?,
        }),
    );

    // Ballistic coefficient conversion and drag coefficient.
    let converted = convert_ballistic_coefficient(
        ArealDensity::from_kilograms_per_square_meter(300.0),
        &table(Interpolation::MonotoneCubic)?,
        &ConstantDrag::new(0.3)?,
        1.2,
    )?;
    out.insert(
        "convertedBallisticCoefficient".into(),
        json!(converted.kilograms_per_square_meter()),
    );
    out.insert(
        "dragCoefficient".into(),
        json!(table(Interpolation::MonotoneCubic)?.drag_coefficient(0.95)?),
    );

    // The built-in analytic drag functions: drag coefficients on both sides
    // of zone boundaries, and a trajectory with each.
    let mach = [0.0, 0.5, 0.8, 1.0, 1.0981, 1.1, 1.5, 2.4, 3.2];
    let g1_drag = [0.03]
        .iter()
        .chain(&mach[1..])
        .chain(&[4.0, 5.3])
        .map(|&m| G1Drag::new().drag_coefficient(m))
        .collect::<Result<Vec<_>, _>>()?;
    out.insert(
        "analyticDragCoefficients".into(),
        json!({
            "g1": g1_drag,
            "ingalls": mach
                .iter()
                .map(|&m| IngallsDrag::new().drag_coefficient(m))
                .collect::<Result<Vec<_>, _>>()?,
            "smallSphere": mach[1..]
                .iter()
                .chain(&[4.0])
                .map(|&m| SmallSphereDrag::new().drag_coefficient(m))
                .collect::<Result<Vec<_>, _>>()?,
        }),
    );
    let shot = Shot::new(
        Projectile::new(
            G1Drag::new(),
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.45))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(45.0));
    out.insert("g1Trajectory".into(), trajectory(&shot, &yards(100.0, 15))?);
    // The table-based standard drag functions: at the ends of their range,
    // at points and between points (including irregular spacings).
    let standard_mach = [
        0.0, 0.33, 0.7125, 0.9, 0.9625, 1.0, 1.0123, 1.45, 2.33, 4.1, 5.0,
    ];
    fn drag_coefficients<D: DragModel>(model: &D, mach: &[f64]) -> Result<Vec<f64>, Error> {
        mach.iter().map(|&m| model.drag_coefficient(m)).collect()
    }
    out.insert(
        "standardDragCoefficients".into(),
        json!({
            "g2": drag_coefficients(&G2Drag::new(), &standard_mach)?,
            "g5": drag_coefficients(&G5Drag::new(), &standard_mach)?,
            "g6": drag_coefficients(&G6Drag::new(), &standard_mach)?,
            "g7": drag_coefficients(&G7Drag::new(), &standard_mach)?,
            "g8": drag_coefficients(&G8Drag::new(), &standard_mach)?,
        }),
    );
    let shot = Shot::new(
        Projectile::new(
            G7Drag::new(),
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.25))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(40.0));
    out.insert("g7Trajectory".into(), trajectory(&shot, &yards(100.0, 12))?);
    let shot = Shot::new(
        Projectile::new(
            IngallsDrag::new(),
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.3))?,
        ),
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(60.0));
    out.insert(
        "ingallsTrajectory".into(),
        trajectory(&shot, &yards(100.0, 15))?,
    );
    let shot = Shot::new(
        Projectile::new(
            SmallSphereDrag::new(),
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.107))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(1500.0),
    )
    .with_elevation(Angle::from_moa(30.0));
    out.insert(
        "smallSphereTrajectory".into(),
        trajectory(&shot, &yards(50.0, 6))?,
    );

    // Muzzle velocity from propellant temperature.
    let linear = MuzzleVelocity::linear(
        Velocity::from_feet_per_second(2800.0),
        Temperature::from_fahrenheit(59.0),
        TemperatureSensitivity::from_feet_per_second_per_fahrenheit(1.2),
    )?;
    let tabulated = MuzzleVelocity::table(&[
        (
            Temperature::from_celsius(-10.0),
            Velocity::from_meters_per_second(830.0),
        ),
        (
            Temperature::from_celsius(20.0),
            Velocity::from_meters_per_second(850.0),
        ),
        (
            Temperature::from_celsius(40.0),
            Velocity::from_meters_per_second(866.0),
        ),
    ])?;
    out.insert(
        "muzzleVelocity".into(),
        json!({
            "linear": linear.at(Temperature::from_fahrenheit(90.0))?.meters_per_second(),
            "table": tabulated.at(Temperature::from_celsius(30.0))?.meters_per_second(),
        }),
    );

    analysis_scenarios(&mut out)?;

    println!("{}", Value::Object(out));
    Ok(())
}

fn truing_json(fit: &TruingResult) -> Value {
    let parameters: Vec<Value> = fit
        .parameters
        .iter()
        .map(|p| match p {
            Parameter::MuzzleVelocity => json!({ "kind": "muzzleVelocity" }),
            Parameter::BallisticCoefficientScale => json!({ "kind": "ballisticCoefficientScale" }),
            Parameter::DragCorrection { mach } => json!({ "kind": "dragCorrection", "mach": mach }),
            _ => json!({ "kind": "other" }),
        })
        .collect();
    let estimates: Vec<Value> = fit
        .estimates()
        .iter()
        .map(|e| {
            let (value, standard_error, lower, upper) = match *e {
                ParameterEstimate::MuzzleVelocity(v) => (
                    v.value.meters_per_second(),
                    v.standard_error.meters_per_second(),
                    v.lower.meters_per_second(),
                    v.upper.meters_per_second(),
                ),
                ParameterEstimate::BallisticCoefficientScale(k) => {
                    (k.value, k.standard_error, k.lower, k.upper)
                }
                ParameterEstimate::DragCorrection { estimate: d, .. } => {
                    (d.value, d.standard_error, d.lower, d.upper)
                }
                _ => (f64::NAN, f64::NAN, f64::NAN, f64::NAN),
            };
            json!({
                "value": value,
                "standardError": standard_error,
                "lower": lower,
                "upper": upper,
            })
        })
        .collect();
    json!({
        "parameters": parameters,
        "estimates": estimates,
        "correlation": fit.correlation,
        "chiSquared": fit.chi_squared,
        "degreesOfFreedom": fit.degrees_of_freedom,
        "uncertaintyScale": fit.uncertainty_scale,
        "confidenceLevel": fit.confidence_level,
        "conditionNumber": fit.condition_number,
        "residuals": fit.residuals,
        "iterations": fit.iterations,
    })
}

fn input_name(input: Input) -> &'static str {
    match input {
        Input::MuzzleVelocity => "muzzleVelocity",
        Input::BallisticCoefficientScale => "ballisticCoefficientScale",
        Input::WindDownrange => "windDownrange",
        Input::WindVertical => "windVertical",
        Input::WindCrossrange => "windCrossrange",
        Input::Temperature => "temperature",
        Input::Pressure => "pressure",
        Input::RelativeHumidity => "relativeHumidity",
        Input::Elevation => "elevation",
        Input::Windage => "windage",
        Input::Cant => "cant",
        Input::Range => "range",
        _ => "other",
    }
}

fn impact_json(i: &Impact) -> Value {
    json!({ "height": i.height.meters(), "windage": i.windage.meters() })
}

/// Truing and uncertainty analysis. The observations are fixed synthetic
/// numbers; the Monte Carlo generator is ChaCha20 seeded with 42, as the
/// WebAssembly binding seeds it.
fn analysis_scenarios(out: &mut Map<String, Value>) -> Result<(), Error> {
    let truing_shot = Shot::new(
        Projectile::new(
            table(Interpolation::MonotoneCubic)?,
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(210.0))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(850.0),
    )
    .with_sight_height(Length::from_meters(0.05))
    .with_elevation(Angle::from_milliradians(2.5));
    let m = Length::from_meters;
    let mps = Velocity::from_meters_per_second;
    let observations = [
        Observation::height(m(100.0), m(0.129), m(0.005)),
        Observation::height(m(200.0), m(0.145), m(0.005)),
        Observation::height(m(300.0), m(-0.012), m(0.005)),
        Observation::height(m(400.0), m(-0.386), m(0.005)),
        Observation::height(m(500.0), m(-0.988), m(0.005)),
        Observation::velocity(m(50.0), mps(815.6), mps(1.0)),
        Observation::velocity(m(400.0), mps(640.1), mps(1.0)),
        Observation::time_of_flight(
            m(500.0),
            Time::from_seconds(0.7072),
            Time::from_seconds(0.0005),
        ),
    ];
    let configurations = [Configuration::new(&truing_shot, &observations)];
    let fit = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&configurations)?;
    out.insert("truing".into(), truing_json(&fit));
    let fit = Truing::new()
        .with_muzzle_velocity(true)
        .with_drag_correction(&[1.4, 2.0, 2.6])
        .with_observation_uncertainty(ObservationUncertainty::RelativeOnly)
        .with_confidence_level(0.9)
        .fit(&configurations)?;
    out.insert("truingDrag".into(), truing_json(&fit));
    let fit = ballistic_coefficient_from_velocities(
        &truing_shot,
        (m(0.0), mps(842.0)),
        (m(400.0), mps(640.1)),
        mps(1.5),
    )?;
    out.insert("velocityPair".into(), truing_json(&fit));

    let analysis_shot = Shot::new(
        Projectile::new(
            table(Interpolation::MonotoneCubic)?,
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(210.0))?,
        ),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(850.0),
    )
    .with_sight_height(Length::from_meters(0.05))
    .with_elevation(Angle::from_milliradians(2.5))
    .with_wind(Wind::new(mps(0.0), mps(0.0), mps(2.0)));
    let inputs = UncertainInputs::new()
        .with_muzzle_velocity(Distribution::normal(mps(850.0), mps(4.0)))
        .with_ballistic_coefficient_scale(Distribution::uniform(0.97, 1.03))
        .with_wind_downrange(Distribution::normal(mps(0.0), mps(1.0)))
        .with_wind_vertical(Distribution::uniform(mps(-0.5), mps(0.5)))
        .with_wind_crossrange(Distribution::normal(mps(0.0), mps(1.5)))
        .with_temperature(Distribution::normal(
            Temperature::from_kelvin(290.0),
            Temperature::from_kelvin(2.0),
        ))
        .with_pressure(Distribution::normal(
            Pressure::from_pascals(95_000.0),
            Pressure::from_pascals(300.0),
        ))
        .with_relative_humidity(Distribution::uniform(0.3, 0.7))
        .with_elevation(Distribution::normal(
            Angle::from_radians(0.0),
            Angle::from_radians(1e-4),
        ))
        .with_windage(Distribution::normal(
            Angle::from_radians(0.0),
            Angle::from_radians(1e-4),
        ))
        .with_cant(Distribution::uniform(
            Angle::from_radians(-0.02),
            Angle::from_radians(0.02),
        ))
        .with_range(Distribution::normal(m(400.0), m(2.0)));
    let target = Target::new(
        m(400.0),
        TargetShape::Rectangle {
            width: m(0.5),
            height: m(0.6),
        },
    )
    .with_center(m(-0.35), m(0.1));
    let site = SiteConditions::new(
        m(600.0),
        Pressure::from_pascals(95_000.0),
        Temperature::from_kelvin(290.0),
        Humidity::Relative(0.5),
    );
    let analysis = UncertaintyAnalysis::new(&analysis_shot, target, inputs)
        .with_site_conditions(site)
        .with_confidence_level(0.9);
    let mut rng = ChaCha20Rng::seed_from_u64(42);
    let mc = analysis.monte_carlo(64, &mut || rng.next_u64())?;
    let p = mc.hit_probability;
    let percentiles: Vec<Value> = [0.05, 0.5, 0.95]
        .iter()
        .map(|&q| {
            let i = mc.percentile(q)?;
            Ok(json!({ "quantile": q, "height": i.height.meters(), "windage": i.windage.meters() }))
        })
        .collect::<Result<_, Error>>()?;
    out.insert(
        "monteCarlo".into(),
        json!({
            "impacts": mc.impacts.iter().map(impact_json).collect::<Vec<_>>(),
            "mean": impact_json(&mc.mean),
            "covariance": mc.covariance.map(|row| row.map(|c| c.square_meters())),
            "hitProbability": {
                "hits": p.hits,
                "samples": p.samples,
                "estimate": p.estimate,
                "clopperPearson": [p.clopper_pearson.0, p.clopper_pearson.1],
                "wilson": [p.wilson.0, p.wilson.1],
                "confidenceLevel": p.confidence_level,
            },
            "percentiles": percentiles,
        }),
    );
    let sensitivities: Vec<Value> = analysis
        .sensitivities()?
        .iter()
        .map(|s| {
            let mut row = Map::new();
            row.insert("input".into(), json!(input_name(s.input)));
            row.insert("mean".into(), json!(s.mean.si_value()));
            row.insert(
                "standardDeviation".into(),
                json!(s.standard_deviation.si_value()),
            );
            row.insert(
                "heightPerStandardDeviation".into(),
                json!(s.height_per_standard_deviation.meters()),
            );
            row.insert(
                "windagePerStandardDeviation".into(),
                json!(s.windage_per_standard_deviation.meters()),
            );
            if let Some(e) = s.height_elasticity {
                row.insert("heightElasticity".into(), json!(e));
            }
            if let Some(e) = s.windage_elasticity {
                row.insert("windageElasticity".into(), json!(e));
            }
            Value::Object(row)
        })
        .collect();
    out.insert("sensitivities".into(), Value::Array(sensitivities));
    let budget = analysis.error_budget()?;
    out.insert(
        "errorBudget".into(),
        json!({
            "contributions": budget.contributions.iter().map(|c| json!({
                "input": input_name(c.input),
                "heightVariance": c.height_variance.square_meters(),
                "windageVariance": c.windage_variance.square_meters(),
                "total": c.total.square_meters(),
                "fraction": c.fraction,
            })).collect::<Vec<_>>(),
            "heightVariance": budget.height_variance.square_meters(),
            "windageVariance": budget.windage_variance.square_meters(),
        }),
    );
    out.insert(
        "nominalImpact".into(),
        impact_json(&analysis.nominal_impact()?),
    );
    Ok(())
}

fn estimate_json(estimate: &DragEstimate) -> Value {
    json!({
        "components": estimate.components().iter().map(|c| json!({
            "mach": c.mach,
            "total": c.total,
            "head": c.head,
            "skinFriction": c.skin_friction,
            "rotatingBand": c.rotating_band,
            "boattail": c.boattail,
            "base": c.base,
            "basePressureRatio": c.base_pressure_ratio,
        })).collect::<Vec<_>>(),
        "warnings": estimate.warnings().iter().map(|w| match w {
            DragEstimateWarning::NoseTooShortOrBlunt => "noseTooShortOrBlunt",
            DragEstimateWarning::BoattailTooLongOrSteep => "boattailTooLongOrSteep",
            _ => "other",
        }).collect::<Vec<_>>(),
        "unverifiedMachBand": [estimate.unverified_mach_band().0, estimate.unverified_mach_band().1],
    })
}
