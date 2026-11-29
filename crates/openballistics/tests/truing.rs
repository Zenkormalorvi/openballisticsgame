// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Tests of truing. The observations are synthetic: computed by the solver
//! from a known truth (muzzle velocity, ballistic-coefficient scale, drag
//! corrections), with seeded Gaussian noise where stated. Expected values
//! are that known truth; the coverage test's acceptance band is computed
//! exactly from the binomial distribution here; nothing is taken from the
//! fit's own output.

mod support;

use openballistics::Error;
use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::{CorrectedDrag, DragModel, DragTable};
use openballistics::statistics::normal_deviate;
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Model, Projectile, Shot, YawOfRepose,
};
use openballistics::truing::{
    Configuration, Measurement, Observation, ObservationUncertainty, Parameter, ParameterEstimate,
    Truing, ballistic_coefficient_from_velocities,
};
use openballistics::units::{Angle, AngularVelocity, ArealDensity, Length, Time, Velocity};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

/// An arbitrary smooth drag curve (not a published drag function).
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

const NOMINAL_VELOCITY: f64 = 850.0;
const NOMINAL_BC: f64 = 210.0;

const TRUE_VELOCITY: f64 = 838.0;
const TRUE_SCALE: f64 = 1.04;
const KNOTS: [f64; 3] = [1.4, 2.0, 2.6];
const TRUE_CORRECTIONS: [f64; 3] = [0.04, -0.03, 0.02];

fn tight() -> Integrator {
    Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-13)
            .with_position(Length::from_meters(1e-12))
            .with_velocity(Velocity::from_meters_per_second(1e-12))
            .with_spin(AngularVelocity::from_radians_per_second(1e-12)),
    )
}

fn table() -> DragTable {
    DragTable::new(&DRAG_POINTS).unwrap()
}

fn bc() -> BallisticCoefficient {
    BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(NOMINAL_BC)).unwrap()
}

/// The shot as the shooter describes it before truing.
fn nominal_shot(velocity: f64) -> Shot<DragTable, StandardAtmosphere> {
    Shot::new(
        Projectile::new(table(), bc()),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(velocity),
    )
    .with_sight_height(Length::from_meters(0.05))
    .with_elevation(Angle::from_milliradians(2.5))
}

/// The true shot: the truth's muzzle velocity, scaled ballistic
/// coefficient and drag curve.
fn true_shot<D: DragModel>(drag: D, scale: f64) -> Shot<D, StandardAtmosphere> {
    Shot::new(
        Projectile::new(drag, bc().scaled(scale).unwrap()),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(TRUE_VELOCITY),
    )
    .with_sight_height(Length::from_meters(0.05))
    .with_elevation(Angle::from_milliradians(2.5))
    .with_integrator(tight())
}

const HEIGHT_SIGMA: f64 = 0.005;
const VELOCITY_SIGMA: f64 = 1.0;
const TIME_SIGMA: f64 = 0.0005;

/// Observations of the true shot: heights every 100 m to 600 m, velocities
/// at 50 m and 500 m, time of flight at 600 m. `noise` adds normal errors
/// of the stated uncertainties.
fn observe<D: DragModel>(
    shot: &Shot<D, StandardAtmosphere>,
    mut noise: Option<&mut ChaCha20Rng>,
) -> Vec<Observation> {
    let ranges: Vec<Length> = [50.0, 100.0, 200.0, 300.0, 400.0, 500.0, 600.0]
        .iter()
        .map(|&r| Length::from_meters(r))
        .collect();
    let table = shot.trajectory(&ranges).unwrap();
    let mut e = |sigma: f64| match noise.as_deref_mut() {
        Some(rng) => sigma * normal_deviate(&mut || rng.next_u64()),
        None => 0.0,
    };
    let mut observations = Vec::new();
    for p in &table[1..] {
        observations.push(Observation::height(
            p.range,
            Length::from_meters(p.height_above_line_of_sight.meters() + e(HEIGHT_SIGMA)),
            Length::from_meters(HEIGHT_SIGMA),
        ));
    }
    for p in [&table[0], &table[5]] {
        observations.push(Observation::velocity(
            p.range,
            Velocity::from_meters_per_second(p.velocity.meters_per_second() + e(VELOCITY_SIGMA)),
            Velocity::from_meters_per_second(VELOCITY_SIGMA),
        ));
    }
    let last = &table[6];
    observations.push(Observation::time_of_flight(
        last.range,
        Time::from_seconds(last.time.seconds() + e(TIME_SIGMA)),
        Time::from_seconds(TIME_SIGMA),
    ));
    observations
}

fn corrections() -> Vec<(f64, f64)> {
    KNOTS.iter().copied().zip(TRUE_CORRECTIONS).collect()
}

fn relative(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

#[test]
fn noise_free_data_recover_muzzle_velocity_and_ballistic_coefficient() {
    let truth = true_shot(table(), TRUE_SCALE);
    let observations = observe(&truth, None);
    let shot = nominal_shot(NOMINAL_VELOCITY);
    let fit = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&[Configuration::new(&shot, &observations)])
        .unwrap();
    let v = fit.muzzle_velocity().unwrap().value.meters_per_second();
    let k = fit.ballistic_coefficient_scale().unwrap().value;
    assert!(relative(v, TRUE_VELOCITY) <= 1e-8, "V₀ = {v}");
    assert!(relative(k, TRUE_SCALE) <= 1e-8, "k = {k}");
    assert!(fit.chi_squared < 1e-6);
    assert_eq!(fit.degrees_of_freedom, observations.len() - 2);
    // The fitted ballistic coefficient is the nominal one scaled.
    let fitted = fit.ballistic_coefficient(&bc()).unwrap();
    let (_, c) = fitted.bands().next().unwrap();
    assert!(relative(c.kilograms_per_square_meter(), NOMINAL_BC * TRUE_SCALE) <= 1e-8);
}

#[test]
fn noise_free_data_recover_drag_corrections() {
    let truth = true_shot(CorrectedDrag::new(table(), &corrections()).unwrap(), 1.0);
    let observations = observe(&truth, None);
    let shot = nominal_shot(NOMINAL_VELOCITY);
    let fit = Truing::new()
        .with_muzzle_velocity(true)
        .with_drag_correction(&KNOTS)
        .fit(&[Configuration::new(&shot, &observations)])
        .unwrap();
    let v = fit.muzzle_velocity().unwrap().value.meters_per_second();
    assert!(relative(v, TRUE_VELOCITY) <= 1e-8, "V₀ = {v}");
    // A correction is recovered when the drag factor 1 + δ is, to 10⁻⁸
    // relative (δ itself may be near zero; 1 + δ is its scale in the fit).
    for ((mach, estimate), truth) in fit.drag_corrections().iter().zip(TRUE_CORRECTIONS) {
        assert!(
            relative(1.0 + estimate.value, 1.0 + truth) <= 1e-8,
            "δ({mach}) = {}, truth {truth}",
            estimate.value
        );
    }
    let corrected = fit.corrected_drag(table()).unwrap();
    let cd = corrected.drag_coefficient(2.0).unwrap();
    assert!(relative(cd, 0.32 * (1.0 + TRUE_CORRECTIONS[1])) <= 1e-8);
}

/// The coverage test's acceptance band: the smallest `lo` and largest `hi`
/// with P(X < lo) ≤ 0.0005 and P(X > hi) ≤ 0.0005 for X ~ Bin(n, p), by
/// exact summation of the probability mass function (in logarithms).
fn binomial_band(n: u64, p: f64) -> (u64, u64) {
    let ln_pmf = |k: u64| {
        let mut ln_choose = 0.0_f64;
        for j in 1..=k {
            ln_choose += ((n - j + 1) as f64).ln() - (j as f64).ln();
        }
        ln_choose + k as f64 * p.ln() + (n - k) as f64 * (1.0 - p).ln()
    };
    let pmf: Vec<f64> = (0..=n).map(|k| ln_pmf(k).exp()).collect();
    let mut lo = 0;
    let mut below = 0.0;
    while below + pmf[lo as usize] <= 0.0005 {
        below += pmf[lo as usize];
        lo += 1;
    }
    let mut hi = n;
    let mut above = 0.0;
    while above + pmf[hi as usize] <= 0.0005 {
        above += pmf[hi as usize];
        hi -= 1;
    }
    (lo, hi)
}

/// Fits `datasets` noisy datasets and counts how often each parameter's
/// 95 % interval covers the truth.
fn coverage(uncertainty: ObservationUncertainty, seed: u64, datasets: usize) -> (usize, usize) {
    let truth = true_shot(table(), TRUE_SCALE);
    // Starting at the truth only saves iterations; the solution does not
    // depend on the start.
    let shot = nominal_shot(TRUE_VELOCITY);
    let truing = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .with_observation_uncertainty(uncertainty);
    let mut rng = ChaCha20Rng::seed_from_u64(seed);
    let (mut velocity, mut scale) = (0, 0);
    for _ in 0..datasets {
        let observations = observe(&truth, Some(&mut rng));
        let fit = truing
            .fit(&[Configuration::new(&shot, &observations)])
            .unwrap();
        let v = fit.muzzle_velocity().unwrap();
        let k = fit.ballistic_coefficient_scale().unwrap();
        if v.lower.meters_per_second() <= TRUE_VELOCITY
            && TRUE_VELOCITY <= v.upper.meters_per_second()
        {
            velocity += 1;
        }
        if k.lower <= TRUE_SCALE && TRUE_SCALE <= k.upper {
            scale += 1;
        }
    }
    (velocity, scale)
}

/// 400 independent noisy datasets: the fraction of 95 % intervals that
/// cover the truth must lie in the binomial 99.9 % acceptance band for
/// p = 0.95, n = 400. The noise (5 mm, 1 m/s, 0.5 ms) is small enough that
/// the predictions are linear in the parameters over a few standard
/// errors, where the linearised intervals are exact.
#[test]
fn confidence_intervals_cover_the_truth_at_the_stated_rate() {
    let (lo, hi) = binomial_band(400, 0.95);
    for (uncertainty, seed) in [
        (ObservationUncertainty::Known, 1),
        (ObservationUncertainty::RelativeOnly, 2),
    ] {
        let (velocity, scale) = coverage(uncertainty, seed, 400);
        eprintln!(
            "{uncertainty:?}: coverage {velocity}/400 (V₀), {scale}/400 (k_C), band [{lo}, {hi}]"
        );
        for (name, covered) in [("muzzle velocity", velocity), ("scale", scale)] {
            assert!(
                (lo..=hi).contains(&(covered as u64)),
                "{uncertainty:?}: {name} covered {covered} of 400, band [{lo}, {hi}]"
            );
        }
    }
}

/// One noisy dataset: the truth lies within the 99.9 % intervals (a
/// 3.3-standard-error band, chosen before running), and the reduced χ² is
/// within its 99.9 % range for 9 − 4 = 5 degrees of freedom (χ² ≤ 20.5).
#[test]
fn noisy_data_recover_the_truth_within_the_intervals() {
    let truth = true_shot(CorrectedDrag::new(table(), &corrections()).unwrap(), 1.0);
    let mut rng = ChaCha20Rng::seed_from_u64(7);
    let observations = observe(&truth, Some(&mut rng));
    let shot = nominal_shot(NOMINAL_VELOCITY);
    let fit = Truing::new()
        .with_muzzle_velocity(true)
        .with_drag_correction(&KNOTS)
        .with_confidence_level(0.999)
        .fit(&[Configuration::new(&shot, &observations)])
        .unwrap();
    let truths = [
        TRUE_VELOCITY,
        TRUE_CORRECTIONS[0],
        TRUE_CORRECTIONS[1],
        TRUE_CORRECTIONS[2],
    ];
    for (estimate, t) in fit.estimates().iter().zip(truths) {
        let (name, lower, upper) = match *estimate {
            ParameterEstimate::MuzzleVelocity(v) => (
                "muzzle velocity",
                v.lower.meters_per_second(),
                v.upper.meters_per_second(),
            ),
            ParameterEstimate::DragCorrection { estimate, .. } => {
                ("drag correction", estimate.lower, estimate.upper)
            }
            _ => panic!("unexpected parameter {estimate:?}"),
        };
        assert!(
            lower <= t && t <= upper,
            "{name}: [{lower}, {upper}] misses {t}"
        );
    }
    assert!(fit.chi_squared <= 20.5, "χ² = {}", fit.chi_squared);
    assert_eq!(
        fit.parameters,
        vec![
            Parameter::MuzzleVelocity,
            Parameter::DragCorrection { mach: 1.4 },
            Parameter::DragCorrection { mach: 2.0 },
            Parameter::DragCorrection { mach: 2.6 },
        ]
    );
    for (i, row) in fit.correlation.iter().enumerate() {
        assert!((row[i] - 1.0).abs() < 1e-12);
    }
}

#[test]
fn several_configurations_share_the_parameters() {
    // Two aims (and a second, slower muzzle velocity: a colder day) with the
    // same projectile: the fitted V₀ is that of the first configuration and
    // the second keeps its 15 m/s difference.
    let truth_a = true_shot(table(), TRUE_SCALE);
    let truth_b = Shot::new(
        Projectile::new(table(), bc().scaled(TRUE_SCALE).unwrap()),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(TRUE_VELOCITY - 15.0),
    )
    .with_sight_height(Length::from_meters(0.05))
    .with_elevation(Angle::from_milliradians(6.0))
    .with_integrator(tight());
    let a = observe(&truth_a, None);
    let b: Vec<Observation> = observe(&truth_b, None)
        .into_iter()
        .filter(|o| matches!(o.measurement, Measurement::Height { .. }))
        .collect();
    let shot_a = nominal_shot(NOMINAL_VELOCITY);
    let shot_b =
        nominal_shot(NOMINAL_VELOCITY - 15.0).with_elevation(Angle::from_milliradians(6.0));
    let fit = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&[
            Configuration::new(&shot_a, &a),
            Configuration::new(&shot_b, &b),
        ])
        .unwrap();
    assert!(
        relative(
            fit.muzzle_velocity().unwrap().value.meters_per_second(),
            TRUE_VELOCITY
        ) <= 1e-8
    );
    assert!(relative(fit.ballistic_coefficient_scale().unwrap().value, TRUE_SCALE) <= 1e-8);
    assert_eq!(fit.residuals.len(), 2);
    assert_eq!(fit.residuals[1].len(), b.len());
}

#[test]
fn drops_at_one_distance_cannot_separate_velocity_and_ballistic_coefficient() {
    let truth = true_shot(table(), TRUE_SCALE);
    let h = truth.trajectory(&[Length::from_meters(300.0)]).unwrap()[0].height_above_line_of_sight;
    let observations: Vec<Observation> = (0..3)
        .map(|_| Observation::height(Length::from_meters(300.0), h, Length::from_meters(0.005)))
        .collect();
    let shot = nominal_shot(NOMINAL_VELOCITY);
    let result = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&[Configuration::new(&shot, &observations)]);
    assert!(
        matches!(result, Err(Error::ParametersNotIdentifiable { .. })),
        "{result:?}"
    );
    // A single observation is fewer than the two parameters.
    let result = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&[Configuration::new(&shot, &observations[..1])]);
    assert!(matches!(
        result,
        Err(Error::ParametersNotIdentifiable { index: 1, .. })
    ));
    // With the scale to be estimated, n must exceed p.
    let result = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .with_observation_uncertainty(ObservationUncertainty::RelativeOnly)
        .fit(&[Configuration::new(&shot, &observations[..2])]);
    assert!(matches!(
        result,
        Err(Error::ParametersNotIdentifiable { .. })
    ));
}

#[test]
fn a_knot_outside_the_flown_mach_range_is_refused() {
    // The flight spans about Mach 2.5 to 1.6: the knot at Mach 0.5 has
    // intervals [0.5, 1.0] on its side only, never reached.
    let truth = true_shot(table(), 1.0);
    let observations = observe(&truth, None);
    let shot = nominal_shot(NOMINAL_VELOCITY);
    let result = Truing::new()
        .with_muzzle_velocity(true)
        .with_drag_correction(&[0.5, 1.0, 2.0, 2.6])
        .fit(&[Configuration::new(&shot, &observations)]);
    assert!(
        matches!(
            result,
            Err(Error::ParametersNotIdentifiable {
                parameter: "drag correction",
                index: 1,
                ..
            })
        ),
        "{result:?}"
    );
}

#[test]
fn a_ballistic_coefficient_scale_with_drag_corrections_spanning_the_flight_is_refused() {
    // A uniform δ has the same effect as a change of k_C: the hat functions
    // of the knots sum to one across the flight.
    let truth = true_shot(table(), 1.0);
    let observations = observe(&truth, None);
    let shot = nominal_shot(NOMINAL_VELOCITY);
    let result = Truing::new()
        .with_ballistic_coefficient_scale(true)
        .with_drag_correction(&[1.4, 2.6])
        .fit(&[Configuration::new(&shot, &observations)]);
    assert!(
        matches!(result, Err(Error::ParametersNotIdentifiable { .. })),
        "{result:?}"
    );
}

#[test]
fn knots_must_span_the_flight() {
    let truth = true_shot(table(), 1.0);
    let observations = observe(&truth, None);
    let shot = nominal_shot(NOMINAL_VELOCITY);
    let result = Truing::new()
        .with_muzzle_velocity(true)
        .with_drag_correction(&[1.8, 2.6])
        .fit(&[Configuration::new(&shot, &observations)]);
    assert!(
        matches!(result, Err(Error::DragCorrectionOutOfRange { .. })),
        "{result:?}"
    );
}

#[test]
fn ballistic_coefficient_from_two_velocities() {
    let truth = true_shot(table(), TRUE_SCALE);
    let table = truth
        .trajectory(&[Length::from_meters(0.0), Length::from_meters(400.0)])
        .unwrap();
    let shot = nominal_shot(NOMINAL_VELOCITY);
    let sigma = Velocity::from_meters_per_second(1.0);
    let fit = ballistic_coefficient_from_velocities(
        &shot,
        (Length::from_meters(0.0), table[0].velocity),
        (Length::from_meters(400.0), table[1].velocity),
        sigma,
    )
    .unwrap();
    let v = fit.muzzle_velocity().unwrap();
    assert!(relative(v.value.meters_per_second(), TRUE_VELOCITY) <= 1e-8);
    // The muzzle reading determines V₀ alone: its standard error is σ.
    assert!(relative(v.standard_error.meters_per_second(), 1.0) <= 1e-4);
    assert!(relative(fit.ballistic_coefficient_scale().unwrap().value, TRUE_SCALE) <= 1e-8);
    assert_eq!(fit.degrees_of_freedom, 0);
}

#[test]
fn modified_point_mass_shots_are_trued_with_their_own_model() {
    // The .308 in bullet of the support data in the modified point-mass
    // model: drops and drift from that model are fitted by that model.
    let mass = openballistics::units::Mass::from_grains(168.0);
    let spin = support::modified_point_mass_properties(mass, support::twist());
    let make = |velocity: f64, scale: f64| {
        let projectile = Projectile::from_mass_and_diameter(
            support::drag_table(),
            mass,
            support::diameter(),
            1.0,
        )
        .unwrap();
        let bc = projectile.ballistic_coefficient().scaled(scale).unwrap();
        Shot::new(
            Projectile::new(support::drag_table(), bc).with_spin(spin.clone()),
            StandardAtmosphere::new(),
            Velocity::from_meters_per_second(velocity),
        )
        .with_elevation(Angle::from_milliradians(4.0))
        .with_model(Model::ModifiedPointMass {
            yaw_of_repose: YawOfRepose::LieskeReiter,
        })
    };
    let truth = make(790.0, 0.97).with_integrator(tight());
    let points = truth
        .trajectory(&[200.0, 400.0, 600.0].map(Length::from_meters))
        .unwrap();
    let mut observations = Vec::new();
    for p in &points {
        observations.push(Observation::height(
            p.range,
            p.height_above_line_of_sight,
            Length::from_meters(0.005),
        ));
        observations.push(Observation::windage(
            p.range,
            p.windage,
            Length::from_meters(0.005),
        ));
    }
    let shot = make(800.0, 1.0);
    let fit = Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&[Configuration::new(&shot, &observations)])
        .unwrap();
    assert!(
        relative(
            fit.muzzle_velocity().unwrap().value.meters_per_second(),
            790.0
        ) <= 1e-8
    );
    assert!(relative(fit.ballistic_coefficient_scale().unwrap().value, 0.97) <= 1e-8);
}

#[test]
fn invalid_settings_are_reported() {
    let shot = nominal_shot(NOMINAL_VELOCITY);
    let observations = observe(&true_shot(table(), 1.0), None);
    let configurations = [Configuration::new(&shot, &observations)];
    assert!(matches!(
        Truing::new().fit(&configurations),
        Err(Error::InvalidParameter { .. })
    ));
    assert!(matches!(
        Truing::new()
            .with_muzzle_velocity(true)
            .with_confidence_level(1.0)
            .fit(&configurations),
        Err(Error::InvalidParameter { .. })
    ));
    assert!(matches!(
        Truing::new()
            .with_drag_correction(&[2.0])
            .fit(&configurations),
        Err(Error::InvalidParameter { .. })
    ));
    let bad = [Observation::height(
        Length::from_meters(100.0),
        Length::from_meters(0.0),
        Length::from_meters(0.0),
    )];
    assert!(matches!(
        Truing::new()
            .with_muzzle_velocity(true)
            .fit(&[Configuration::new(&shot, &bad)]),
        Err(Error::InvalidParameter { .. })
    ));
    let none: [Configuration<'_, DragTable, StandardAtmosphere, openballistics::trajectory::Wind>;
        0] = [];
    assert!(matches!(
        Truing::new().with_muzzle_velocity(true).fit(&none),
        Err(Error::InvalidParameter { .. })
    ));
}

#[cfg(feature = "six-dof")]
#[test]
fn six_degree_of_freedom_shots_are_trued_with_their_own_model() {
    use openballistics::stability::CoefficientTable;
    use openballistics::trajectory::SixDofLaunch;
    // The .308 in bullet of the support data, flown by the rigid-body
    // model to 200 m; the muzzle velocity is recovered from velocities and
    // heights computed by the same model.
    let mass = openballistics::units::Mass::from_grains(168.0);
    let zero = CoefficientTable::new(&[(0.0, 0.0), (2.5, 0.0)]).unwrap();
    let spin = support::modified_point_mass_properties(mass, support::twist())
        .with_pitch_damping_force(zero);
    let make = |velocity: f64| {
        Shot::new(
            Projectile::from_mass_and_diameter(
                support::drag_table(),
                mass,
                support::diameter(),
                1.0,
            )
            .unwrap()
            .with_spin(spin.clone()),
            StandardAtmosphere::new(),
            Velocity::from_meters_per_second(velocity),
        )
        .with_elevation(Angle::from_milliradians(2.0))
        .with_model(Model::SixDegreesOfFreedom(SixDofLaunch::default()))
    };
    let truth = make(790.0);
    let points = truth
        .trajectory(&[100.0, 200.0].map(Length::from_meters))
        .unwrap();
    let observations: Vec<Observation> = points
        .iter()
        .flat_map(|p| {
            [
                Observation::velocity(p.range, p.velocity, Velocity::from_meters_per_second(1.0)),
                Observation::height(
                    p.range,
                    p.height_above_line_of_sight,
                    Length::from_meters(0.005),
                ),
            ]
        })
        .collect();
    let shot = make(800.0);
    let fit = Truing::new()
        .with_muzzle_velocity(true)
        .with_integrator(Integrator::default())
        .fit(&[Configuration::new(&shot, &observations)])
        .unwrap();
    // The data come from the shot's default integrator (relative 10⁻¹⁰);
    // the fit uses the same, so the truth is recovered to the level of the
    // integration error, far below the 1 m/s of a chronograph.
    let v = fit.muzzle_velocity().unwrap().value.meters_per_second();
    assert!(relative(v, 790.0) <= 1e-7, "V₀ = {v}");
}

/// With relative uncertainties only, the common scale of the σ is
/// arbitrary: multiplying every σ by 10⁴ or 10⁻⁴ must leave the estimates
/// and the reported standard errors unchanged (to 10⁻⁶ of a standard
/// error, well below the 10⁻³ SE stopping tolerance's effect after the
/// final Gauss–Newton step).
#[test]
fn relative_uncertainties_do_not_depend_on_their_scale() {
    let truth = true_shot(table(), TRUE_SCALE);
    let mut rng = ChaCha20Rng::seed_from_u64(3);
    let observations = observe(&truth, Some(&mut rng));
    let scaled = |factor: f64| -> Vec<Observation> {
        observations
            .iter()
            .map(|o| {
                let mut o = *o;
                o.measurement = match o.measurement {
                    Measurement::Height { value, uncertainty } => Measurement::Height {
                        value,
                        uncertainty: uncertainty * factor,
                    },
                    Measurement::Velocity { value, uncertainty } => Measurement::Velocity {
                        value,
                        uncertainty: uncertainty * factor,
                    },
                    Measurement::TimeOfFlight { value, uncertainty } => Measurement::TimeOfFlight {
                        value,
                        uncertainty: uncertainty * factor,
                    },
                    other => other,
                };
                o
            })
            .collect()
    };
    let shot = nominal_shot(NOMINAL_VELOCITY);
    let fit = |obs: &[Observation]| {
        Truing::new()
            .with_muzzle_velocity(true)
            .with_ballistic_coefficient_scale(true)
            .with_observation_uncertainty(ObservationUncertainty::RelativeOnly)
            .fit(&[Configuration::new(&shot, obs)])
            .unwrap()
    };
    let reference = fit(&observations);
    let rv = reference.muzzle_velocity().unwrap();
    let rk = reference.ballistic_coefficient_scale().unwrap();
    for factor in [1e4, 1e-4] {
        let other = fit(&scaled(factor));
        let v = other.muzzle_velocity().unwrap();
        let k = other.ballistic_coefficient_scale().unwrap();
        let se_v = rv.standard_error.meters_per_second();
        assert!(
            (v.value.meters_per_second() - rv.value.meters_per_second()).abs() <= 1e-6 * se_v,
            "×{factor}: V₀ {} vs {}",
            v.value.meters_per_second(),
            rv.value.meters_per_second()
        );
        assert!(
            (v.standard_error.meters_per_second() - se_v).abs() <= 1e-6 * se_v,
            "×{factor}: SE {} vs {se_v}",
            v.standard_error.meters_per_second()
        );
        assert!((k.value - rk.value).abs() <= 1e-6 * rk.standard_error);
        assert!((k.standard_error - rk.standard_error).abs() <= 1e-6 * rk.standard_error);
    }
}
