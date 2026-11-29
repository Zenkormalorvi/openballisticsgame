// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

//! Tests of the uncertainty analysis. Expected values come from cases with
//! closed-form trajectories (vacuum, horizontal fire; straight-line flight
//! without gravity), whose exact moments and hit probabilities are computed
//! here by independent numerical quadrature over the input densities.
//! Statistical tolerances are three standard errors of the Monte Carlo
//! estimator, computed from the exact moments, or a 99.9 % confidence
//! interval, fixed before running; the seeds are fixed so the tests are
//! reproducible.

mod support;

use std::f64::consts::PI;

use openballistics::Error;
use openballistics::atmosphere::{Humidity, SiteConditions, StandardAtmosphere};
use openballistics::drag::{ConstantDrag, DragTable};
use openballistics::statistics::normal_cdf;
use openballistics::trajectory::{BallisticCoefficient, Model, Projectile, Shot, YawOfRepose};
use openballistics::uncertainty::{
    Distribution, Input, InputValue, Target, TargetShape, UncertainInputs, UncertaintyAnalysis,
};
use openballistics::units::{
    Acceleration, Angle, ArealDensity, Length, Pressure, Temperature, Velocity,
};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

const G: f64 = 9.806_65;
const R: f64 = 300.0;
const V: f64 = 800.0;

/// Adaptive Simpson quadrature (Richardson-corrected).
fn simpson(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tolerance: f64) -> f64 {
    #[allow(clippy::too_many_arguments)]
    fn step(
        f: &dyn Fn(f64) -> f64,
        a: f64,
        b: f64,
        fa: f64,
        fm: f64,
        fb: f64,
        whole: f64,
        tolerance: f64,
        depth: u32,
    ) -> f64 {
        let m = 0.5 * (a + b);
        let (lm, rm) = (0.5 * (a + m), 0.5 * (m + b));
        let (flm, frm) = (f(lm), f(rm));
        let left = (m - a) / 6.0 * (fa + 4.0 * flm + fm);
        let right = (b - m) / 6.0 * (fm + 4.0 * frm + fb);
        let delta = left + right - whole;
        if depth >= 40 || delta.abs() <= 15.0 * tolerance {
            return left + right + delta / 15.0;
        }
        step(f, a, m, fa, flm, fm, left, 0.5 * tolerance, depth + 1)
            + step(f, m, b, fm, frm, fb, right, 0.5 * tolerance, depth + 1)
    }
    let (fa, fb, fm) = (f(a), f(b), f(0.5 * (a + b)));
    let whole = (b - a) / 6.0 * (fa + 4.0 * fm + fb);
    step(f, a, b, fa, fm, fb, whole, tolerance, 0)
}

/// Composite Simpson's rule with `n` (even) panels, for a first estimate.
fn simpson_fixed(f: &dyn Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// Mean, variance and fourth central moment of y(X) for X ~ N(mu, sigma),
/// by adaptive quadrature over z = (x − mu)/sigma in [−12, 12], each to a
/// tolerance of 10⁻¹² relative to a first estimate of its size.
fn moments(y: &dyn Fn(f64) -> f64, mu: f64, sigma: f64) -> (f64, f64, f64) {
    let phi = |z: f64| (-0.5 * z * z).exp() / (2.0 * PI).sqrt();
    let integrate = |g: &dyn Fn(f64) -> f64| {
        let rough = simpson_fixed(g, -12.0, 12.0, 2000).abs();
        simpson(g, -12.0, 12.0, 1e-12 * rough)
    };
    let mean = integrate(&|z| y(mu + sigma * z) * phi(z));
    let var = integrate(&|z| (y(mu + sigma * z) - mean).powi(2) * phi(z));
    let m4 = integrate(&|z| (y(mu + sigma * z) - mean).powi(4) * phi(z));
    (mean, var, m4)
}

/// A projectile without drag (C_D = 0): the trajectory in a vacuum.
fn vacuum(velocity: f64) -> Shot<ConstantDrag, StandardAtmosphere> {
    Shot::new(
        Projectile::new(
            ConstantDrag::new(0.0).unwrap(),
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(300.0))
                .unwrap(),
        ),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(velocity),
    )
}

fn big_target(distance: f64) -> Target {
    Target::new(
        Length::from_meters(distance),
        TargetShape::Circle {
            radius: Length::from_meters(10.0),
        },
    )
}

fn source(seed: u64) -> ChaCha20Rng {
    ChaCha20Rng::seed_from_u64(seed)
}

/// Checks a Monte Carlo mean and variance against exact moments within
/// three standard errors: √(Var/N) for the mean, √((μ₄ − Var²)/N) for the
/// sample variance.
///
/// The bound was fixed before running. With about ten such 3-SE checks in
/// this file the chance that some correct implementation fails one is
/// about 3 %; the seeds are fixed, so each check's outcome is deterministic
/// and is never retried with another seed (the elevation-variance check on
/// seed 12 lands at −2.7 SE; 40 further seeds showed no bias, mean z 0.28
/// ± 0.16).
fn check_moments(name: &str, mean: f64, var: f64, exact: (f64, f64, f64), n: usize) {
    let (mu, v, m4) = exact;
    let se_mean = (v / n as f64).sqrt();
    let se_var = ((m4 - v * v) / n as f64).sqrt();
    eprintln!(
        "{name}: mean {mean} vs {mu} ({:.2} SE), variance {var} vs {v} ({:.2} SE)",
        (mean - mu) / se_mean,
        (var - v) / se_var
    );
    assert!((mean - mu).abs() <= 3.0 * se_mean, "{name}: mean");
    assert!((var - v).abs() <= 3.0 * se_var, "{name}: variance");
}

#[test]
fn muzzle_velocity_dispersion_in_vacuum_has_the_exact_moments() {
    // Horizontal fire in a vacuum: y = −g R²/(2V²), nonlinear in V.
    let shot = vacuum(V);
    let inputs = UncertainInputs::new().with_muzzle_velocity(Distribution::normal(
        Velocity::from_meters_per_second(V),
        Velocity::from_meters_per_second(10.0),
    ));
    let analysis = UncertaintyAnalysis::new(&shot, big_target(R), inputs);
    let n = 4000;
    let mut rng = source(11);
    let mc = analysis.monte_carlo(n, &mut || rng.next_u64()).unwrap();
    let exact = moments(&|v| -G * R * R / (2.0 * v * v), V, 10.0);
    check_moments(
        "muzzle velocity",
        mc.mean.height.meters(),
        mc.covariance[0][0].square_meters(),
        exact,
        n,
    );
    // No lateral motion at all: the windage variance ratio is undefined.
    assert!(mc.covariance[1][1].square_meters() == 0.0);
    let budget = analysis.error_budget().unwrap();
    let (height_ratio, windage_ratio) = budget.variance_ratio(&mc);
    assert!(height_ratio.is_some());
    assert_eq!(windage_ratio, None);
    // Sensitivity: dy/dV = g R²/V³, so 10 m/s moves the impact by
    // 10 g R²/V³; elasticity exactly −2 (y ∝ V⁻²).
    let s = analysis.sensitivities().unwrap();
    assert_eq!(s.len(), 1);
    assert_eq!(s[0].input, Input::MuzzleVelocity);
    assert_eq!(
        s[0].mean,
        InputValue::Velocity(Velocity::from_meters_per_second(V))
    );
    assert_eq!(
        s[0].standard_deviation,
        InputValue::Velocity(Velocity::from_meters_per_second(10.0))
    );
    let expected = 10.0 * G * R * R / V.powi(3);
    let got = s[0].height_per_standard_deviation.meters();
    assert!((got - expected).abs() <= 1e-6 * expected);
    assert!((s[0].height_elasticity.unwrap() + 2.0).abs() <= 1e-6);
    assert_eq!(s[0].windage_elasticity, None);
}

#[test]
fn elevation_error_gives_the_exact_moments_and_a_matching_error_budget() {
    // y(θ) = R tan θ − g R²/(2V² cos²θ) at the line-of-sight distance R; at
    // θ = 0, dy/dθ = R, so the linearised variance is R² σ_θ².
    let sigma = 0.5e-3;
    let shot = vacuum(V);
    let inputs = UncertainInputs::new().with_elevation(Distribution::normal(
        Angle::from_radians(0.0),
        Angle::from_radians(sigma),
    ));
    let analysis = UncertaintyAnalysis::new(&shot, big_target(R), inputs);
    let n = 4000;
    let mut rng = source(12);
    let mc = analysis.monte_carlo(n, &mut || rng.next_u64()).unwrap();
    let y = |t: f64| R * t.tan() - G * R * R / (2.0 * V * V * t.cos().powi(2));
    let exact = moments(&y, 0.0, sigma);
    check_moments(
        "elevation",
        mc.mean.height.meters(),
        mc.covariance[0][0].square_meters(),
        exact,
        n,
    );
    let budget = analysis.error_budget().unwrap();
    let linear = R * R * sigma * sigma;
    let height_variance = budget.height_variance.square_meters();
    assert!((height_variance - linear).abs() <= 1e-8 * linear);
    assert_eq!(budget.contributions.len(), 1);
    assert!((budget.contributions[0].fraction - 1.0).abs() <= 1e-15);
    // Against Monte Carlo: the sample variance has relative standard error
    // √((μ₄/Var² − 1)/N).
    let (_, v, m4) = exact;
    let rel_se = ((m4 / (v * v) - 1.0) / n as f64).sqrt();
    let ratio = budget.variance_ratio(&mc).0.unwrap();
    let sample = mc.covariance[0][0].square_meters();
    assert!((ratio - height_variance / sample).abs() <= 1e-15 * ratio);
    // ratio · Var/linear = Var/(sample variance) = 1/(1 + ε) with
    // |ε| ≤ 3 rel_se.
    let bound = 3.0 * rel_se / (1.0 - 3.0 * rel_se);
    assert!((ratio * v / linear - 1.0).abs() <= bound, "ratio {ratio}");
}

#[test]
fn uniform_range_uncertainty_gives_the_exact_mean() {
    // Range uniform on [a, b] in a vacuum: E[y] = −g E[R²]/(2V²) with
    // E[R²] = (b³ − a³)/(3(b − a)); Var from E[R⁴] = (b⁵ − a⁵)/(5(b − a)).
    let (a, b) = (290.0_f64, 310.0_f64);
    let shot = vacuum(V);
    let inputs = UncertainInputs::new().with_range(Distribution::uniform(
        Length::from_meters(a),
        Length::from_meters(b),
    ));
    let analysis = UncertaintyAnalysis::new(&shot, big_target(R), inputs);
    let n = 2000;
    let mut rng = source(13);
    let mc = analysis.monte_carlo(n, &mut || rng.next_u64()).unwrap();
    let k = -G / (2.0 * V * V);
    let er2 = (b.powi(3) - a.powi(3)) / (3.0 * (b - a));
    let er4 = (b.powi(5) - a.powi(5)) / (5.0 * (b - a));
    let mean = k * er2;
    let var = k * k * (er4 - er2 * er2);
    let se = (var / n as f64).sqrt();
    assert!((mc.mean.height.meters() - mean).abs() <= 3.0 * se);
    // Every sample lies within the range of y over [a, b].
    for i in &mc.impacts {
        let h = i.height.meters();
        assert!(h <= k * a * a + 1e-12 && h >= k * b * b - 1e-12);
    }
}

#[test]
fn hit_probability_matches_the_exact_probability() {
    // Straight-line flight (no drag, no gravity): with bore angles θv, θh
    // the impact at distance R is (R tan θv / cos θh, R tan θh). For a
    // circle of radius r the hit probability is
    // P = ∫ φ_σ(θh) [2Φ(atan T(θh)/σ) − 1] dθh over |tan θh| ≤ r/R, with
    // T = cos θh √((r/R)² − tan²θh), by quadrature here. For small angles
    // it approaches 1 − exp(−r²/(2σ²R²)).
    let (range, radius, sigma) = (100.0, 0.15, 1e-3);
    let shot = vacuum(V).with_gravity(Acceleration::from_meters_per_second_squared(0.0));
    let inputs = UncertainInputs::new()
        .with_elevation(Distribution::normal(
            Angle::from_radians(0.0),
            Angle::from_radians(sigma),
        ))
        .with_windage(Distribution::normal(
            Angle::from_radians(0.0),
            Angle::from_radians(sigma),
        ));
    let target = Target::new(
        Length::from_meters(range),
        TargetShape::Circle {
            radius: Length::from_meters(radius),
        },
    );
    let analysis = UncertaintyAnalysis::new(&shot, target, inputs).with_confidence_level(0.999);
    let n = 4000;
    let mut rng = source(14);
    let mc = analysis.monte_carlo(n, &mut || rng.next_u64()).unwrap();
    let q = radius / range;
    let theta_max = q.atan();
    let exact = simpson(
        &|th: f64| {
            let t = th.cos() * (q * q - th.tan().powi(2)).max(0.0).sqrt();
            let density = (-0.5 * (th / sigma).powi(2)).exp() / (sigma * (2.0 * PI).sqrt());
            density * (2.0 * normal_cdf(t.atan() / sigma) - 1.0)
        },
        -theta_max,
        theta_max,
        1e-14,
    );
    let rayleigh = 1.0 - (-(radius * radius) / (2.0 * (sigma * range).powi(2))).exp();
    assert!((exact - rayleigh).abs() < 1e-4, "{exact} vs {rayleigh}");
    let p = mc.hit_probability;
    eprintln!(
        "hit probability {} ({} of {}), exact {exact}, Clopper–Pearson {:?}, Wilson {:?}",
        p.estimate, p.hits, p.samples, p.clopper_pearson, p.wilson
    );
    assert_eq!(p.samples, n as u64);
    assert!(p.clopper_pearson.0 <= exact && exact <= p.clopper_pearson.1);
    assert!(p.wilson.0 <= exact && exact <= p.wilson.1);
    assert_eq!(p.interval(), p.clopper_pearson);
    // Rectangle: hits are counted against the rectangle's bounds.
    let rectangle = Target::new(
        Length::from_meters(range),
        TargetShape::Rectangle {
            width: Length::from_meters(0.2),
            height: Length::from_meters(0.4),
        },
    );
    let hits = mc
        .impacts
        .iter()
        .filter(|i| i.windage.meters().abs() <= 0.1 && i.height.meters().abs() <= 0.2)
        .count();
    assert!(mc.impacts.iter().filter(|i| rectangle.contains(i)).count() == hits);
}

#[test]
fn results_are_reproducible_for_a_seed() {
    let shot = vacuum(V);
    let inputs = UncertainInputs::new()
        .with_muzzle_velocity(Distribution::normal(
            Velocity::from_meters_per_second(V),
            Velocity::from_meters_per_second(5.0),
        ))
        .with_wind_crossrange(Distribution::uniform(
            Velocity::from_meters_per_second(-2.0),
            Velocity::from_meters_per_second(2.0),
        ))
        .with_cant(Distribution::normal(
            Angle::from_degrees(0.0),
            Angle::from_degrees(1.0),
        ));
    let analysis = UncertaintyAnalysis::new(&shot, big_target(R), inputs);
    let run = |seed| {
        let mut rng = source(seed);
        analysis.monte_carlo(50, &mut || rng.next_u64()).unwrap()
    };
    let a = run(5);
    let b = run(5);
    assert_eq!(a, b);
    for (x, y) in a.impacts.iter().zip(&b.impacts) {
        assert_eq!(x.height.meters().to_bits(), y.height.meters().to_bits());
    }
    assert_ne!(a, run(6));
    let p50 = a.percentile(0.5).unwrap();
    let mut heights: Vec<f64> = a.impacts.iter().map(|i| i.height.meters()).collect();
    heights.sort_by(f64::total_cmp);
    assert_eq!(p50.height.meters(), 0.5 * (heights[24] + heights[25]));
    assert_eq!(a.percentile(0.0).unwrap().height.meters(), heights[0]);
    assert_eq!(a.percentile(1.0).unwrap().height.meters(), heights[49]);
}

fn drag_shot() -> Shot<DragTable, StandardAtmosphere> {
    let projectile = Projectile::from_mass_and_diameter(
        support::drag_table(),
        openballistics::units::Mass::from_grains(168.0),
        support::diameter(),
        1.0,
    )
    .unwrap();
    Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(790.0),
    )
    .with_elevation(Angle::from_milliradians(3.0))
}

#[test]
fn error_budget_sums_and_matches_monte_carlo_in_a_near_linear_case() {
    // Small independent normal inputs: the impact is close to a linear
    // function of them, hence close to normal, and the sample variance has
    // relative standard error √(2/(N − 1)).
    let shot = drag_shot();
    let inputs = UncertainInputs::new()
        .with_muzzle_velocity(Distribution::normal(
            Velocity::from_meters_per_second(790.0),
            Velocity::from_meters_per_second(3.0),
        ))
        .with_ballistic_coefficient_scale(Distribution::normal(1.0, 0.01))
        .with_wind_crossrange(Distribution::normal(
            Velocity::from_meters_per_second(0.0),
            Velocity::from_meters_per_second(1.0),
        ))
        .with_elevation(Distribution::normal(
            Angle::from_radians(0.0),
            Angle::from_milliradians(0.1),
        ))
        .with_windage(Distribution::normal(
            Angle::from_radians(0.0),
            Angle::from_milliradians(0.1),
        ));
    let analysis = UncertaintyAnalysis::new(&shot, big_target(500.0), inputs);
    let budget = analysis.error_budget().unwrap();
    let sum_h: f64 = budget
        .contributions
        .iter()
        .map(|c| c.height_variance.square_meters())
        .sum();
    let sum_w: f64 = budget
        .contributions
        .iter()
        .map(|c| c.windage_variance.square_meters())
        .sum();
    assert!((sum_h - budget.height_variance.square_meters()).abs() <= 1e-15 * sum_h);
    assert!((sum_w - budget.windage_variance.square_meters()).abs() <= 1e-15 * sum_w);
    let fractions: f64 = budget.contributions.iter().map(|c| c.fraction).sum();
    assert!((fractions - 1.0).abs() <= 1e-14);
    for pair in budget.contributions.windows(2) {
        assert!(pair[0].total >= pair[1].total);
    }
    let n = 1000;
    let mut rng = source(15);
    let mc = analysis.monte_carlo(n, &mut || rng.next_u64()).unwrap();
    let (rh, rw) = budget.variance_ratio(&mc);
    let (rh, rw) = (rh.unwrap(), rw.unwrap());
    let tolerance = 3.0 * (2.0 / (n - 1) as f64).sqrt();
    eprintln!("variance ratios: height {rh}, windage {rw} (tolerance {tolerance})");
    assert!((rh - 1.0).abs() <= tolerance, "height ratio {rh}");
    assert!((rw - 1.0).abs() <= tolerance, "windage ratio {rw}");
}

#[test]
fn analyses_use_the_shots_own_model() {
    let mass = openballistics::units::Mass::from_grains(168.0);
    let shot = drag_shot().with_model(Model::ModifiedPointMass {
        yaw_of_repose: YawOfRepose::LieskeReiter,
    });
    let projectile = shot
        .projectile()
        .clone()
        .with_spin(support::modified_point_mass_properties(
            mass,
            support::twist(),
        ));
    let shot = Shot::new(
        projectile,
        StandardAtmosphere::new(),
        shot.muzzle_velocity(),
    )
    .with_elevation(shot.elevation())
    .with_model(shot.model());
    let target = big_target(400.0);
    let point = shot.trajectory(&[target.distance]).unwrap()[0];
    let analysis = UncertaintyAnalysis::new(&shot, target, UncertainInputs::new());
    let nominal = analysis.nominal_impact().unwrap();
    assert_eq!(nominal.height, point.height_above_line_of_sight);
    assert_eq!(nominal.windage, point.windage);
    // Spin drift of the modified point-mass model: to the right.
    assert!(nominal.windage.meters() > 0.0);
}

#[test]
fn atmospheric_inputs_need_site_conditions() {
    let shot = drag_shot();
    let inputs = UncertainInputs::new()
        .with_temperature(Distribution::normal(
            Temperature::from_celsius(15.0),
            Temperature::from_kelvin(3.0),
        ))
        .with_pressure(Distribution::uniform(
            Pressure::from_hectopascals(990.0),
            Pressure::from_hectopascals(1010.0),
        ))
        .with_relative_humidity(Distribution::uniform(0.2, 0.8));
    let analysis = UncertaintyAnalysis::new(&shot, big_target(300.0), inputs);
    let mut rng = source(16);
    assert!(matches!(
        analysis.monte_carlo(10, &mut || rng.next_u64()),
        Err(Error::InvalidParameter { .. })
    ));
    let site = SiteConditions::new(
        Length::from_meters(500.0),
        Pressure::from_hectopascals(1000.0),
        Temperature::from_celsius(15.0),
        Humidity::Relative(0.5),
    );
    let analysis = analysis.with_site_conditions(site);
    let mc = analysis.monte_carlo(10, &mut || rng.next_u64()).unwrap();
    assert_eq!(mc.impacts.len(), 10);
    // Warmer, thinner air: less drag, a higher impact.
    let s = analysis.sensitivities().unwrap();
    let t = s.iter().find(|s| s.input == Input::Temperature).unwrap();
    assert!(t.height_per_standard_deviation.meters() > 0.0);
    let p = s.iter().find(|s| s.input == Input::Pressure).unwrap();
    assert!(p.height_per_standard_deviation.meters() < 0.0);
}

#[test]
fn invalid_inputs_are_reported() {
    let shot = vacuum(V);
    let bad = UncertainInputs::new().with_muzzle_velocity(Distribution::normal(
        Velocity::from_meters_per_second(V),
        Velocity::from_meters_per_second(0.0),
    ));
    let analysis = UncertaintyAnalysis::new(&shot, big_target(R), bad);
    assert!(matches!(
        analysis.nominal_impact(),
        Err(Error::InvalidParameter { .. })
    ));
    let analysis = UncertaintyAnalysis::new(&shot, big_target(R), UncertainInputs::new());
    let mut rng = source(1);
    assert!(matches!(
        analysis.monte_carlo(1, &mut || rng.next_u64()),
        Err(Error::InvalidParameter { .. })
    ));
    let zero = Target::new(
        Length::from_meters(0.0),
        TargetShape::Circle {
            radius: Length::from_meters(1.0),
        },
    );
    assert!(matches!(
        UncertaintyAnalysis::new(&shot, zero, UncertainInputs::new()).nominal_impact(),
        Err(Error::InvalidParameter { .. })
    ));
}

#[cfg(feature = "six-dof")]
#[test]
fn six_degree_of_freedom_shots_are_analysed_with_their_own_model() {
    use openballistics::stability::CoefficientTable;
    use openballistics::trajectory::SixDofLaunch;
    let mass = openballistics::units::Mass::from_grains(168.0);
    let zero = CoefficientTable::new(&[(0.0, 0.0), (2.5, 0.0)]).unwrap();
    let spin = support::modified_point_mass_properties(mass, support::twist())
        .with_pitch_damping_force(zero);
    let shot = Shot::new(
        drag_shot().projectile().clone().with_spin(spin),
        StandardAtmosphere::new(),
        Velocity::from_meters_per_second(790.0),
    )
    .with_elevation(Angle::from_milliradians(2.0))
    .with_model(Model::SixDegreesOfFreedom(SixDofLaunch::default()));
    let target = big_target(200.0);
    let point = shot.trajectory(&[target.distance]).unwrap()[0];
    let inputs = UncertainInputs::new().with_muzzle_velocity(Distribution::normal(
        Velocity::from_meters_per_second(790.0),
        Velocity::from_meters_per_second(3.0),
    ));
    let analysis = UncertaintyAnalysis::new(&shot, target, inputs);
    let nominal = analysis.nominal_impact().unwrap();
    assert_eq!(nominal.height, point.height_above_line_of_sight);
    assert_eq!(nominal.windage, point.windage);
    let mut rng = source(17);
    let mc = analysis.monte_carlo(4, &mut || rng.next_u64()).unwrap();
    assert_eq!(mc.impacts.len(), 4);
}
