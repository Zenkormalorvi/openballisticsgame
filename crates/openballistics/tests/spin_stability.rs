// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Spin decay and linearized stability tests against the closed form of
//! R. L. McCoy, *Modern Exterior Ballistics*, (10.78), the §10.11 worked
//! example and Tables 10.2 and 10.3 (pp. 231, 235), the exact
//! relations between the modes and the coefficients ((10.98)–(10.101)),
//! and the default integrator's accuracy. Expected values come from the
//! book, closed forms or independent recomputation, never from the solver.

mod support;

use openballistics::Error;
use openballistics::atmosphere::{Atmosphere, StandardAtmosphere, UniformAtmosphere};
use openballistics::drag::{ConstantDrag, DragModel};
use openballistics::stability::{
    AerodynamicCoefficients, CoefficientTable, LinearStability, SpinProperties,
    StabilityParameters, Twist, linear_stability,
};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Projectile, Shot,
};
use openballistics::units::{
    Acceleration, AngularVelocity, ArealDensity, Density, Length, Mass, MomentOfInertia,
    Temperature, Velocity,
};

fn tight() -> Integrator {
    Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-13)
            .with_position(Length::from_meters(1e-12))
            .with_velocity(Velocity::from_meters_per_second(1e-12))
            .with_spin(AngularVelocity::from_radians_per_second(1e-12)),
    )
}

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

/// Asserts that `value` rounds to `printed`, a number printed with its
/// last digit in the place `unit` (half a unit of tolerance).
fn printed(name: &str, value: f64, printed: f64, unit: f64) {
    assert!(
        (value - printed).abs() <= 0.5 * unit * (1.0 + 1e-9),
        "{name}: {value} does not round to the printed {printed}"
    );
}

#[test]
fn spin_decays_as_the_closed_form_in_uniform_air() {
    // McCoy (10.72), (10.78): with constant C_D and C_lp and no gravity,
    // (pd/V) = (pd/V)₀ e^{−K_p s}, K_p = −(k_x⁻² C*_lp + C*_D), and (10.68)
    // V = V₀ e^{−C*_D s}, with s the path length in calibers,
    // C* = (ρ S d / 2m) C, S = π d²/4 and k_x⁻² = m d²/I_x.
    let rho = 1.225;
    let d = 0.00782;
    let m = 0.0109;
    let ix = 7.2e-8;
    let iy = 5.4e-7;
    let cd = 0.3;
    let clp = -0.012;
    let v0 = 800.0;
    let twist_m = 0.254;
    let air = UniformAtmosphere::new(
        Density::from_kilograms_per_cubic_meter(rho),
        Velocity::from_meters_per_second(340.294),
        Temperature::from_celsius(15.0),
    )
    .unwrap();
    let spin = SpinProperties::new(
        Mass::from_kilograms(m),
        Length::from_meters(d),
        MomentOfInertia::from_kilogram_square_meters(ix),
        MomentOfInertia::from_kilogram_square_meters(iy),
        Twist::right_hand(Length::from_meters(twist_m)).unwrap(),
    )
    .unwrap()
    .with_spin_damping(CoefficientTable::new(&[(0.0, clp), (5.0, clp)]).unwrap());
    // Form factor 1: the constant drag model is the bullet's own C_D.
    let projectile = Projectile::from_mass_and_diameter(
        ConstantDrag::new(cd).unwrap(),
        Mass::from_kilograms(m),
        Length::from_meters(d),
        1.0,
    )
    .unwrap()
    .with_spin(spin);
    let shot = Shot::new(projectile, air, Velocity::from_meters_per_second(v0))
        .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
        .with_integrator(tight());
    let ranges: Vec<Length> = (0..=10)
        .map(|k| Length::from_meters(100.0 * f64::from(k)))
        .collect();
    let table = shot.trajectory(&ranges).unwrap();
    let star = rho * std::f64::consts::PI * d * d / 4.0 * d / (2.0 * m);
    let kx2 = m * d * d / ix;
    let kp = -(kx2 * star * clp + star * cd);
    // (pd/V)₀ = 2π/n with n = twist / d calibers per turn (McCoy (12.97)).
    let spin_ratio_0 = 2.0 * std::f64::consts::PI * d / twist_m;
    for p in &table {
        let s = p.range.meters() / d;
        let v = v0 * (-star * cd * s).exp();
        assert!(rel(p.airspeed.meters_per_second(), v) < 1e-10, "V at {s}");
        let spin_rate = p.spin_rate.unwrap().radians_per_second();
        let ratio = spin_rate * d / p.airspeed.meters_per_second();
        let expected = spin_ratio_0 * (-kp * s).exp();
        assert!(
            rel(ratio, expected) < 1e-10,
            "pd/V at {s}: {ratio} vs {expected}"
        );
    }
    // Without the other coefficient tables the stability factors are not
    // reported.
    assert!(table[3].gyroscopic_stability.is_none());
    assert!(table[3].dynamic_stability.is_none());
}

/// The book's printed inputs for the §10.11 example (p. 235): k_x⁻² 9.224,
/// k_y⁻² 1.238, ρSd/2m 2.1158e-5, (pd/V)₀ 0.16127, C_D0 0.331, C_Lα 2.75,
/// C_Mα 2.63, C_Mq + C_Mα̇ −8.2, average C_Mpα −0.22 (as printed on
/// p. 235).
fn example_10_11(spin_ratio: f64) -> StabilityParameters {
    StabilityParameters::default()
        .with_density_factor(0.000_021_158)
        .with_axial_inertia_factor(9.224)
        .with_transverse_inertia_factor(1.238)
        .with_spin_ratio(spin_ratio)
        .with_coefficients(
            AerodynamicCoefficients::default()
                .with_drag(0.331)
                .with_lift_force(2.75)
                .with_overturning_moment(2.63)
                .with_pitch_damping(-8.2)
                .with_magnus_moment(-0.22),
        )
}

#[test]
fn reproduces_the_section_10_11_example() {
    let s = LinearStability::from_parameters(&example_10_11(0.16127)).unwrap();
    // Printed results: P 0.021645, M 0.000068889, H 0.00026597,
    // T 0.000015249, S_g 1.70, S_d 0.1147, (10.114) requires S_g > 4.6.
    printed("P", s.spin_term, 0.021_645, 1e-6);
    printed("M", s.overturning_term, 0.000_068_889, 1e-9);
    printed("H", s.damping_term, 0.000_265_97, 1e-8);
    printed("T", s.magnus_lift_term, 0.000_015_249, 1e-9);
    printed("S_g", s.gyroscopic_stability, 1.70, 0.01);
    printed("S_d", s.dynamic_stability, 0.1147, 1e-4);
    let required = 1.0 / (s.dynamic_stability * (2.0 - s.dynamic_stability));
    printed("1/[S_d(2 − S_d)]", required, 4.6, 0.1);
    assert!(!s.is_dynamically_stable());
    // The book's mode values come from the first-order forms
    // (10.102)–(10.105): φ′_F 0.017768, φ′_S 0.003877, λ_F −0.00031645,
    // λ_S +0.00005048 (slow arm mildly undamped).
    let (fast, slow) = s.approximate_modes().unwrap();
    printed("φ′_F", fast.frequency, 0.017_768, 1e-6);
    printed("φ′_S", slow.frequency, 0.003_877, 1e-6);
    printed("λ_F", fast.damping, -0.000_316_45, 1e-8);
    printed("λ_S", slow.damping, 0.000_050_48, 1e-8);
    // The exact roots (10.96)/(10.97) differ from them by less than 0.1 %;
    // independent recomputation from (10.96)/(10.97): λ_F −3.16416e-4,
    // φ′_F 0.0177688, λ_S 5.0448e-5, φ′_S 0.0038761, each to ±2 in the
    // last digit.
    assert!((s.fast_mode.damping - -3.164_16e-4).abs() <= 2e-9);
    assert!((s.fast_mode.frequency - 0.017_768_8).abs() <= 2e-7);
    assert!((s.slow_mode.damping - 5.044_8e-5).abs() <= 2e-9);
    assert!((s.slow_mode.frequency - 0.003_876_1).abs() <= 2e-7);
}

#[test]
fn exact_modes_satisfy_the_relations_to_the_coefficients() {
    // McCoy (10.98)–(10.101), exact for the roots of the characteristic
    // equation of (10.66): P = φ′_F + φ′_S, M = φ′_F φ′_S − λ_F λ_S,
    // H = −(λ_F + λ_S), PT = −(φ′_F λ_S + φ′_S λ_F).
    for (spin_ratio, overturning) in [
        (0.16127, 2.63),
        (0.30, 3.4),
        (-0.16127, 2.63),
        (0.02, -23.0),
        (0.0, -23.0),
        (0.05, 2.63),
    ] {
        let mut parameters = example_10_11(spin_ratio);
        parameters.coefficients.overturning_moment = overturning;
        let s = LinearStability::from_parameters(&parameters).unwrap();
        let (f, sl) = (s.fast_mode, s.slow_mode);
        let p = s.spin_term;
        let scale = p.abs().max(s.overturning_term.abs().sqrt());
        assert!((f.frequency + sl.frequency - p).abs() <= 1e-12 * scale);
        assert!(
            (f.frequency * sl.frequency - f.damping * sl.damping - s.overturning_term).abs()
                <= 1e-12 * scale * scale
        );
        assert!((-(f.damping + sl.damping) - s.damping_term).abs() <= 1e-12 * s.damping_term);
        assert!(
            (-(f.frequency * sl.damping + sl.frequency * f.damping) - p * s.magnus_lift_term).abs()
                <= 1e-12 * scale * s.damping_term.abs().max(s.magnus_lift_term.abs())
        );
        // The fast mode turns faster.
        assert!(f.frequency.abs() >= sl.frequency.abs());
    }
}

#[test]
fn left_hand_spin_mirrors_the_modes() {
    // Changing the sign of P conjugates (10.66) (H, M and T are real), so
    // the frequencies change sign and the damping exponents do not.
    let right = LinearStability::from_parameters(&example_10_11(0.16127)).unwrap();
    let left = LinearStability::from_parameters(&example_10_11(-0.16127)).unwrap();
    assert_eq!(left.spin_term, -right.spin_term);
    assert_eq!(left.gyroscopic_stability, right.gyroscopic_stability);
    assert!((left.fast_mode.frequency + right.fast_mode.frequency).abs() < 1e-15);
    assert!((left.fast_mode.damping - right.fast_mode.damping).abs() < 1e-17);
    assert!((left.slow_mode.damping - right.slow_mode.damping).abs() < 1e-17);
    let (lf, ls) = left.approximate_modes().unwrap();
    let (rf, rs) = right.approximate_modes().unwrap();
    assert_eq!(lf.frequency, -rf.frequency);
    assert_eq!(ls.damping, rs.damping);
}

#[test]
fn twist_changes_reproduce_the_stated_muzzle_stability() {
    // McCoy p. 235: a 7 in twist would give a muzzle S_g of 5.0 and a
    // 14 in twist 1.25. (pd/V)₀ = 2π/n scales as 1/twist.
    let s7 = LinearStability::from_parameters(&example_10_11(0.16127 * 12.0 / 7.0)).unwrap();
    let s14 = LinearStability::from_parameters(&example_10_11(0.16127 * 12.0 / 14.0)).unwrap();
    printed("S_g (7 in)", s7.gyroscopic_stability, 5.0, 0.1);
    printed("S_g (14 in)", s14.gyroscopic_stability, 1.25, 0.01);
}

#[test]
fn gyroscopically_unstable_state_has_no_approximate_modes() {
    // S_g < 1: P² − 4M < 0, so (10.102)–(10.105) are not defined; the
    // exact roots still are, and one of them grows.
    let s = LinearStability::from_parameters(&example_10_11(0.05)).unwrap();
    assert!(s.gyroscopic_stability < 1.0);
    assert!(matches!(
        s.approximate_modes(),
        Err(Error::GyroscopicallyUnstable { .. })
    ));
    assert!(s.fast_mode.damping.max(s.slow_mode.damping) > 0.0);
    assert!(!s.is_dynamically_stable());
}

#[test]
fn reproduces_tables_10_2_and_10_3_from_physical_properties() {
    // McCoy Table 10.2 (p. 231): .308 168 gr, 12 in RH twist,
    // ρ = 0.076474 lb/ft³, at the 6-DOF states 600 yd (1503 ft/s,
    // pd/V 0.2500, C_Mα 3.07) and 1000 yd (1019 ft/s, 0.3373, 3.42):
    // P .0336 / .0453, M .00008046 / .00008963; Table 10.3: S_g 3.5 / 5.7.
    let spin = support::spin_properties(support::printed_mass(), support::twist());
    let d = support::diameter().meters();
    for (v_fps, spin_ratio, cma, p_book, m_book, sg_book) in [
        (1503.0, 0.2500, 3.07, 0.0336, 0.000_080_46, 3.5),
        (1019.0, 0.3373, 3.42, 0.0453, 0.000_089_63, 5.7),
    ] {
        let airspeed = Velocity::from_feet_per_second(v_fps);
        let spin_rate =
            AngularVelocity::from_radians_per_second(spin_ratio * airspeed.meters_per_second() / d);
        let coefficients = AerodynamicCoefficients::default()
            .with_drag(0.3)
            .with_lift_force(2.0)
            .with_overturning_moment(cma)
            .with_pitch_damping(-5.0)
            .with_magnus_moment(0.0);
        let s = linear_stability(
            &spin,
            &coefficients,
            Density::from_pounds_per_cubic_foot(0.076_474),
            airspeed,
            spin_rate,
        )
        .unwrap();
        printed("P", s.spin_term, p_book, 1e-4);
        printed("M", s.overturning_term, m_book, 1e-8);
        printed("S_g", s.gyroscopic_stability, sg_book, 0.1);
        // (10.85): S_g = I_x² p² / (2 ρ I_y S d V² C_Mα), the same number
        // from the dimensional form.
        let ix = support::axial_inertia().kilogram_square_meters();
        let iy = support::transverse_inertia().kilogram_square_meters();
        let rho = Density::from_pounds_per_cubic_foot(0.076_474).kilograms_per_cubic_meter();
        let area = std::f64::consts::PI * d * d / 4.0;
        let v = airspeed.meters_per_second();
        let p = spin_rate.radians_per_second();
        let sg = ix * ix * p * p / (2.0 * rho * iy * area * d * v * v * cma);
        assert!(rel(s.gyroscopic_stability, sg) < 1e-12);
    }
}

/// The .308 shot of the book's Ch. 9–12 examples: MV 2600 ft/s, 12 in RH
/// twist, ICAO standard sea-level air (ρ = 0.076474 lb/ft³, launch Mach
/// 2.33), the Appendix A drag curve as the bullet's own (form factor 1).
fn sierra_shot(mass: Mass) -> Shot<openballistics::drag::DragTable, StandardAtmosphere> {
    let projectile =
        Projectile::from_mass_and_diameter(support::drag_table(), mass, support::diameter(), 1.0)
            .unwrap()
            .with_spin(support::spin_properties(mass, support::twist()));
    Shot::new(
        projectile,
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_gravity(Acceleration::from_feet_per_second_squared(32.174))
}

#[test]
fn reported_stability_equals_the_linear_theory_at_each_point() {
    // The factors reported along the path are (10.85) and (10.107)
    // evaluated with the state at that point: the spin rate, airspeed, the
    // air at the projectile's altitude, the coefficients at its Mach number
    // and C_D = form factor × the drag model's coefficient.
    let mass = Mass::from_grains(168.0);
    let shot = sierra_shot(mass);
    let ranges: Vec<Length> = [0.0, 100.0, 300.0, 600.0, 1000.0]
        .iter()
        .map(|&y| Length::from_yards(y))
        .collect();
    let table = shot.trajectory(&ranges).unwrap();
    let spin = support::spin_properties(mass, support::twist());
    let atmosphere = StandardAtmosphere::new();
    for p in &table {
        let air = atmosphere.air_at(p.height).unwrap();
        let cd = support::drag_table().drag_coefficient(p.mach).unwrap();
        let coefficients = spin.coefficients_at(p.mach, cd).unwrap();
        let s = linear_stability(
            &spin,
            &coefficients,
            air.density,
            p.airspeed,
            p.spin_rate.unwrap(),
        )
        .unwrap();
        assert!(rel(p.gyroscopic_stability.unwrap(), s.gyroscopic_stability) < 1e-14);
        assert!(rel(p.dynamic_stability.unwrap(), s.dynamic_stability) < 1e-14);
    }
    // At the muzzle the spin rate is 2π V₀ / twist (McCoy (12.97)).
    let p0 = table[0].spin_rate.unwrap().radians_per_second();
    let expected =
        2.0 * std::f64::consts::PI * Velocity::from_feet_per_second(2600.0).meters_per_second()
            / Length::from_inches(12.0).meters();
    assert!(rel(p0, expected) < 1e-15);
}

#[test]
fn spin_and_stability_agree_with_the_books_six_degree_of_freedom_states() {
    // McCoy Table 10.2 lists the 6-DOF states of this shot at 600 and
    // 1000 yd: velocity 1503 and 1019 ft/s, pd/V 0.2500 and 0.3373; Table
    // 10.3 gives S_g 3.5 at 600 yd.
    //
    // Spin rate. Over a path length s the spin decays by
    // exp(∫ ρ S d² C_lp / (2 I_x) ds) (McCoy (10.39) with dt = ds/V), which
    // does not depend on the velocity except through C_lp(M), which varies
    // slowly. The book's p = (pd/V) V/d carries the rounding of two
    // four-digit numbers (≤ 0.03 %); a 0.3 % tolerance covers that and the
    // small difference in path length and Mach history.
    //
    // At 600 yd the flight is supersonic, where the Appendix A drag curve is
    // smooth and its breakpoints close, and the yaw has damped to a small
    // value (so the 6-DOF yaw drag is small): velocity and pd/V are
    // expected to 0.3 %, and S_g, which varies as p²/V², to its printed
    // rounding (±0.05).
    //
    // At 1000 yd the velocity (about Mach 0.92) depends on how the drag is
    // interpolated through the transonic rise, which the book does not
    // state, and on the 6-DOF yaw drag, so velocity, pd/V and S_g are not
    // compared there; only the spin rate is.
    let shot = sierra_shot(Mass::from_grains(168.0));
    let d = support::diameter().meters();
    let ranges = [Length::from_yards(600.0), Length::from_yards(1000.0)];
    let table = shot.trajectory(&ranges).unwrap();
    for (p, (v_book, ratio_book)) in table.iter().zip([(1503.0, 0.2500), (1019.0, 0.3373)]) {
        let p_book = ratio_book * Velocity::from_feet_per_second(v_book).meters_per_second() / d;
        let spin = p.spin_rate.unwrap().radians_per_second();
        assert!(rel(spin, p_book) < 0.003, "p {spin} vs {p_book}");
    }
    let p600 = &table[0];
    let v = p600.airspeed.feet_per_second();
    assert!(rel(v, 1503.0) < 0.003, "velocity {v}");
    let ratio =
        p600.spin_rate.unwrap().radians_per_second() * d / p600.airspeed.meters_per_second();
    assert!(rel(ratio, 0.2500) < 0.003, "pd/V {ratio}");
    printed(
        "S_g at 600 yd",
        p600.gyroscopic_stability.unwrap(),
        3.5,
        0.1,
    );
}

#[test]
fn default_integrator_resolves_spin_and_stability() {
    // The default tolerances must leave the spin rate and S_g within 1e-8
    // relative of a tight-tolerance reference. S_d = 2T/H is ill
    // conditioned where H passes through zero (here near Mach 1, where
    // S_d ≈ −60), so its integration error is compared with the effect of
    // a realistic input uncertainty instead: it must be at most 1 % of the
    // largest change of S_d caused by a 0.01 % change of C_Lα, C_Mpα, the
    // pitch-damping sum or C_D (measured coefficients are uncertain by
    // about 1 %), plus a 1e-10 relative floor.
    let mass = Mass::from_grains(168.0);
    let shot = sierra_shot(mass);
    let ranges: Vec<Length> = (1..=10)
        .map(|k| Length::from_yards(100.0 * f64::from(k)))
        .collect();
    let default = shot.trajectory(&ranges).unwrap();
    let reference = shot
        .clone()
        .with_integrator(tight())
        .trajectory(&ranges)
        .unwrap();
    let spin = support::spin_properties(mass, support::twist());
    let atmosphere = StandardAtmosphere::new();
    for (d, r) in default.iter().zip(&reference) {
        let (pd, pr) = (
            d.spin_rate.unwrap().radians_per_second(),
            r.spin_rate.unwrap().radians_per_second(),
        );
        assert!(rel(pd, pr) < 1e-8);
        assert!(
            rel(
                d.gyroscopic_stability.unwrap(),
                r.gyroscopic_stability.unwrap()
            ) < 1e-8
        );
        // The effect of input uncertainty on S_d: the largest change from a
        // 0.01 % change of any one of the coefficients that enter it
        // (C_Lα, C_Mpα, C_Mq + C_Mα̇, C_D). Taking the largest keeps the
        // criterion meaningful where one partial derivative vanishes (for
        // C_Lα that happens where T = H). The floor 1e-10 |S_d| allows for
        // rounding where all effects are tiny.
        let air = atmosphere.air_at(r.height).unwrap();
        let cd = support::drag_table().drag_coefficient(r.mach).unwrap();
        let base = spin.coefficients_at(r.mach, cd).unwrap();
        let sd = r.dynamic_stability.unwrap();
        let mut effect = 0.0_f64;
        for k in 0..4 {
            let mut c = base;
            match k {
                0 => c.lift_force *= 1.0001,
                1 => c.magnus_moment *= 1.0001,
                2 => c.pitch_damping *= 1.0001,
                _ => c.drag *= 1.0001,
            }
            let perturbed =
                linear_stability(&spin, &c, air.density, r.airspeed, r.spin_rate.unwrap())
                    .unwrap()
                    .dynamic_stability;
            effect = effect.max((perturbed - sd).abs());
        }
        let error = (d.dynamic_stability.unwrap() - sd).abs();
        assert!(
            error <= 1e-2 * effect + 1e-10 * sd.abs(),
            "S_d error {error} vs largest effect of a 0.01 % coefficient change {effect}"
        );
    }
}

#[test]
fn spin_properties_do_not_change_the_path() {
    // Spin and stability are outputs only in the point-mass model: the
    // path with them equals the path without them to within the
    // integrator's tolerance (the step control also watches the spin).
    let mass = Mass::from_grains(168.0);
    let with = sierra_shot(mass);
    let without = Shot::new(
        Projectile::from_mass_and_diameter(support::drag_table(), mass, support::diameter(), 1.0)
            .unwrap(),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(2600.0),
    )
    .with_gravity(Acceleration::from_feet_per_second_squared(32.174));
    let ranges: Vec<Length> = (1..=10)
        .map(|k| Length::from_yards(100.0 * f64::from(k)))
        .collect();
    let a = with.trajectory(&ranges).unwrap();
    let b = without.trajectory(&ranges).unwrap();
    for (p, q) in a.iter().zip(&b) {
        assert!((p.height.meters() - q.height.meters()).abs() < 1e-7);
        assert!(rel(p.time.seconds(), q.time.seconds()) < 1e-9);
        assert!(q.spin_rate.is_none() && q.gyroscopic_stability.is_none());
    }
}

#[test]
fn inputs_are_validated() {
    let d = Length::from_inches(0.308);
    let i = MomentOfInertia::from_pound_square_inches(0.001);
    let twist = support::twist();
    assert!(Twist::right_hand(Length::from_meters(0.0)).is_err());
    assert!(Twist::left_hand(Length::from_meters(-0.2)).is_err());
    assert!(Twist::left_hand(Length::from_meters(f64::NAN)).is_err());
    assert!(SpinProperties::new(Mass::from_grams(-1.0), d, i, i, twist).is_err());
    assert!(
        SpinProperties::new(
            Mass::from_grams(10.0),
            d,
            MomentOfInertia::from_kilogram_square_meters(0.0),
            i,
            twist
        )
        .is_err()
    );
    // Coefficient tables accept either sign but are validated otherwise and
    // never extrapolated.
    let table = CoefficientTable::new(&[(0.0, -2.0), (1.0, 1.0), (2.0, 3.0)]).unwrap();
    assert_eq!(table.coefficient(0.0).unwrap(), -2.0);
    assert_eq!(table.coefficient(2.0).unwrap(), 3.0);
    assert!(matches!(
        table.coefficient(2.1),
        Err(Error::MachOutOfRange { .. })
    ));
    assert!(matches!(
        CoefficientTable::new(&[(0.0, 1.0)]),
        Err(Error::InvalidCoefficientTable { row: 0, .. })
    ));
    assert!(matches!(
        CoefficientTable::new(&[(0.0, 1.0), (0.0, 2.0)]),
        Err(Error::InvalidCoefficientTable { row: 1, .. })
    ));
    assert!(matches!(
        CoefficientTable::new(&[(0.0, 1.0), (1.0, f64::NAN)]),
        Err(Error::InvalidCoefficientTable { row: 1, .. })
    ));
    // Missing tables are reported by name.
    let bare = SpinProperties::new(Mass::from_grams(10.0), d, i, i, twist).unwrap();
    assert!(matches!(
        bare.coefficients_at(2.0, 0.3),
        Err(Error::MissingProjectileData { .. })
    ));
    // A zero overturning moment has no gyroscopic stability factor.
    let mut parameters = example_10_11(0.16);
    parameters.coefficients.overturning_moment = 0.0;
    assert!(matches!(
        LinearStability::from_parameters(&parameters),
        Err(Error::InvalidParameter { .. })
    ));
    let _ = ArealDensity::from_pounds_per_square_inch(1.0);
    let _ = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.3)).unwrap();
}

#[test]
fn units_of_spin_quantities() {
    // 1 lb·in² = 0.453 592 37 kg × (0.0254 m)² exactly; 1 lb·ft² = 144 lb·in².
    let lb_in2 = 0.453_592_37 * 0.0254 * 0.0254;
    assert!(
        rel(
            MomentOfInertia::from_pound_square_inches(1.0).kilogram_square_meters(),
            lb_in2
        ) < 1e-15
    );
    assert!(
        rel(
            MomentOfInertia::from_pound_square_feet(1.0).pound_square_inches(),
            144.0
        ) < 1e-14
    );
    // 1 rev/min = 2π/60 rad/s by definition.
    assert!(
        rel(
            AngularVelocity::from_revolutions_per_minute(60.0).radians_per_second(),
            2.0 * std::f64::consts::PI
        ) < 1e-15
    );
    assert!(
        rel(
            AngularVelocity::from_radians_per_second(1.0).revolutions_per_minute(),
            30.0 / std::f64::consts::PI
        ) < 1e-15
    );
    // Twist: p₀ = ±2π V₀ / L, and n = ±L/d calibers per turn.
    let rh = Twist::right_hand(Length::from_inches(12.0)).unwrap();
    let lh = Twist::left_hand(Length::from_inches(12.0)).unwrap();
    let v0 = Velocity::from_feet_per_second(2600.0);
    let p = rh.spin_rate(v0).radians_per_second();
    assert!(rel(p, 2.0 * std::f64::consts::PI * 2600.0 / 1.0 * 1.0) < 1e-14);
    assert_eq!(lh.spin_rate(v0).radians_per_second(), -p);
    assert!(
        rel(
            rh.calibers_per_turn(Length::from_inches(0.308)),
            12.0 / 0.308
        ) < 1e-15
    );
    assert!(
        rel(
            lh.calibers_per_turn(Length::from_inches(0.308)),
            -12.0 / 0.308
        ) < 1e-15
    );
}

#[test]
fn output_only_quantities_are_absent_where_their_data_do_not_apply() {
    // S_g and S_d are outputs of the point-mass model. Where a table used
    // only for them does not cover the Mach number, the quantity is not
    // reported at that point (no extrapolation) instead of failing the
    // trajectory; where C_Mα is zero S_g does not exist. The spin damping
    // table enters the state, so it must cover the flight.
    let mass = Mass::from_grains(168.0);
    let base = || support::spin_properties(mass, support::twist());
    let shot = |spin: SpinProperties| {
        let projectile = Projectile::from_mass_and_diameter(
            support::drag_table(),
            mass,
            support::diameter(),
            1.0,
        )
        .unwrap()
        .with_spin(spin);
        Shot::new(
            projectile,
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2600.0),
        )
    };
    let ranges = [Length::from_yards(0.0), Length::from_yards(1000.0)];
    // Lift force known only above Mach 1.5: S_d at the muzzle (Mach 2.33)
    // but not at 1000 yd (Mach 0.92); S_g at both.
    let partial_lift =
        base().with_lift_force(CoefficientTable::new(&[(1.5, 2.3), (2.5, 2.85)]).unwrap());
    let t = shot(partial_lift).trajectory(&ranges).unwrap();
    assert!(t[0].dynamic_stability.is_some() && t[1].dynamic_stability.is_none());
    assert!(t[0].gyroscopic_stability.is_some() && t[1].gyroscopic_stability.is_some());
    // Overturning moment known only above Mach 1.5: S_g likewise.
    let partial_overturning =
        base().with_overturning_moment(CoefficientTable::new(&[(1.5, 3.0), (2.5, 2.56)]).unwrap());
    let t = shot(partial_overturning).trajectory(&ranges).unwrap();
    assert!(t[0].gyroscopic_stability.is_some() && t[1].gyroscopic_stability.is_none());
    assert!(t[1].spin_rate.is_some() && t[1].dynamic_stability.is_some());
    // A zero overturning moment: no S_g, everything else reported.
    let zero =
        base().with_overturning_moment(CoefficientTable::new(&[(0.0, 0.0), (3.0, 0.0)]).unwrap());
    let t = shot(zero).trajectory(&ranges).unwrap();
    assert!(t[0].gyroscopic_stability.is_none() && t[0].dynamic_stability.is_some());
    // Spin damping that does not cover the flight is an error.
    let short =
        base().with_spin_damping(CoefficientTable::new(&[(1.5, -0.009), (2.5, -0.0068)]).unwrap());
    assert!(matches!(
        shot(short).trajectory(&ranges),
        Err(Error::MachOutOfRange { .. })
    ));
}
