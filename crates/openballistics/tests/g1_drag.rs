// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Tests of the built-in G1 drag function against its published sources:
//!
//! - Ordnance Department, U.S. Army, *Exterior Ballistic Tables Based on
//!   Numerical Integration*, Vol. I, War Department Document No. 1107,
//!   Government Printing Office, 1924: Table Ia, "Log G(v)" (pp. 2–7), and
//!   the definitions of pp. v–vi.
//! - R. L. McCoy, *Modern Exterior Ballistics*: Table 6.1 (p. 112), the
//!   Siacci-table constants of §6.4 (p. 101) and the G1 Siacci tables
//!   (pp. 120–123).
//!
//! Every expected value is either a printed number from these sources or a
//! closed form evaluated here from printed numbers; none comes from the
//! code under test.

use openballistics::Error;
use openballistics::atmosphere::{ArmyStandardMetro, StandardAtmosphere};
use openballistics::drag::{DragModel, G1Drag};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Projectile, Shot,
};
use openballistics::units::{Angle, AngularVelocity, ArealDensity, Length, Time, Velocity};

/// a₀ = 1120.27 ft/s in m/s (exact foot).
const A0_MPS: f64 = 1120.27 * 0.3048;
/// a₀ in ft/s, as printed by McCoy for the Siacci tables (§6.4, p. 101).
const A0_FPS: f64 = 1120.27;
/// Standard density of the 1924 volume, kg/m³ (p. ix, assumption 5).
const RHO_0_SI: f64 = 1.2034;

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

/// C_D from a printed table value L = 10 + log₁₀ G at velocity v (m/s),
/// written out independently of the library: R = (ρ/ρ₀) G v / C with C in
/// lb/in² (1 lb/in² = 0.45359237 / 0.0254² kg/m²) equated to
/// R = π ρ C_D v² / (8 m/d²) gives C_D = 8 c_u G / (π ρ₀ v).
fn drag_coefficient_from_printed(printed_l: f64, v: f64) -> f64 {
    let c_u = 0.453_592_37 / (0.0254 * 0.0254);
    8.0 * c_u * 10f64.powf(printed_l - 10.0) / (std::f64::consts::PI * RHO_0_SI * v)
}

/// The Mach number of a table argument A = v²/100 (v in m/s).
fn mach_of_argument(argument: f64) -> f64 {
    (100.0 * argument).sqrt() / A0_MPS
}

#[test]
fn spot_values_at_tabulated_arguments() {
    // (argument v²/100, printed 10 + log₁₀ G, printed page of Table Ia).
    let printed = [
        (1.0, 7.2395, 2),
        (100.0, 8.1745, 2),
        (1000.0, 8.9014, 3),
        (1500.0, 9.2014, 4),
        (2000.0, 9.2974, 5),
        (2500.0, 9.3459, 6),
        (8990.0, 9.5223, 7),
        (9100.0, 9.5242, 7),
        (10000.0, 9.5399, 7),
        (20000.0, 9.6769, 7),
        (32900.0, 9.7840, 7),
    ];
    let g1 = G1Drag::new();
    for (argument, l, page) in printed {
        let mach = mach_of_argument(argument);
        let expected = drag_coefficient_from_printed(l, (100.0 * argument).sqrt());
        let actual = g1.drag_coefficient(mach).unwrap();
        assert!(
            rel(actual, expected) < 1e-12,
            "argument {argument} (p. {page}): {actual} vs {expected}"
        );
    }
    // The closed-form scale 8 c_u / (π ρ₀) ≈ 1487.745 (the derivation in
    // `drag_coefficient_from_printed`).
    let c_u = 0.453_592_37 / (0.0254 * 0.0254);
    assert!((8.0 * c_u / (std::f64::consts::PI * RHO_0_SI) - 1487.745).abs() < 5e-4);
}

/// log₁₀ G on [x1, x2] (x = ln A) by the cubic Hermite polynomial through
/// four printed neighbours (x0..x3, y0..y3), with interior slopes the
/// weighted harmonic mean of the adjacent secants (Fritsch and Butland's
/// form, weights 2h_next + h_prev and h_next + 2h_prev), written out here
/// independently of the library.
fn hermite_through(x: [f64; 4], y: [f64; 4], at: f64) -> f64 {
    let h = [x[1] - x[0], x[2] - x[1], x[3] - x[2]];
    let d = [
        (y[1] - y[0]) / h[0],
        (y[2] - y[1]) / h[1],
        (y[3] - y[2]) / h[2],
    ];
    let slope = |hp: f64, dp: f64, hn: f64, dn: f64| {
        let (w1, w2) = (2.0 * hn + hp, hn + 2.0 * hp);
        (w1 + w2) / (w1 / dp + w2 / dn)
    };
    let (m1, m2) = (slope(h[0], d[0], h[1], d[1]), slope(h[1], d[1], h[2], d[2]));
    let t = (at - x[1]) / h[1];
    let (t2, t3) = (t * t, t * t * t);
    (2.0 * t3 - 3.0 * t2 + 1.0) * y[1]
        + (t3 - 2.0 * t2 + t) * h[1] * m1
        + (-2.0 * t3 + 3.0 * t2) * y[2]
        + (t3 - t2) * h[1] * m2
}

#[test]
fn cubic_in_ln_argument_between_entries() {
    // Between 8990 and 9100, across the omitted misprint at 9000, with
    // neighbours 8980 (9.5221) and 9200 (9.5259) (p. 7); and between 100
    // and 101 with neighbours 99 (8.1727) and 102 (8.1780) (p. 2).
    let g1 = G1Drag::new();
    for (arguments, printed) in [
        (
            [8980.0, 8990.0, 9100.0, 9200.0],
            [9.5221, 9.5223, 9.5242, 9.5259],
        ),
        (
            [99.0, 100.0, 101.0, 102.0],
            [8.1727, 8.1745, 8.1763, 8.1780],
        ),
    ] {
        let x = arguments.map(f64::ln);
        let y = printed.map(|l: f64| l - 10.0);
        for t in [0.25, 0.5, 0.9] {
            let argument: f64 = arguments[1] + t * (arguments[2] - arguments[1]);
            let l = 10.0 + hermite_through(x, y, argument.ln());
            let expected = drag_coefficient_from_printed(l, (100.0 * argument).sqrt());
            let actual = g1.drag_coefficient(mach_of_argument(argument)).unwrap();
            assert!(rel(actual, expected) < 1e-12, "argument {argument}");
            // Within the printed rounding of linear interpolation.
            let linear = printed[1] + t * (printed[2] - printed[1]);
            assert!((l - linear).abs() < 5e-5, "argument {argument}");
        }
    }
    // At 9000 the misprinted 9.5207 would give a value 0.4 % lower than
    // the interpolated one; the function follows the neighbours.
    let at_9000 = g1.drag_coefficient(mach_of_argument(9000.0)).unwrap();
    let misprint = drag_coefficient_from_printed(9.5207, 3000.0);
    assert!(at_9000 > misprint * 1.003);
}

#[test]
fn reproduces_mccoy_table_6_1() {
    // McCoy, Modern Exterior Ballistics, Table 6.1 (p. 112), column C_D1,
    // printed to three decimals. Tolerance 0.0006: the print's rounding
    // ±0.0005 plus the rounding of the 1924 table (four decimals in
    // log₁₀ G, ±0.5e-4 · ln 10 = ±1.15e-4 relative, ±0.00006 at C_D 0.48;
    // the interpolation error is smaller).
    let table = [
        (0.5, 0.203),
        (0.6, 0.203),
        (0.7, 0.217),
        (0.8, 0.255),
        (0.9, 0.342),
        (0.95, 0.408),
        (1.0, 0.481),
        (1.05, 0.543),
        (1.1, 0.588),
        (1.2, 0.639),
        (1.3, 0.659),
        (1.4, 0.663),
        (1.5, 0.657),
        (1.6, 0.647),
        (1.8, 0.621),
        (2.0, 0.593),
        (2.2, 0.569),
        (2.5, 0.540),
        (3.0, 0.513),
        (3.5, 0.504),
        (4.0, 0.501),
    ];
    let g1 = G1Drag::new();
    let mut worst: f64 = 0.0;
    for (mach, printed) in table {
        let difference = (g1.drag_coefficient(mach).unwrap() - printed).abs();
        assert!(difference <= 6e-4, "Mach {mach}: {difference}");
        worst = worst.max(difference);
    }
    // Most rows are inside the bare print rounding; the worst (Mach 1.0)
    // exceeds it only by the 1924 table's own rounding.
    assert!(worst > 5e-4, "{worst}");
    // McCoy's Mach 0 row (.263) lies below the table's first argument.
    assert!(matches!(
        g1.drag_coefficient(0.0),
        Err(Error::MachOutOfRange { .. })
    ));
}

/// The four Siacci functions S, T, I, A at the requested velocities
/// (ft/s), integrated from `top` down by classical fourth-order
/// Runge–Kutta in v with steps of at most `h`, aligned with each requested
/// velocity. With f(v) the retardation (ft/s², C = 1 lb/in²), McCoy
/// (6.20)–(6.23):
///
///   dS/d(−v) = v/f,  dT/d(−v) = 1/f,  dI/d(−v) = 2g/(v f),
///   dA/d(−v) = I v/f,
///
/// all four zero at `top`.
fn siacci_functions(
    retardation: &dyn Fn(f64) -> f64,
    top: f64,
    rows: &[f64],
    h: f64,
) -> Vec<[f64; 4]> {
    // g used for McCoy's Siacci tables, ft/s² (§6.4, p. 101).
    const G: f64 = 32.16;
    let f = |v: f64, y: [f64; 4]| {
        let r = retardation(v);
        [v / r, 1.0 / r, 2.0 * G / (v * r), y[2] * v / r]
    };
    let add = |y: [f64; 4], k: [f64; 4], s: f64| {
        [
            y[0] + s * k[0],
            y[1] + s * k[1],
            y[2] + s * k[2],
            y[3] + s * k[3],
        ]
    };
    let mut y = [0.0; 4];
    let mut v = top;
    let mut at = Vec::new();
    for &stop in rows {
        let n = ((v - stop) / h).ceil().max(1.0);
        let step = (v - stop) / n;
        for k in 0..n as u32 {
            let vk = v - f64::from(k) * step;
            let k1 = f(vk, y);
            let k2 = f(vk - step / 2.0, add(y, k1, step / 2.0));
            let k3 = f(vk - step / 2.0, add(y, k2, step / 2.0));
            let k4 = f(vk - step, add(y, k3, step));
            for c in 0..4 {
                y[c] += step / 6.0 * (k1[c] + 2.0 * k2[c] + 2.0 * k3[c] + k4[c]);
            }
        }
        v = stop;
        at.push(y);
    }
    at
}

#[test]
fn integrates_to_mccoy_g1_siacci_tables() {
    // McCoy, Modern Exterior Ballistics, G1 Siacci tables, rows
    // (V ft/s, S, A, I, T, printed page), digits as printed; all four
    // functions are zero at 4500 ft/s. (The fourth column of the G1 pages
    // is headed "T(V)" but holds I(V), as the units on the title page and
    // the magnitudes show.)
    let table: [(f64, f64, f64, f64, f64, u32); 12] = [
        (4000.0, 1145.8, 2.26, 0.00410, 0.270, 120),
        (3500.0, 2433.1, 11.19, 0.01003, 0.614, 120),
        (3000.0, 3886.8, 31.93, 0.01897, 1.063, 121),
        (2500.0, 5520.5, 73.71, 0.03303, 1.660, 121),
        (2000.0, 7355.7, 154.46, 0.05674, 2.481, 122),
        (1500.0, 9518.0, 322.97, 0.10360, 3.732, 122),
        (1200.0, 11250.2, 552.76, 0.16637, 5.029, 123),
        (1100.0, 12081.9, 707.58, 0.20708, 5.755, 123),
        (1000.0, 13283.2, 997.45, 0.27778, 6.903, 123),
        (900.0, 15067.6, 1603.63, 0.40612, 8.789, 123),
        (800.0, 17513.1, 2854.86, 0.62574, 11.677, 123),
        (500.0, 28676.2, 18665.25, 2.49297, 29.519, 123),
    ];
    // Units of the last printed digit of S, A, I, T.
    let (us, ua, ui, ut) = (0.1, 0.01, 1e-5, 1e-3);
    // Retardation of the C = 1 lb/in² projectile in McCoy's units:
    // f = π ρ₀ C_D v² / 1152 with ρ₀ = 0.075126 lb/ft³ (§6.4, p. 101, and
    // McCoy (5.2)–(5.3) with m/d² = 144 lb/ft²).
    let g1 = G1Drag::new();
    let retardation = |v: f64| {
        std::f64::consts::PI * 0.075126 * g1.drag_coefficient(v / A0_FPS).unwrap() * v * v / 1152.0
    };
    let rows: Vec<f64> = table.iter().map(|t| t.0).collect();
    let fine = siacci_functions(&retardation, 4500.0, &rows, 0.25);
    let coarse = siacci_functions(&retardation, 4500.0, &rows, 0.5);
    for (k, &(v, s, a, i, t, page)) in table.iter().enumerate() {
        let [cs, ct, ci, ca] = fine[k];
        // The quadrature is converged far below the tolerances (the
        // integrand has a slope change at every table entry, so RK4
        // converges more slowly than for a smooth one).
        for c in 0..4 {
            assert!(rel(coarse[k][c], fine[k][c]) < 1e-6, "V {v} component {c}");
        }
        // Tolerance: half a unit of the last printed digit plus a relative
        // allowance, 1e-4 down to 800 ft/s and 5e-4 at 500 ft/s. McCoy's
        // tables were computed by Simpson's rule in 10 ft/s steps from his
        // own G1 tabulation, not from the 1924 table; measured beyond the
        // half unit, the two agree within 5.3e-5 (S at 4000 ft/s) down to
        // 800 ft/s and within 3.1e-4 (A) at 500 ft/s, where the
        // differences of the subsonic drag curves have accumulated.
        let allowance = if v < 800.0 { 5e-4 } else { 1e-4 };
        let within = |computed: f64, printed: f64, unit: f64| {
            (computed - printed).abs() <= 0.5 * unit + allowance * printed
        };
        assert!(within(cs, s, us), "S({v}) p. {page}: {cs} vs {s}");
        assert!(within(ca, a, ua), "A({v}) p. {page}: {ca} vs {a}");
        assert!(within(ci, i, ui), "I({v}) p. {page}: {ci} vs {i}");
        assert!(within(ct, t, ut), "T({v}) p. {page}: {ct} vs {t}");
    }
}

#[test]
fn range_errors_at_both_ends() {
    let g1 = G1Drag::new();
    let (min, max) = g1.mach_range();
    // Arguments 1 and 32900: v = 10 m/s and √3 290 000 m/s.
    assert!(rel(min, 10.0 / A0_MPS) < 1e-15);
    assert!(rel(max, 3_290_000f64.sqrt() / A0_MPS) < 1e-15);
    assert!((min - 0.0293).abs() < 1e-4 && (max - 5.312).abs() < 1e-3);
    assert!(g1.drag_coefficient(min).is_ok());
    assert!(g1.drag_coefficient(max).is_ok());
    for mach in [
        0.0,
        min * (1.0 - 1e-12),
        max * (1.0 + 1e-12),
        -1.0,
        f64::NAN,
        f64::INFINITY,
    ] {
        match g1.drag_coefficient(mach) {
            Err(Error::MachOutOfRange {
                min: lo, max: hi, ..
            }) => {
                assert_eq!((lo, hi), (min, max));
            }
            other => panic!("Mach {mach}: {other:?}"),
        }
    }
    let message = g1.drag_coefficient(6.0).unwrap_err().to_string();
    assert!(message.contains("drag model"), "{message}");
}

#[test]
fn continuous_across_entries() {
    // The interpolation of log₁₀ G is continuous: approaching a
    // tabulated argument from either side gives its printed value. Checked
    // at entries where the step changes (2010, 8990, 9100) and elsewhere.
    let g1 = G1Drag::new();
    for (argument, l) in [
        (2010.0_f64, 9.2986),
        (8990.0, 9.5223),
        (9100.0, 9.5242),
        (100.0, 8.1745),
        (20000.0, 9.6769),
    ] {
        let at = drag_coefficient_from_printed(l, (100.0 * argument).sqrt());
        for side in [-1.0, 1.0] {
            let near = g1
                .drag_coefficient(mach_of_argument(argument * (1.0 + side * 1e-10)))
                .unwrap();
            assert!(rel(near, at) < 1e-9, "argument {argument}, side {side}");
        }
        // The slope is continuous too: second-order one-sided difference
        // quotients over 1e-8 relative in Mach agree (a jump in slope, as
        // linear interpolation of the rounded values has, would show as a
        // difference of order the slope itself).
        let m = mach_of_argument(argument);
        let e = 1e-8 * m;
        let cd = |x: f64| g1.drag_coefficient(x).unwrap();
        let left = (3.0 * cd(m) - 4.0 * cd(m - e) + cd(m - 2.0 * e)) / (2.0 * e);
        let right = (-3.0 * cd(m) + 4.0 * cd(m + e) - cd(m + 2.0 * e)) / (2.0 * e);
        assert!(
            (left - right).abs() < 1e-4 * left.abs().max(1e-3),
            "argument {argument}: slopes {left} and {right}"
        );
    }
}

fn adaptive(relative: f64) -> Integrator {
    let absolute = 10.0 * relative;
    Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(relative)
            .with_position(Length::from_meters(absolute))
            .with_velocity(Velocity::from_meters_per_second(absolute))
            .with_spin(AngularVelocity::from_radians_per_second(absolute)),
    )
}

fn fixed(step: f64) -> Integrator {
    Integrator::FixedRungeKutta4 {
        step: Time::from_seconds(step),
    }
}

#[test]
fn trajectory_converges_through_transonic() {
    // A G1 ballistic coefficient of 0.45 lb/in² at 2800 ft/s slows from
    // Mach 2.5 to below Mach 1 within 1500 yd in the standard atmosphere.
    let ranges: Vec<Length> = (1..=15)
        .map(|k| Length::from_yards(100.0 * f64::from(k)))
        .collect();
    let shot = |integrator: Integrator, muzzle: f64| {
        Shot::new(
            Projectile::new(
                G1Drag::new(),
                BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.45)).unwrap(),
            ),
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(muzzle),
        )
        .with_elevation(Angle::from_moa(45.0))
        .with_integrator(integrator)
        .trajectory(&ranges)
        .unwrap()
    };
    let reference = shot(adaptive(1e-13), 2800.0);
    let default = shot(Integrator::default(), 2800.0);
    let faster = shot(adaptive(1e-13), 2801.0);
    assert!(reference.last().unwrap().velocity.feet_per_second() < 1100.0);
    // The tight reference agrees with fixed-step RK4 at 50 µs (an
    // independent integration without error control) far below the
    // default-tolerance error. Measured: 1.4e-9 m, 6.1e-11 relative.
    let fixed_step = shot(fixed(50e-6), 2800.0);
    for (r, x) in reference.iter().zip(&fixed_step) {
        assert!((r.height.meters() - x.height.meters()).abs() < 1e-8);
        assert!(
            rel(
                r.velocity.meters_per_second(),
                x.velocity.meters_per_second()
            ) < 1e-9
        );
    }
    for ((d, r), f) in default.iter().zip(&reference).zip(&faster) {
        let speed = r.velocity.meters_per_second();
        let error = (d.height.meters() - r.height.meters()).abs();
        let effect = (f.height.meters() - r.height.meters()).abs();
        let speed_error = (d.velocity.meters_per_second() - speed).abs();
        let speed_effect = (f.velocity.meters_per_second() - speed).abs();
        // Measured: height error up to 1.3e-7 m, speed 9.0e-9 relative,
        // time 2.9e-9 relative; effect/error at least 1.9e5 in height and
        // 4.6e4 in speed (with linear interpolation of the table the errors
        // were 1.1e-6 m and 2.3e-7).
        assert!(error < 1e-6, "height error {error} at {:?}", r.range);
        assert!(speed_error < 3e-8 * speed, "speed error {speed_error}");
        assert!(rel(d.time.seconds(), r.time.seconds()) < 1e-8);
        assert!(error * 100.0 < effect, "error {error}, effect {effect}");
        assert!(
            speed_error * 100.0 < speed_effect,
            "{speed_error} vs {speed_effect}"
        );
    }
}

#[test]
fn trajectory_error_falls_with_tolerance() {
    // With a continuous slope the adaptive integrator's error falls
    // steadily as the tolerance is tightened: maximum relative speed error
    // over 1500 yd against relative tolerance 1e-14.
    let ranges: Vec<Length> = (1..=15)
        .map(|k| Length::from_yards(100.0 * f64::from(k)))
        .collect();
    let speeds = |integrator: Integrator| -> Vec<f64> {
        Shot::new(
            Projectile::new(
                G1Drag::new(),
                BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.45)).unwrap(),
            ),
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(2800.0),
        )
        .with_elevation(Angle::from_moa(45.0))
        .with_integrator(integrator)
        .trajectory(&ranges)
        .unwrap()
        .iter()
        .map(|p| p.velocity.meters_per_second())
        .collect()
    };
    let reference = speeds(adaptive(1e-14));
    let mut previous = f64::INFINITY;
    for tolerance in [1e-10, 1e-11, 1e-12, 1e-13] {
        let error = speeds(adaptive(tolerance))
            .iter()
            .zip(&reference)
            .map(|(a, b)| rel(*a, *b))
            .fold(0.0, f64::max);
        // Measured: 9.0e-9, 2.5e-9, 3.4e-10 and 6.6e-11, a factor of 3.6
        // to 7.4 per decade.
        assert!(error < 0.4 * previous, "tolerance {tolerance}: {error}");
        assert!(error < 1e3 * tolerance, "tolerance {tolerance}: {error}");
        previous = error;
    }
}

#[test]
fn trajectory_with_army_standard_metro() {
    // The function is usable with every atmosphere; with Army Standard
    // Metro the trajectory runs to the end of the requested ranges.
    let shot = Shot::new(
        Projectile::new(
            G1Drag::new(),
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.3)).unwrap(),
        ),
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(60.0));
    let points = shot.trajectory(&[Length::from_yards(1500.0)]).unwrap();
    assert!(points[0].velocity.feet_per_second() < 1000.0);
}

#[test]
fn model_defining_constants() {
    // 1.2034 kg/m³ (War Department Document No. 1107, p. ix) and
    // 1120.27 ft/s.
    assert!(
        rel(
            G1Drag::standard_density().kilograms_per_cubic_meter(),
            RHO_0_SI
        ) < 1e-15
    );
    assert!(rel(G1Drag::reference_speed_of_sound().feet_per_second(), A0_FPS) < 1e-15);
    assert!(
        rel(
            G1Drag::reference_speed_of_sound().meters_per_second(),
            341.458_296
        ) < 1e-15
    );
}

#[cfg(feature = "serde")]
#[test]
fn serde_round_trip() {
    let json = serde_json::to_string(&G1Drag::new()).unwrap();
    assert_eq!(
        serde_json::from_str::<G1Drag>(&json).unwrap(),
        G1Drag::new()
    );
}
