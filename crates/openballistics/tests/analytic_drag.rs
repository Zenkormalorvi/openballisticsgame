// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Tests of the built-in analytic drag functions against their published
//! sources:
//!
//! - J. M. Ingalls, *Ingalls' Ballistic Tables*, Artillery Circular M
//!   (revised 1917), Government Printing Office, 1918: the retardation law
//!   (p. IV) and Table I (pp. 3–29).
//! - D. G. Miller, *Ballistics Tables for Spheres 7.5 to 25 mm (0.3 to 1 in.)
//!   in Diameter*, UCRL-52755, Lawrence Livermore Laboratory, 1979: Table 1
//!   (p. 6), the Siacci functions (eqs. (15)–(20)) and Table M.
//! - R. L. McCoy, *Modern Exterior Ballistics*, Table 6.1 (p. 112).
//!
//! Every expected value is either a printed number from these sources or a
//! closed form evaluated here from the printed coefficients; none comes from
//! the code under test.

use openballistics::Error;
use openballistics::atmosphere::ArmyStandardMetro;
use openballistics::drag::{DragModel, IngallsDrag, SmallSphereDrag};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Projectile, Shot,
};
use openballistics::units::{Angle, AngularVelocity, ArealDensity, Length, Velocity};

/// Army Standard Metro speed of sound, ft/s (Miller, UCRL-52755, p. 6).
const A_S: f64 = 1120.27;
/// Army Standard Metro density, lb/ft³ (Miller, UCRL-52755, p. 6).
const RHO_0: f64 = 0.075126;
/// Gravity of both sets of tables, ft/s² (Ingalls, p. X; Miller's tables
/// fit the same value).
const G: f64 = 32.16;

/// Ingalls zones as `(upper ft/s, lower ft/s, printed mantissa, printed
/// characteristic offset, n)`, from p. IV. A printed log "7.6090480 − 10"
/// means log₁₀ A = 7.6090480 − 10 = −2.3909520, so A = 10^−2.3909520
/// = 4.0648825e-3; zone 5 is printed "6.8018712 − 20", log₁₀ A =
/// −13.1981288, A = 6.3368175e-14.
const INGALLS: [(f64, f64, f64, f64, f64); 7] = [
    (3600.0, 2600.0, 7.6090480, 10.0, 1.55),
    (2600.0, 1800.0, 7.0961978, 10.0, 1.7),
    (1800.0, 1370.0, 6.1192596, 10.0, 2.0),
    (1370.0, 1230.0, 2.9809023, 10.0, 3.0),
    (1230.0, 970.0, 6.8018712, 20.0, 5.0),
    (970.0, 790.0, 2.7734430, 10.0, 3.0),
    (790.0, 0.0, 5.6698914, 10.0, 2.0),
];

/// Miller's Table 1 as `(highest ft/s, lowest ft/s, a, b × 10⁴)`.
const SPHERE: [(f64, f64, f64, f64); 10] = [
    (4481.1, 1848.4, 1.06968, -0.32287),
    (1848.4, 1568.4, 0.86480, 0.78552),
    (1568.4, 1400.3, 0.68011, 1.9631),
    (1400.3, 1232.3, 0.34654, 4.3452),
    (1232.3, 1120.3, 0.17783, 5.7143),
    (1120.3, 829.0, -0.09732, 8.1703),
    (829.0, 739.4, 0.14515, 5.2455),
    (739.4, 112.0, 0.43518, 1.3230),
    (112.0, 44.8, 0.36667, 7.4405),
    (44.8, 1.0, 0.34000, 13.3900),
];

/// The Ingalls retardation R = A vⁿ (ft/s², C = 1 lb/in²) of one zone.
fn ingalls_retardation(zone: usize, v: f64) -> f64 {
    let (_, _, mantissa, offset, n) = INGALLS[zone];
    10f64.powf(mantissa - offset) * v.powf(n)
}

/// C_D from a retardation law: C_D = 1152 R / (π ρ₀ v²) (Miller (A11)).
fn drag_coefficient_from_retardation(r: f64, v: f64) -> f64 {
    1152.0 * r / (std::f64::consts::PI * RHO_0 * v * v)
}

fn sphere_closed_form(zone: usize, v: f64) -> f64 {
    let (_, _, a, b) = SPHERE[zone];
    a + b * 1e-4 * v
}

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

#[test]
fn ingalls_coefficients_decode_as_transcribed() {
    // Decoded A of each zone as listed in the verified transcription of
    // p. IV (8 significant figures).
    let decoded = [
        4.0648825e-03,
        1.2479518e-03,
        1.3160112e-04,
        9.5697876e-08,
        6.3368175e-14,
        5.9353044e-08,
        4.6761819e-05,
    ];
    for (zone, a) in decoded.iter().enumerate() {
        let (_, _, mantissa, offset, _) = INGALLS[zone];
        assert!(rel(10f64.powf(mantissa - offset), *a) < 1e-7, "zone {zone}");
    }
}

#[test]
fn ingalls_matches_the_closed_form_inside_each_zone() {
    let ingalls = IngallsDrag::new();
    for (zone, &(upper, lower, ..)) in INGALLS.iter().enumerate() {
        for t in [0.01, 0.37, 0.5, 0.93, 0.999] {
            let v = lower + t * (upper - lower);
            let expected = drag_coefficient_from_retardation(ingalls_retardation(zone, v), v);
            let actual = ingalls.drag_coefficient(v / A_S).unwrap();
            assert!(rel(actual, expected) < 1e-13, "zone {zone}, v {v}");
        }
    }
    // Mach 0: the zone-7 C_D is constant, 1152 A₇ / (π ρ₀).
    let at_rest = 1152.0 * 10f64.powf(5.6698914 - 10.0) / (std::f64::consts::PI * RHO_0);
    assert!(rel(ingalls.drag_coefficient(0.0).unwrap(), at_rest) < 1e-13);
}

#[test]
fn ingalls_zone_boundaries_belong_to_the_slower_zone() {
    // The circular prints "upper > v > lower" for every zone, so a boundary
    // velocity is assigned by convention; this library gives it to the
    // slower zone. The jump between the two zones' laws at each boundary is
    // computed from the printed coefficients.
    let ingalls = IngallsDrag::new();
    let mut largest_jump: f64 = 0.0;
    for (zone, &(_, b, ..)) in INGALLS.iter().enumerate().take(6) {
        let faster = drag_coefficient_from_retardation(ingalls_retardation(zone, b), b);
        let slower = drag_coefficient_from_retardation(ingalls_retardation(zone + 1, b), b);
        let at = ingalls.drag_coefficient(b / A_S).unwrap();
        // b / A_S · A_S may differ from b by an ulp; either way the zone is
        // decided by the library's own product, so compare with the law of
        // the zone it must fall in, at that velocity.
        let v = b / A_S * A_S;
        let expected = if v > b {
            drag_coefficient_from_retardation(ingalls_retardation(zone, v), v)
        } else {
            drag_coefficient_from_retardation(ingalls_retardation(zone + 1, v), v)
        };
        assert!(rel(at, expected) < 1e-13, "boundary {b}");
        // Just above and just below the boundary.
        let above = ingalls.drag_coefficient((b + 1e-6) / A_S).unwrap();
        let below = ingalls.drag_coefficient((b - 1e-6) / A_S).unwrap();
        assert!(rel(above, faster) < 1e-8, "above {b}");
        assert!(rel(below, slower) < 1e-8, "below {b}");
        largest_jump = largest_jump.max(rel(faster, slower));
    }
    // The zones join within 0.5 % (largest 0.46 %, at 970 ft/s).
    assert!(largest_jump < 5e-3 && largest_jump > 4e-3, "{largest_jump}");
}

#[test]
fn ingalls_reproduces_mccoy_table_6_1() {
    // McCoy, Modern Exterior Ballistics, Table 6.1 (p. 112), column C_D ING,
    // printed to three decimals.
    let table = [
        (0.0, 0.228),
        (0.5, 0.228),
        (0.6, 0.228),
        (0.7, 0.228),
        (0.8, 0.260),
        (0.9, 0.317),
        (0.95, 0.373),
        (1.0, 0.435),
        (1.05, 0.503),
        (1.1, 0.576),
        (1.2, 0.628),
        (1.3, 0.642),
        (1.4, 0.642),
        (1.5, 0.642),
        (1.6, 0.642),
        (1.8, 0.621),
        (2.0, 0.602),
        (2.2, 0.585),
        (2.5, 0.558),
        (3.0, 0.514),
    ];
    let ingalls = IngallsDrag::new();
    for (mach, printed) in table {
        let cd = ingalls.drag_coefficient(mach).unwrap();
        assert!(
            (cd - printed).abs() <= 5e-4 + 1e-12,
            "Mach {mach}: {cd} vs {printed}"
        );
    }
    // The table's rows at Mach 3.5 (.479) and 4.0 (.451) lie above
    // 3600 ft/s, beyond the law of the circular; they are not extrapolated.
    for mach in [3.5, 4.0] {
        assert!(matches!(
            ingalls.drag_coefficient(mach),
            Err(Error::MachOutOfRange { .. })
        ));
    }
}

/// The four Siacci functions S, T, I, A at the requested velocities,
/// integrated from `top` down by classical fourth-order Runge–Kutta in v
/// with steps of at most `h` ft/s, aligned with each requested velocity and
/// each zone boundary. With f(v) the retardation (ft/s², C = 1 lb/in²):
///
///   dS/d(−v) = v/f,  dT/d(−v) = 1/f,  dI/d(−v) = 2g/(v f),
///   dA/d(−v) = I v/f,
///
/// from S = T = A = 0 and I = `i_top` at `top` (Ingalls, p. V and
/// formulas (6)–(9), p. XI; Miller, eqs. (15)–(20)).
fn siacci_functions(
    retardation: &dyn Fn(f64) -> f64,
    top: f64,
    i_top: f64,
    boundaries: &[f64],
    rows: &[f64],
    h: f64,
) -> Vec<[f64; 4]> {
    let lowest = rows.iter().copied().fold(f64::INFINITY, f64::min);
    let mut stops: Vec<f64> = rows
        .iter()
        .copied()
        .chain(
            boundaries
                .iter()
                .copied()
                .filter(|&b| b < top && b > lowest),
        )
        .collect();
    stops.sort_by(|a, b| b.partial_cmp(a).unwrap());
    stops.dedup();
    // The integrand of a segment [lo, hi] is evaluated strictly inside it
    // (ends moved inward by 1e-11 relative), so that at a zone boundary each
    // side uses its own zone's law.
    let f = |v: f64, y: [f64; 4], lo: f64, hi: f64| {
        let r = retardation(v.clamp(lo * (1.0 + 1e-11), hi * (1.0 - 1e-11)));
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
    let mut y = [0.0, 0.0, i_top, 0.0];
    let mut v = top;
    let mut at = Vec::new();
    for &stop in &stops {
        let n = ((v - stop) / h).ceil().max(1.0);
        let step = (v - stop) / n;
        for k in 0..n as u32 {
            let vk = v - f64::from(k) * step;
            let k1 = f(vk, y, stop, v);
            let k2 = f(vk - step / 2.0, add(y, k1, step / 2.0), stop, v);
            let k3 = f(vk - step / 2.0, add(y, k2, step / 2.0), stop, v);
            let k4 = f(vk - step, add(y, k3, step), stop, v);
            for c in 0..4 {
                y[c] += step / 6.0 * (k1[c] + 2.0 * k2[c] + 2.0 * k3[c] + k4[c]);
            }
        }
        v = stop;
        if rows.contains(&stop) {
            at.push(y);
        }
    }
    at
}

/// Retardation of the C = 1 lb/in² projectile rebuilt from a library drag
/// model: R = π ρ₀ C_D(v / a_s) v² / 1152 (Miller (A11)).
fn retardation_of(model: &dyn DragModel) -> impl Fn(f64) -> f64 + '_ {
    move |v| {
        std::f64::consts::PI * RHO_0 * model.drag_coefficient(v / A_S).unwrap() * v * v / 1152.0
    }
}

#[test]
fn ingalls_integrates_to_table_i() {
    // Ingalls Table I rows (u, S, A, I, T), digits as printed. S, A and T
    // are zero at 3600 ft/s; I(3600) = 0.03138.
    let table: [(f64, f64, f64, f64, f64); 13] = [
        (3000.0, 1715.7, 62.10, 0.04163, 0.522),
        (2500.0, 3297.6, 138.07, 0.05524, 1.100),
        (2000.0, 5106.1, 257.57, 0.07864, 1.909),
        (1500.0, 7304.2, 477.87, 0.12637, 3.182),
        (1200.0, 9078.6, 754.92, 0.19070, 4.511),
        (1100.0, 9986.6, 947.67, 0.23517, 5.304),
        (1000.0, 11294.7, 1304.05, 0.31212, 6.554),
        (900.0, 13149.0, 2001.92, 0.44524, 8.512),
        (800.0, 15489.1, 3279.89, 0.65525, 11.275),
        (600.0, 21638.7, 9633.68, 1.49080, 20.182),
        (400.0, 30309.5, 31529.0, 3.87879, 38.003),
        (200.0, 45132.4, 163190.0, 16.7739, 91.465),
        (100.0, 59955.4, 708495.0, 68.3545, 198.39),
    ];
    // Unit of the last printed digit of (S, A, I, T) in each row.
    let units: [(f64, f64, f64, f64); 13] = [
        (0.1, 0.01, 1e-5, 1e-3),
        (0.1, 0.01, 1e-5, 1e-3),
        (0.1, 0.01, 1e-5, 1e-3),
        (0.1, 0.01, 1e-5, 1e-3),
        (0.1, 0.01, 1e-5, 1e-3),
        (0.1, 0.01, 1e-5, 1e-3),
        (0.1, 0.01, 1e-5, 1e-3),
        (0.1, 0.01, 1e-5, 1e-3),
        (0.1, 0.01, 1e-5, 1e-3),
        (0.1, 0.01, 1e-5, 1e-3),
        (0.1, 0.1, 1e-5, 1e-3),
        (0.1, 1.0, 1e-4, 1e-3),
        (0.1, 1.0, 1e-4, 1e-2),
    ];
    let ingalls = IngallsDrag::new();
    let r = retardation_of(&ingalls);
    let boundaries: Vec<f64> = INGALLS.iter().map(|z| z.1).collect();
    let rows: Vec<f64> = table.iter().map(|t| t.0).collect();
    let fine = siacci_functions(&r, 3600.0, 0.03138, &boundaries, &rows, 0.05);
    let coarse = siacci_functions(&r, 3600.0, 0.03138, &boundaries, &rows, 0.1);
    for (k, (&(u, s, a, i, t), &(us, ua, ui, ut))) in table.iter().zip(units.iter()).enumerate() {
        let [cs, ct, ci, ca] = fine[k];
        // The quadrature itself is converged far below the tolerances.
        for c in 0..4 {
            assert!(rel(coarse[k][c], fine[k][c]) < 1e-9, "u {u} component {c}");
        }
        // Tolerance: 1.5 units of the last printed digit (rounding of the
        // printed value and of the 1917 seven-figure computation); for I
        // and A also the rounding of the printed I(3600) = 0.03138
        // (±0.5e-5), which shifts I by up to 0.5e-5 and A by 0.5e-5 · S.
        assert!((cs - s).abs() <= 1.5 * us, "S({u}) {cs} vs {s}");
        assert!((ct - t).abs() <= 1.5 * ut, "T({u}) {ct} vs {t}");
        assert!((ci - i).abs() <= 1.5 * ui + 0.5e-5, "I({u}) {ci} vs {i}");
        assert!(
            (ca - a).abs() <= 1.5 * ua + 0.5e-5 * s,
            "A({u}) {ca} vs {a}"
        );
    }
}

#[test]
fn sphere_matches_the_closed_form_inside_each_zone() {
    let sphere = SmallSphereDrag::new();
    for (zone, &(upper, lower, ..)) in SPHERE.iter().enumerate() {
        for t in [0.01, 0.37, 0.5, 0.93, 0.999] {
            let v = lower + t * (upper - lower);
            let expected = sphere_closed_form(zone, v);
            let actual = sphere.drag_coefficient(v / A_S).unwrap();
            assert!(rel(actual, expected) < 1e-13, "zone {zone}, v {v}");
        }
    }
    // The ends of the table: v = 4481.1 and 1.0 ft/s.
    let top = sphere.drag_coefficient(4481.1 / A_S).unwrap();
    assert!(rel(top, sphere_closed_form(0, 4481.1)) < 1e-13);
    let bottom = sphere.drag_coefficient(1.0 / A_S).unwrap();
    assert!(rel(bottom, sphere_closed_form(9, 1.0)) < 1e-13);
}

#[test]
fn sphere_is_continuous_at_zone_boundaries() {
    // Table 1's segments meet to within the rounding of the printed
    // coefficients: computed from the coefficients, the largest step is
    // 1.6e-5 (at 44.8 ft/s).
    let sphere = SmallSphereDrag::new();
    for (zone, &(_, b, ..)) in SPHERE.iter().enumerate().take(9) {
        let faster = sphere_closed_form(zone, b);
        let slower = sphere_closed_form(zone + 1, b);
        assert!((faster - slower).abs() < 2e-5, "boundary {b}");
        let (up, down) = (b * (1.0 + 1e-9), b * (1.0 - 1e-9));
        let above = sphere.drag_coefficient(up / A_S).unwrap();
        let below = sphere.drag_coefficient(down / A_S).unwrap();
        assert!(
            rel(above, sphere_closed_form(zone, up)) < 1e-13,
            "above {b}"
        );
        assert!(
            rel(below, sphere_closed_form(zone + 1, down)) < 1e-13,
            "below {b}"
        );
    }
}

#[test]
fn sphere_integrates_to_table_m() {
    // Miller's Table M rows (U, S, T, I, A), digits as printed; all four
    // functions are zero at 3000 ft/s.
    let table: [(f64, f64, f64, f64, f64); 12] = [
        (2500.0, 907.1, 0.3316, 0.00782, 3.331),
        (2000.0, 1999.2, 0.8209, 0.02198, 19.027),
        (1500.0, 3405.7, 1.6364, 0.05260, 69.417),
        (1200.0, 4582.4, 2.5173, 0.09519, 154.510),
        (1100.0, 5091.9, 2.9611, 0.12007, 209.159),
        (1000.0, 5704.7, 3.5461, 0.15602, 293.403),
        (900.0, 6463.9, 4.3476, 0.21050, 431.822),
        (800.0, 7427.2, 5.4849, 0.29696, 674.595),
        (500.0, 11829.2, 12.5348, 1.03636, 3359.356),
        (200.0, 21181.4, 43.3405, 8.00902, 36267.196),
        (100.0, 28640.2, 97.2572, 34.07221, 171452.675),
        (10.0, 57778.7, 1279.6142, 4309.77665, 27773081.505),
    ];
    // Units of the last printed digit of S, T, I, A.
    let (us, ut, ui, ua) = (0.1, 1e-4, 1e-5, 1e-3);
    let sphere = SmallSphereDrag::new();
    let r = retardation_of(&sphere);
    let boundaries: Vec<f64> = SPHERE.iter().map(|z| z.1).collect();
    let rows: Vec<f64> = table.iter().map(|t| t.0).collect();
    let fine = siacci_functions(&r, 3000.0, 0.0, &boundaries, &rows, 0.02);
    let coarse = siacci_functions(&r, 3000.0, 0.0, &boundaries, &rows, 0.04);
    for (k, &(u, s, t, i, a)) in table.iter().enumerate() {
        let [cs, ct, ci, ca] = fine[k];
        for c in 0..4 {
            assert!(rel(coarse[k][c], fine[k][c]) < 1e-9, "u {u} component {c}");
        }
        // Tolerance: 1.5 units of the last printed digit, plus a uniform
        // relative 2e-5 for S, T, I and 4e-5 for A. Table M is uniformly
        // larger than this reconstruction by 1.2e-5 in S, T, I and 2.5e-5
        // in A at low speed: the signature of a scale factor K = 1152/(π ρ₀)
        // about 1.2e-5 larger than the one from the printed
        // ρ₀ = 0.075126 lb/ft³ (S, T, I scale with K, A with K²). C_D
        // itself (Table 1) does not depend on ρ₀.
        assert!((cs - s).abs() <= 1.5 * us + 2e-5 * s, "S({u}) {cs} vs {s}");
        assert!((ct - t).abs() <= 1.5 * ut + 2e-5 * t, "T({u}) {ct} vs {t}");
        assert!((ci - i).abs() <= 1.5 * ui + 2e-5 * i, "I({u}) {ci} vs {i}");
        assert!((ca - a).abs() <= 1.5 * ua + 4e-5 * a, "A({u}) {ca} vs {a}");
    }
}

#[test]
fn sphere_compared_with_mccoy_g_sp() {
    // McCoy, Modern Exterior Ballistics, Table 6.1 (p. 112), column C_D SP.
    // Miller's small-sphere function is a different fit (different data);
    // the agreement found is recorded here as it is, not as an equivalence.
    let g_sp = [
        (0.5, 0.497),
        (0.6, 0.526),
        (0.7, 0.592),
        (0.8, 0.661),
        (0.9, 0.737),
        (0.95, 0.776),
        (1.0, 0.814),
        (1.05, 0.851),
        (1.1, 0.887),
        (1.2, 0.951),
        (1.3, 0.991),
        (1.4, 1.003),
        (1.5, 1.008),
        (1.6, 1.009),
        (1.8, 1.007),
        (2.0, 1.001),
        (2.2, 0.994),
        (2.5, 0.981),
        (3.0, 0.961),
        (3.5, 0.943),
        (4.0, 0.928),
    ];
    let sphere = SmallSphereDrag::new();
    let mut largest_subsonic: f64 = 0.0;
    for (mach, printed) in g_sp {
        let difference = (sphere.drag_coefficient(mach).unwrap() - printed).abs();
        // Within 0.005 (plus the 0.0005 printed rounding) at Mach 0.6, from
        // 0.95 to 1.1 and from 1.6 to 4.
        if (mach - 0.6_f64).abs() < 1e-12 || (0.95..=1.1).contains(&mach) || mach >= 1.6 {
            assert!(difference < 5.5e-3, "Mach {mach}: {difference}");
        }
        if (0.7..=0.8).contains(&mach) {
            largest_subsonic = largest_subsonic.max(difference);
        }
    }
    // Not the same function: they differ by more than 0.03 at Mach 0.7.
    assert!(largest_subsonic > 0.03, "{largest_subsonic}");
    // McCoy's Mach 0 row (.466) lies below Miller's lowest velocity.
    assert!(matches!(
        sphere.drag_coefficient(0.0),
        Err(Error::MachOutOfRange { .. })
    ));
}

#[test]
fn range_errors() {
    let ingalls = IngallsDrag::new();
    assert_eq!(ingalls.mach_range(), (0.0, 3600.0 / A_S));
    for mach in [
        -1e-12,
        3600.0 / A_S * (1.0 + 1e-12),
        f64::NAN,
        f64::INFINITY,
    ] {
        assert!(
            matches!(
                ingalls.drag_coefficient(mach),
                Err(Error::MachOutOfRange { .. })
            ),
            "{mach}"
        );
    }
    assert!(ingalls.drag_coefficient(3600.0 / A_S).is_ok());

    let sphere = SmallSphereDrag::new();
    assert_eq!(sphere.mach_range(), (1.0 / A_S, 4481.1 / A_S));
    for mach in [
        1.0 / A_S * (1.0 - 1e-12),
        4481.1 / A_S * (1.0 + 1e-12),
        f64::NAN,
        -1.0,
    ] {
        assert!(
            matches!(
                sphere.drag_coefficient(mach),
                Err(Error::MachOutOfRange { .. })
            ),
            "{mach}"
        );
    }
    let err = sphere.drag_coefficient(5.0).unwrap_err();
    assert!(err.to_string().contains("drag model"));
}

#[test]
fn model_defining_constants() {
    // Miller, UCRL-52755, p. 6: 0.075126 lb/ft³ (1.2034 kg/m³) and
    // 1120.27 ft/s (341.46 m/s).
    for density in [
        IngallsDrag::standard_density(),
        SmallSphereDrag::standard_density(),
    ] {
        assert!(rel(density.pounds_per_cubic_foot(), RHO_0) < 1e-15);
        assert!((density.kilograms_per_cubic_meter() - 1.2034).abs() < 5e-5);
    }
    for speed in [
        IngallsDrag::reference_speed_of_sound(),
        SmallSphereDrag::reference_speed_of_sound(),
    ] {
        assert!(rel(speed.feet_per_second(), A_S) < 1e-15);
        assert!((speed.meters_per_second() - 341.46).abs() < 5e-3);
    }
}

fn tight() -> Integrator {
    Integrator::AdaptiveRungeKutta4(
        AdaptiveTolerances::default()
            .with_relative(1e-13)
            .with_position(Length::from_meters(1e-12))
            .with_velocity(Velocity::from_meters_per_second(1e-12))
            .with_spin(AngularVelocity::from_radians_per_second(1e-12)),
    )
}

/// Default-tolerance trajectories agree with a tight-tolerance reference
/// far below the effect of a 1 ft/s change in muzzle velocity, also when
/// the speed crosses the drag law's zone boundaries (where the Ingalls
/// drag jumps).
fn check_convergence<D: DragModel + Clone>(
    drag: D,
    bc: f64,
    muzzle_fps: f64,
    elevation_moa: f64,
    ranges_yd: &[f64],
) {
    let ranges: Vec<Length> = ranges_yd.iter().map(|&r| Length::from_yards(r)).collect();
    let shot = |integrator: Integrator, muzzle: f64| {
        Shot::new(
            Projectile::new(
                drag.clone(),
                BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(bc)).unwrap(),
            ),
            ArmyStandardMetro::standard(),
            Velocity::from_feet_per_second(muzzle),
        )
        .with_elevation(Angle::from_moa(elevation_moa))
        .with_integrator(integrator)
        .trajectory(&ranges)
        .unwrap()
    };
    let reference = shot(tight(), muzzle_fps);
    let default = shot(Integrator::default(), muzzle_fps);
    let faster = shot(tight(), muzzle_fps + 1.0);
    for ((d, r), f) in default.iter().zip(&reference).zip(&faster) {
        let error = (d.height.meters() - r.height.meters()).abs();
        let effect = (f.height.meters() - r.height.meters()).abs();
        assert!(error < 1e-6, "height error {error} at {:?}", r.range);
        assert!(
            error * 100.0 < effect || effect == 0.0,
            "error {error}, effect {effect}"
        );
        // Time and speed to the level of the default relative tolerance
        // (about 1e-8). Measured: Ingalls (crossing six zone jumps) up to
        // 3.3e-9 in time and 3.2e-9 in speed, 3.7e-7 m in height; the
        // sphere 2.5e-9, 2.2e-9 and 2.1e-8 m. The jumps do raise the error:
        // the Ingalls law sampled every 0.01 Mach into a smooth table gives
        // 1.1e-9, 5.8e-10 and 1.2e-7 m. The bounds below leave a margin of
        // about 3 (2.7 for height); the decisive check, error below 1/100
        // of the 1 ft/s effect, holds with a factor of 8e4 or more.
        assert!(rel(d.time.seconds(), r.time.seconds()) < 1e-8);
        let speed_error = (d.velocity.meters_per_second() - r.velocity.meters_per_second()).abs();
        let speed_effect = (f.velocity.meters_per_second() - r.velocity.meters_per_second()).abs();
        assert!(speed_error < 1e-8 * r.velocity.meters_per_second());
        assert!(
            speed_error * 100.0 < speed_effect,
            "{speed_error} vs {speed_effect}"
        );
    }
}

#[test]
fn ingalls_trajectory_converges_across_zone_jumps() {
    // 2800 ft/s with C = 0.3 lb/in² slows through 2600, 1800, 1370 and
    // 1230 ft/s within 1500 yd.
    let ranges: Vec<f64> = (1..=15).map(|k| 100.0 * f64::from(k)).collect();
    check_convergence(IngallsDrag::new(), 0.3, 2800.0, 60.0, &ranges);
    // The velocity really does cross those boundaries.
    let last = Shot::new(
        Projectile::new(
            IngallsDrag::new(),
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.3)).unwrap(),
        ),
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_elevation(Angle::from_moa(60.0))
    .trajectory(&[Length::from_yards(1500.0)])
    .unwrap();
    assert!(last[0].velocity.feet_per_second() < 1230.0);
}

#[test]
fn sphere_trajectory_converges() {
    // A 0.5 in. lead ball (C ≈ 0.107 lb/in²) at 1500 ft/s slows through
    // the transonic segments within 300 yd.
    let ranges: Vec<f64> = (1..=6).map(|k| 50.0 * f64::from(k)).collect();
    check_convergence(SmallSphereDrag::new(), 0.107, 1500.0, 30.0, &ranges);
}

#[cfg(feature = "serde")]
#[test]
fn serde_round_trip() {
    let json = serde_json::to_string(&IngallsDrag::new()).unwrap();
    assert_eq!(
        serde_json::from_str::<IngallsDrag>(&json).unwrap(),
        IngallsDrag::new()
    );
    let json = serde_json::to_string(&SmallSphereDrag::new()).unwrap();
    assert_eq!(
        serde_json::from_str::<SmallSphereDrag>(&json).unwrap(),
        SmallSphereDrag::new()
    );
}
