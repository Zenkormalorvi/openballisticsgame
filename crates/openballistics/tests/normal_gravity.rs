// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

//! Tests of the WGS 84 normal gravity model and of its use along a
//! trajectory. The source is NIMA TR8350.2, *Department of Defense World
//! Geodetic System 1984*, 3rd ed. (1997) with Amendment 1 (2000), cited as
//! "TR8350.2". Expected values come from the printed constants of its
//! Tables 3.3 and 3.4, from its Somigliana formula (4-1), its Taylor series
//! (4-3) and its exact route (4-16)–(4-24), evaluated independently here,
//! and from a first-order perturbation solution derived below, never from
//! the library's own output.

mod support;

use openballistics::Error;
use openballistics::atmosphere::{Atmosphere, StandardAtmosphere, UniformAtmosphere};
use openballistics::drag::{ConstantDrag, DragTable};
use openballistics::gravity::{NormalGravity, normal_gravity};
use openballistics::stability::{CoefficientTable, Twist};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Model, Projectile, Shot, YawOfRepose,
    ZeroOffset,
};
use openballistics::units::{
    Acceleration, Angle, AngularVelocity, ArealDensity, Density, Length, Mass, Temperature,
    Velocity,
};

// TR8350.2 Table 3.1 (defining parameters).
const A: f64 = 6_378_137.0;
const INVERSE_F: f64 = 298.257_223_563;
const GM: f64 = 3_986_004.418e8;
const OMEGA: f64 = 7_292_115.0e-11;
// TR8350.2 Table 3.3 and Table 3.4 (printed derived constants).
const E2_PRINTED: f64 = 6.694_379_990_14e-3;
const GAMMA_E: f64 = 9.780_325_335_9;
const GAMMA_P: f64 = 9.832_184_937_8;
const K_PRINTED: f64 = 0.001_931_852_652_41;
const M_PRINTED: f64 = 0.003_449_786_506_84;

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

fn g(lat_deg: f64, h: f64) -> f64 {
    normal_gravity(Angle::from_degrees(lat_deg), Length::from_meters(h))
        .unwrap()
        .meters_per_second_squared()
}

/// Somigliana's closed formula, TR8350.2 (4-1), with the printed γ_e, k
/// (Table 3.4) and e² (Table 3.3).
fn somigliana(lat_deg: f64) -> f64 {
    let s2 = lat_deg.to_radians().sin().powi(2);
    GAMMA_E * (1.0 + K_PRINTED * s2) / (1.0 - E2_PRINTED * s2).sqrt()
}

#[test]
fn equals_somigliana_on_the_ellipsoid() {
    // The formula is exact on the ellipsoid (TR8350.2 p. 4-3: (4-4) equals
    // (4-1) at h = 0); the only difference is the rounding of the printed
    // constants. The printed γ_e is 9.7803253359 against 9.78032533590389
    // from the closed form at u = b, β = 0 (4.0e-13 relative); the printed k
    // differs from bγ_p/(aγ_e) − 1 with the unrounded γ_e, γ_p
    // (0.00193185265245832) by 4.8e-14, which changes γ by at most that
    // (relative, at the poles); the printed e² differs from f(2 − f) by
    // 1.3e-16, changing γ by under 1e-16. The sum is 4.5e-13; with f64
    // rounding, 1e-12 is allowed.
    for lat in [0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.0, -45.0] {
        let got = g(lat, 0.0);
        assert!(rel(got, somigliana(lat)) <= 1e-12, "{lat}°: {got}");
    }
}

#[test]
fn reproduces_printed_equatorial_and_polar_gravity() {
    // TR8350.2 Table 3.4: γ_e = 9.7803253359, γ_p = 9.8321849378 m/s²,
    // printed to 1e-10. γ_e is matched within half a unit of its last
    // digit. γ_p evaluated from the defining parameters is
    // 9.83218493786…, which two independent readings of the report also
    // obtained from (4-5) at u = b, β = π/2: the table's last digit is
    // truncated rather than rounded, so one unit of it is allowed.
    assert!((g(0.0, 0.0) - GAMMA_E).abs() <= 5e-11);
    assert!((g(90.0, 0.0) - GAMMA_P).abs() <= 1e-10);
    assert!((g(-90.0, 0.0) - GAMMA_P).abs() <= 1e-10);
    // Consistency of the printed constants: γ_p = γ_e (1 + k)/√(1 − e²)
    // (the φ = 90° limit of (4-1)), to the rounding of k.
    assert!(rel(somigliana(90.0), GAMMA_P) < 1e-11);
}

#[test]
fn agrees_with_the_taylor_series_near_the_surface() {
    // TR8350.2 (4-3): γ_h = γ [1 − (2/a)(1 + f + m − 2f sin²φ) h + (3/a²) h²],
    // with γ from Somigliana (4-1) and the printed m (Table 3.4).
    //
    // Bound on what (4-3) leaves out. This is an order-of-magnitude
    // estimate, not a derivation of the next coefficients. (4-3) keeps the
    // spherical coefficients and their corrections of first order in the
    // small parameters f and m (≈ 0.0034 each), so we estimate the errors
    // as: (i) in the coefficient of h, (f + m)² (4.6e-5) times the leading
    // 2/a; (ii) in the coefficient of h², (f + m) times the leading 3/a²;
    // (iii) the omitted cubic term at its spherical value (from
    // γ ∝ (a + h)⁻²), 4(h/a)³. Bound:
    // |Δγ|/γ ≤ (f + m)² 2|h|/a + 3(f + m)(h/a)² + 4|h/a|³ (about 3e-8 at
    // 2 km, where the linear term itself is 6e-4), plus 2e-10 for the base
    // value. Measured margin: the departure is dominated by (i) and is
    // largest at the equator, where the exact free-air gradient (a centred
    // difference of the closed form) is −3.0877977e-6 s⁻² against
    // −3.0876906e-6 s⁻² from (4-3), a relative error of 3.47e-5 against
    // the 4.63e-5 assumed; over 1° steps of latitude and 100 m steps of h
    // the departure stays below 0.8 of (i) + (iii).
    let f = 1.0 / INVERSE_F;
    let m = M_PRINTED;
    for lat_step in 0..=36 {
        let lat = -90.0 + 5.0 * f64::from(lat_step);
        let s2 = lat.to_radians().sin().powi(2);
        let gamma = somigliana(lat);
        for h in [-1000.0, -300.0, 100.0, 700.0, 1500.0, 2000.0] {
            let taylor =
                gamma * (1.0 - 2.0 / A * (1.0 + f + m - 2.0 * f * s2) * h + 3.0 / (A * A) * h * h);
            let x = h / A;
            let bound =
                (f + m).powi(2) * 2.0 * x.abs() + 3.0 * (f + m) * x * x + 4.0 * x.abs().powi(3);
            let got = g(lat, h);
            assert!(
                rel(got, taylor) <= bound + 2e-10,
                "{lat}° {h} m: {} > {bound}",
                rel(got, taylor)
            );
        }
    }
}

/// An independent evaluation of TR8350.2 (4-5)–(4-13) at earth-centred
/// (x, y, z), returning (u, β, γ_u, γ_β). The constants are recomputed
/// here from Table 3.1. q and q′ are summed term by term (60 terms,
/// largest first) from their series in t = E/u,
/// q = Σ (−1)ⁿ⁺¹ 2n t²ⁿ⁺¹/((2n+1)(2n+3)) and
/// q′ = Σ (−1)ⁿ⁺¹ 6 t²ⁿ/((2n+1)(2n+3)), n ≥ 1, which follow from the
/// closed forms (4-11), (4-13) by expanding arctan t: the closed forms
/// themselves lose about 6 digits to cancellation in f64.
fn ellipsoidal_gravity(x: f64, y: f64, z: f64) -> (f64, f64, f64, f64) {
    let f = 1.0 / INVERSE_F;
    let b = A * (1.0 - f);
    let e = (A * A - b * b).sqrt();
    let series = |t: f64, prime: bool| -> f64 {
        let mut sum = 0.0;
        for n in 1..=60 {
            let n = f64::from(n);
            let sign = if n as i64 % 2 == 1 { 1.0 } else { -1.0 };
            let denominator = (2.0 * n + 1.0) * (2.0 * n + 3.0);
            sum += if prime {
                sign * 6.0 * t.powf(2.0 * n) / denominator
            } else {
                sign * 2.0 * n * t.powf(2.0 * n + 1.0) / denominator
            };
        }
        sum
    };
    let r2 = x * x + y * y + z * z;
    let u =
        (0.5 * (r2 - e * e) * (1.0 + (1.0 + 4.0 * e * e * z * z / (r2 - e * e).powi(2)).sqrt()))
            .sqrt();
    let beta = (z * (u * u + e * e).sqrt() / (u * (x * x + y * y).sqrt())).atan();
    let w = ((u * u + e * e * beta.sin().powi(2)) / (u * u + e * e)).sqrt();
    let q = series(e / u, false);
    let q0 = series(e / b, false);
    let q_prime = series(e / u, true);
    let (sb, cb) = (beta.sin(), beta.cos());
    let gamma_u = -(1.0 / w)
        * (GM / (u * u + e * e)
            + OMEGA * OMEGA * A * A * e / (u * u + e * e)
                * (q_prime / q0)
                * (0.5 * sb * sb - 1.0 / 6.0))
        + (1.0 / w) * OMEGA * OMEGA * u * cb * cb;
    let gamma_beta =
        (1.0 / w) * OMEGA * OMEGA * A * A / (u * u + e * e).sqrt() * (q / q0) * sb * cb
            - (1.0 / w) * OMEGA * OMEGA * (u * u + e * e).sqrt() * sb * cb;
    (u, beta, gamma_u, gamma_beta)
}

/// Earth-centred coordinates of (φ, λ, h), TR8350.2 (4-14), (4-15).
fn rectangular(lat: f64, lon: f64, h: f64) -> [f64; 3] {
    let f = 1.0 / INVERSE_F;
    let e2 = f * (2.0 - f);
    let n = A / (1.0 - e2 * lat.sin().powi(2)).sqrt();
    [
        (n + h) * lat.cos() * lon.cos(),
        (n + h) * lat.cos() * lon.sin(),
        ((1.0 - e2) * n + h) * lat.sin(),
    ]
}

fn mat_vec(m: &[[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

#[test]
fn magnitude_equals_the_exact_route_of_the_report() {
    // TR8350.2 (4-17): γ_S = R₂ R₁ γ_E, with R₁ (4-18), R₂ (4-19), the
    // geocentric latitude ψ, α = φ − ψ (4-20), γ_h (4-16), γ_φ (4-23) and
    // |γ_total| = √(γ_h² + γ_φ²) (4-24). A non-zero longitude exercises the
    // λ terms of R₁ and R₂. The report states |γ_h − |γ_total|| < 1 μgal
    // (1e-8 m/s²) for heights up to 20 km (p. 4-6) and that γ_φ = 0 on the
    // ellipsoid.
    //
    // What this verifies: R₁ R₂ is orthonormal, so |γ_total| equals
    // √(γ_u² + γ_β²) of this test's own coding of (4-5)–(4-13), and the
    // first assertion checks the library's coding of the same equations
    // (and its placement of the point by (4-14), (4-15)) against an
    // independent re-coding of them, with independent q, q′ sums; it is not
    // an independent physical check of (4-5), (4-6), which the Somigliana,
    // printed-value and Taylor-series tests provide. The γ_h, γ_φ and γ_λ
    // assertions check the report's statements about the components.
    let lon = 37f64.to_radians();
    for lat_deg in [-80.0, -45.0, -10.0, 0.0, 5.0, 30.0, 52.0, 70.0, 89.0] {
        for h in [-1000.0, 0.0, 1500.0, 8000.0, 20_000.0, 60_000.0, 100_000.0] {
            let lat = f64::to_radians(lat_deg);
            let [x, y, z] = rectangular(lat, lon, h);
            let (u, beta, gamma_u, gamma_beta) = ellipsoidal_gravity(x, y, z);
            let e = {
                let b = A * (1.0 - 1.0 / INVERSE_F);
                (A * A - b * b).sqrt()
            };
            let w = ((u * u + e * e * beta.sin().powi(2)) / (u * u + e * e)).sqrt();
            let k = u / (w * (u * u + e * e).sqrt());
            let (sb, cb, sl, cl) = (beta.sin(), beta.cos(), lon.sin(), lon.cos());
            let r1 = [
                [k * cb * cl, -sb * cl / w, -sl],
                [k * cb * sl, -sb * sl / w, cl],
                [sb / w, k * cb, 0.0],
            ];
            let psi = z.atan2((x * x + y * y).sqrt());
            let (sp, cp) = (psi.sin(), psi.cos());
            let r2 = [
                [cp * cl, cp * sl, sp],
                [-sp * cl, -sp * sl, cp],
                [-sl, cl, 0.0],
            ];
            let [gamma_r, gamma_psi, gamma_lambda] =
                mat_vec(&r2, mat_vec(&r1, [gamma_u, gamma_beta, 0.0]));
            let alpha = lat - psi;
            let gamma_h = -gamma_r * alpha.cos() - gamma_psi * alpha.sin();
            let gamma_phi = -gamma_r * alpha.sin() + gamma_psi * alpha.cos();
            let total = gamma_h.hypot(gamma_phi);
            let got = g(lat_deg, h);
            assert!(
                rel(got, total) <= 1e-13,
                "{lat_deg}° {h} m: {got} vs {total}"
            );
            assert!(gamma_lambda.abs() < 1e-14);
            if h == 0.0 {
                assert!(gamma_phi.abs() < 1e-12, "γ_φ on the ellipsoid");
            }
            if h <= 20_000.0 {
                assert!((gamma_h - got).abs() < 1e-8, "γ_h at {lat_deg}° {h} m");
            }
        }
    }
}

#[test]
fn rotation_matrices_are_orthonormal() {
    // R₁ (4-18) and R₂ (4-19) are rotations: their columns (R₁) and rows
    // (R₂) are orthonormal, so the magnitude is the same in every system.
    let lon = 1.1_f64;
    for (lat, h) in [(0.3, 500.0), (-1.2, 40_000.0), (1.5, 0.0)] {
        let [x, y, z] = rectangular(lat, lon, h);
        let (u, beta, _, _) = ellipsoidal_gravity(x, y, z);
        let b = A * (1.0 - 1.0 / INVERSE_F);
        let e = (A * A - b * b).sqrt();
        let w = ((u * u + e * e * beta.sin().powi(2)) / (u * u + e * e)).sqrt();
        let k = u / (w * (u * u + e * e).sqrt());
        let (sb, cb, sl, cl) = (beta.sin(), beta.cos(), lon.sin(), lon.cos());
        let columns = [
            [k * cb * cl, k * cb * sl, sb / w],
            [-sb * cl / w, -sb * sl / w, k * cb],
            [-sl, cl, 0.0],
        ];
        for i in 0..3 {
            for j in 0..3 {
                let d: f64 = (0..3).map(|n| columns[i][n] * columns[j][n]).sum();
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!((d - expected).abs() < 1e-14, "R₁ {i}{j}: {d}");
            }
        }
    }
}

// ------------------------------------------------------- position mapping

fn field(lat_deg: f64, h: f64, azimuth_deg: f64) -> NormalGravity {
    NormalGravity::new(
        Angle::from_degrees(lat_deg),
        Length::from_meters(h),
        Angle::from_degrees(azimuth_deg),
    )
    .unwrap()
}

fn at(f: &NormalGravity, x: f64, y: f64, z: f64) -> f64 {
    f.magnitude_at(
        Length::from_meters(x),
        Length::from_meters(y),
        Length::from_meters(z),
    )
    .unwrap()
    .meters_per_second_squared()
}

#[test]
fn straight_up_is_the_same_latitude_higher() {
    // A point straight above the muzzle along its geodetic normal is at the
    // same geodetic latitude and h₀ + Y (TR8350.2 (4-14): ∂r/∂h is the unit
    // normal).
    for (lat, h0) in [(0.0, 0.0), (47.0, 650.0), (-33.0, -200.0), (90.0, 10.0)] {
        let f = field(lat, h0, 123.0);
        assert_eq!(at(&f, 0.0, 0.0, 0.0), g(lat, h0));
        for y in [-500.0, 3.0, 1000.0, 25_000.0] {
            assert!(
                rel(at(&f, 0.0, y, 0.0), g(lat, h0 + y)) < 1e-14,
                "{lat}° {y}"
            );
        }
    }
}

#[test]
fn equatorial_points_have_the_exact_height() {
    // At the equator the east direction (and the vertical) lie in the
    // equatorial plane, whose points all have latitude 0 and height
    // h = √((a + h₀ + Y)² + E²) − a for an east offset E. Downrange with
    // azimuth 90° and crossrange with azimuth 0° both point east.
    let h0 = 250.0;
    for (x, z, az) in [
        (3000.0, 0.0, 90.0),
        (0.0, 3000.0, 0.0),
        (-8000.0, 0.0, 90.0),
    ] {
        for y in [0.0, -40.0, 600.0] {
            let east: f64 = x + z;
            let h = ((A + h0 + y).powi(2) + east * east).sqrt() - A;
            let f = field(0.0, h0, az);
            assert!(rel(at(&f, x, y, z), g(0.0, h)) < 1e-14, "{x} {y} {z}");
        }
    }
}

#[test]
fn north_and_south_offsets_move_the_latitude_oppositely() {
    // Normal gravity grows toward the poles (TR8350.2 (4-1): k > 0, e² > 0).
    // Firing north (AZ = 0) moves the point poleward in the northern
    // hemisphere and AZ = 180° equatorward; in the southern hemisphere the
    // roles are exchanged. Equal offsets east and west are mirror images
    // (the field does not depend on longitude).
    for x in [1000.0, 20_000.0] {
        let north = at(&field(40.0, 300.0, 0.0), x, 0.0, 0.0);
        let south = at(&field(40.0, 300.0, 180.0), x, 0.0, 0.0);
        assert!(north > south);
        let north = at(&field(-40.0, 300.0, 0.0), x, 0.0, 0.0);
        let south = at(&field(-40.0, 300.0, 180.0), x, 0.0, 0.0);
        assert!(south > north);
        let east = at(&field(40.0, 300.0, 90.0), x, 0.0, 0.0);
        let west = at(&field(40.0, 300.0, 270.0), x, 0.0, 0.0);
        assert!(rel(east, west) < 1e-14);
        // Crossrange to the right with AZ = 0 is east as well.
        let right = at(&field(40.0, 300.0, 0.0), 0.0, 0.0, x);
        assert!(rel(right, east) < 1e-14);
        // Facing east (AZ = 90°) the right is south, as is downrange with
        // AZ = 180°; facing west (AZ = 270°) the right is north, as is
        // downrange with AZ = 0 (north = X cos AZ − Z sin AZ).
        let downrange_north = at(&field(40.0, 300.0, 0.0), x, 0.0, 0.0);
        let downrange_south = at(&field(40.0, 300.0, 180.0), x, 0.0, 0.0);
        let right_of_east = at(&field(40.0, 300.0, 90.0), 0.0, 0.0, x);
        assert!(rel(right_of_east, downrange_south) < 1e-14);
        assert!(rel(right_of_east, downrange_north) > 1e-9);
        let right_of_west = at(&field(40.0, 300.0, 270.0), 0.0, 0.0, x);
        assert!(rel(right_of_west, downrange_north) < 1e-14);
    }
    // The size of the north–south difference: (dγ/dφ)(2X/M) with M the
    // meridian radius of curvature, to first order; checked against a
    // centred difference of normal_gravity in latitude, which is
    // independent of the mapping. M is taken as the length of the meridian
    // arc per radian, √((dp/dφ)² + (dz/dφ)²) of (4-14), by a centred
    // difference.
    let (lat, x) = (40.0_f64, 1000.0);
    let d = 1e-4_f64;
    let dgdphi = (g(lat + d, 300.0) - g(lat - d, 300.0)) / (2.0 * d.to_radians());
    let p1 = rectangular((lat + d).to_radians(), 0.0, 300.0);
    let p0 = rectangular((lat - d).to_radians(), 0.0, 300.0);
    let meridian_radius =
        ((p1[0] - p0[0]).powi(2) + (p1[2] - p0[2]).powi(2)).sqrt() / (2.0 * d.to_radians());
    let difference =
        at(&field(lat, 300.0, 0.0), x, 0.0, 0.0) - at(&field(lat, 300.0, 180.0), x, 0.0, 0.0);
    let expected = dgdphi * 2.0 * x / meridian_radius;
    assert!(
        rel(difference, expected) < 1e-3,
        "{difference} vs {expected}"
    );
}

// ------------------------------------------------------------ trajectories

fn vacuum() -> UniformAtmosphere {
    UniformAtmosphere::new(
        Density::from_kilograms_per_cubic_meter(0.0),
        Velocity::from_meters_per_second(340.0),
        Temperature::from_celsius(15.0),
    )
    .unwrap()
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

fn vacuum_shot(v0: f64) -> Shot<ConstantDrag, UniformAtmosphere> {
    let projectile = Projectile::new(
        ConstantDrag::new(0.0).unwrap(),
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.3)).unwrap(),
    );
    Shot::new(projectile, vacuum(), Velocity::from_meters_per_second(v0)).with_integrator(tight())
}

#[test]
fn vacuum_drop_follows_the_free_air_gradient() {
    // Flat fire in a vacuum at the equator toward the east (φ₀ = 0,
    // AZ = 90°, h₀ = 0). Points (x, y) of the trajectory frame lie in the
    // equatorial plane at height h = √((a + y)² + x²) − a ≈ y + x²/(2a).
    // (4-3) at φ = 0 gives γ(h) = γ_e − G h + … with the free-air
    // gradient G = γ_e (2/a)(1 + f + m). With x = V t and
    // y'' = −γ_e + G (y + x²/(2a)), the zeroth-order path is
    // y₀ = −γ_e t²/2 and the first-order correction solves
    // y₁'' = G t² (V²/(2a) − γ_e/2), y₁(0) = y₁'(0) = 0:
    //
    // y₁ = G t⁴ (V²/a − γ_e)/24.
    //
    // The difference between this shot and the same shot with constant
    // gravity equal to the muzzle value γ_e is y₁. Neglected, each within
    // the relative part of the tolerance: (i) G y₁ in the forcing
    // (relative G t²/30 ≈ 1e-6 of y₁); (ii) the h² term of (4-3),
    // 3γ_e(h/a)² with h ≈ −γ_e t²/2, whose effect on y is
    // 3γ_e³ t⁶/(120 a²) ≈ 1.4e-10 m at t = 2.5 s (3e-6 of y₁) and 1e-14 m at
    // the first range; (iii) the error of the gradient in (4-3), 3.5e-5 of
    // y₁ (see the Taylor-series test); (iv) the x⁴/(8a³) term of the
    // height, under 1e-8 m of height and so under 1e-14 m of y. Tolerance:
    // 1e-4 |y₁| + 1e-10 m (|y₁| is 1.2e-8 m at the first range; the
    // integration error of the difference at the tight tolerance is a few
    // 1e-12 m).
    let f = 1.0 / INVERSE_F;
    let big_g = GAMMA_E * 2.0 / A * (1.0 + f + M_PRINTED);
    let v0 = 800.0;
    let normal = vacuum_shot(v0).with_normal_gravity(field(0.0, 0.0, 90.0));
    let g0 = g(0.0, 0.0);
    let constant = vacuum_shot(v0).with_gravity(Acceleration::from_meters_per_second_squared(g0));
    let ranges: Vec<Length> = [250.0, 500.0, 1000.0, 1500.0, 2000.0]
        .iter()
        .map(|&r| Length::from_meters(r))
        .collect();
    let a = normal.trajectory(&ranges).unwrap();
    let b = constant.trajectory(&ranges).unwrap();
    for (p, q) in a.iter().zip(&b) {
        let t = p.range.meters() / v0;
        let y1 = big_g * t.powi(4) * (v0 * v0 / A - GAMMA_E) / 24.0;
        let difference = p.height.meters() - q.height.meters();
        assert!(
            (difference - y1).abs() <= 1e-4 * y1.abs() + 1e-10,
            "at {} m: {difference} vs {y1}",
            p.range.meters()
        );
        // The constant-gravity run itself is the exact parabola.
        assert!((q.height.meters() + 0.5 * g0 * t * t).abs() < 1e-9);
    }
}

#[test]
fn last_gravity_setting_wins() {
    let n = field(10.0, 0.0, 0.0);
    let a = vacuum_shot(500.0).with_normal_gravity(n);
    assert_eq!(a.normal_gravity(), Some(n));
    let b = a
        .clone()
        .with_gravity(Acceleration::from_meters_per_second_squared(9.8));
    assert_eq!(b.normal_gravity(), None);
    let c = vacuum_shot(500.0)
        .with_gravity(Acceleration::from_meters_per_second_squared(9.8))
        .with_normal_gravity(n);
    let ranges = [Length::from_meters(300.0)];
    assert_eq!(
        c.trajectory(&ranges).unwrap(),
        a.trajectory(&ranges).unwrap()
    );
}

#[test]
fn zeroing_with_normal_gravity_hits_the_line_of_sight() {
    let shot = vacuum_shot(800.0)
        .with_sight_height(Length::from_meters(0.05))
        .with_normal_gravity(field(45.0, 1200.0, 30.0));
    let distance = Length::from_meters(600.0);
    let solution = shot.zero(distance, ZeroOffset::default()).unwrap();
    let p = shot
        .with_elevation(solution.elevation)
        .with_windage(solution.windage)
        .trajectory(&[distance])
        .unwrap();
    assert!(p[0].height_above_line_of_sight.meters().abs() < 1e-8);
}

fn mass() -> Mass {
    Mass::from_grains(168.0)
}

fn spin_projectile() -> Projectile<DragTable> {
    let twist = Twist::right_hand(Length::from_inches(12.0)).unwrap();
    Projectile::from_mass_and_diameter(support::drag_table(), mass(), support::diameter(), 1.0)
        .unwrap()
        .with_spin(
            support::modified_point_mass_properties(mass(), twist).with_pitch_damping_force(
                CoefficientTable::new(&[(0.0, 0.0), (2.5, 0.0)]).unwrap(),
            ),
        )
}

/// The standard atmosphere's sea-level air, the same at every altitude:
/// with it a shot's air does not depend on the height at which the
/// atmosphere is evaluated.
fn sea_level_air() -> UniformAtmosphere {
    let air = StandardAtmosphere::new()
        .air_at(Length::from_meters(0.0))
        .unwrap();
    UniformAtmosphere::new(air.density, air.speed_of_sound, air.temperature).unwrap()
}

/// The differences in height and in ln V at each range between the shot
/// with normal gravity and the same shot with constant gravity equal to
/// its muzzle value, in `atmosphere`.
fn gravity_difference<A: Atmosphere + Clone>(
    atmosphere: A,
    model: Model,
    integrator: Integrator,
    yards: &[f64],
) -> Vec<(f64, f64)> {
    let base = Shot::new(
        spin_projectile(),
        atmosphere,
        Velocity::from_feet_per_second(2600.0),
    )
    .with_elevation(Angle::from_nato_mils(14.95))
    .with_integrator(integrator)
    .with_model(model);
    let ranges: Vec<Length> = yards.iter().map(|&y| Length::from_yards(y)).collect();
    let normal = base
        .clone()
        .with_normal_gravity(field(0.0, 0.0, 90.0))
        .trajectory(&ranges)
        .unwrap();
    let constant = base
        .with_gravity(Acceleration::from_meters_per_second_squared(g(0.0, 0.0)))
        .trajectory(&ranges)
        .unwrap();
    normal
        .iter()
        .zip(&constant)
        .map(|(a, b)| {
            (
                a.height.meters() - b.height.meters(),
                (a.velocity.meters_per_second() / b.velocity.meters_per_second()).ln(),
            )
        })
        .collect()
}

/// The height difference at each range between the shot with normal
/// gravity and the same shot with constant gravity equal to its muzzle
/// value. The air is uniform, so that the difference is that of gravity
/// alone (with normal gravity the atmosphere is evaluated at the true
/// height, which a varying atmosphere would add; see
/// `atmosphere_is_evaluated_at_the_true_height`).
fn gradient_effect(model: Model, integrator: Integrator, yards: &[f64]) -> Vec<f64> {
    gravity_difference(sea_level_air(), model, integrator, yards)
        .iter()
        .map(|d| d.0)
        .collect()
}

/// The part of [`gravity_difference`] due to evaluating the standard
/// atmosphere at the true height: the difference in the standard
/// atmosphere less that in uniform air.
fn true_height_effect(model: Model, yards: &[f64]) -> Vec<(f64, f64)> {
    let standard = gravity_difference(StandardAtmosphere::new(), model, tight(), yards);
    let uniform = gravity_difference(sea_level_air(), model, tight(), yards);
    standard
        .iter()
        .zip(&uniform)
        .map(|(s, u)| (s.0 - u.0, s.1 - u.1))
        .collect()
}

#[test]
fn every_model_sees_the_same_true_height_atmosphere() {
    // The point-mass and modified point-mass models evaluate the
    // atmosphere at the same height, so the effect of the true height is
    // the same small perturbation of two paths that differ only by the
    // spin-induced forces, which change height and time of flight by about
    // 1e-3 relative or less at these ranges (as in
    // `every_model_sees_the_same_gravity_gradient`); 2e-3 is allowed. The
    // speed effect is compared at 300 and 600 yd (δ ln V about 5e-8 and
    // 5e-7), the height effect at 600 yd (about 4e-7 m; at 300 yd it is
    // under 1e-8 m, too small for the integration error of the four runs
    // to be clearly negligible against 2e-3 of it). The point-mass effect
    // is checked against a first-order solution in
    // `atmosphere_is_evaluated_at_the_true_height`. The six-degree-of-
    // freedom model is not compared: there the density also changes the
    // yawing motion (the epicyclic swerve, and near Mach 1 the growth of
    // yaw where this bullet's pitch damping coefficient is positive) and
    // with it the lift and yaw drag on the path, an effect of the model
    // that has no bound derived here. Measured with tolerances from 1e-12
    // to 1e-14 (converged to six digits), its speed effect is within 4e-5
    // of the point-mass value at 300 yd and 8e-4 at 600 yd but 12 % at
    // 1000 yd (Mach about 0.92), and its height effect differs by 10 % at
    // 600 yd (4e-8 m). Gravity acts at the centre of mass only, so the
    // gravity-gradient comparison below does include that model.
    let yards = [300.0, 600.0];
    let point_mass = true_height_effect(Model::PointMass, &yards);
    let modified = true_height_effect(
        Model::ModifiedPointMass {
            yaw_of_repose: YawOfRepose::LieskeReiter,
        },
        &yards,
    );
    for (pm, mpm) in point_mass.iter().zip(&modified) {
        // Thinner air: faster.
        assert!(pm.1 > 0.0);
        assert!(rel(mpm.1, pm.1) < 2e-3, "speed {mpm:?} vs {pm:?}");
    }
    assert!(point_mass[1].0 > 0.0);
    assert!(
        rel(modified[1].0, point_mass[1].0) < 2e-3,
        "height {modified:?} vs {point_mass:?}"
    );
}

#[test]
fn every_model_sees_the_same_gravity_gradient() {
    // The gradient effect is a small perturbation of each path, linear in
    // the height and time of flight along it. The paths of the three
    // models differ only by the spin-induced forces, which change height
    // and time of flight by about 1e-3 relative or less at these ranges
    // (McCoy Example 9.1: drift of a few centimetres at 600 yd), so the
    // effect of the same gravity field on each must agree to about that;
    // 2e-3 is allowed (the integration error of the differences, about
    // 1e-10 m on effects of 3e-7 m and more, is below 1e-3). The
    // point-mass effect is checked against the closed form in
    // `vacuum_drop_follows_the_free_air_gradient`.
    let yards = [300.0, 600.0];
    let point_mass = gradient_effect(Model::PointMass, tight(), &yards);
    let modified = gradient_effect(
        Model::ModifiedPointMass {
            yaw_of_repose: YawOfRepose::LieskeReiter,
        },
        tight(),
        &yards,
    );
    for (pm, mpm) in point_mass.iter().zip(&modified) {
        // Above the muzzle (this path rises first) gravity is weaker, so
        // the path is higher.
        assert!(*pm > 0.0);
        assert!(rel(*mpm, *pm) < 2e-3, "modified point mass {mpm} vs {pm}");
    }
    #[cfg(feature = "six-dof")]
    {
        let rigid = gradient_effect(
            Model::SixDegreesOfFreedom(openballistics::trajectory::SixDofLaunch::default()),
            Integrator::AdaptiveRungeKutta4(
                AdaptiveTolerances::default()
                    .with_relative(1e-12)
                    .with_position(Length::from_meters(1e-10))
                    .with_velocity(Velocity::from_meters_per_second(1e-10))
                    .with_axis(1e-12)
                    .with_angular_momentum(AngularVelocity::from_radians_per_second(1e-10)),
            ),
            &yards,
        );
        for (pm, rb) in point_mass.iter().zip(&rigid) {
            assert!(rel(*rb, *pm) < 2e-3, "six degrees of freedom {rb} vs {pm}");
        }
    }
}

#[test]
fn default_integrator_resolves_the_gravity_gradient() {
    // The default tolerances against the tight reference: the error in
    // the gradient effect must be at least two orders of magnitude below
    // the effect itself.
    let yards = [300.0, 600.0, 1000.0];
    let reference = gradient_effect(Model::PointMass, tight(), &yards);
    let default = gradient_effect(Model::PointMass, Integrator::default(), &yards);
    for (r, d) in reference.iter().zip(&default) {
        assert!((d - r).abs() < 1e-2 * r.abs(), "{d} vs {r}");
    }
}

/// For a flat-fired constant-drag shot fired east along the equator from
/// h₀ = 0 in the atmosphere `atmosphere`: at each range, ln(V_n/V_c) for
/// the shot with normal gravity against the same shot with constant gravity
/// equal to the muzzle value, and the constant-gravity point.
fn speed_effect<A: Atmosphere + Clone>(
    atmosphere: A,
    cd: f64,
    c: ArealDensity,
    v0: f64,
    ranges: &[Length],
) -> Vec<(f64, openballistics::trajectory::TrajectoryPoint)> {
    let base = Shot::new(
        Projectile::new(
            ConstantDrag::new(cd).unwrap(),
            BallisticCoefficient::new(c).unwrap(),
        ),
        atmosphere,
        Velocity::from_meters_per_second(v0),
    )
    .with_integrator(tight());
    let normal = base
        .clone()
        .with_normal_gravity(field(0.0, 0.0, 90.0))
        .trajectory(ranges)
        .unwrap();
    let constant = base
        .with_gravity(Acceleration::from_meters_per_second_squared(g(0.0, 0.0)))
        .trajectory(ranges)
        .unwrap();
    normal
        .iter()
        .zip(constant)
        .map(|(n, k)| {
            (
                (n.velocity.meters_per_second() / k.velocity.meters_per_second()).ln(),
                k,
            )
        })
        .collect()
}

#[test]
fn atmosphere_is_evaluated_at_the_true_height() {
    // With normal gravity the atmosphere is evaluated at the muzzle
    // altitude plus the change in ellipsoidal height, which exceeds y by
    // the earth's curvature. Fired east along the equator from h₀ = 0, the
    // normal section is the equator (radius a), so a point (x, y) of the
    // trajectory frame is at height √((a + y)² + x²) − a
    // = y + x²/(2a) + O(x² y/a², x⁴/a³) (cf. the closed form in
    // `vacuum_drop_follows_the_free_air_gradient`). The density there is
    // lower than at y by Δρ/ρ = −(x²/(2a))/H_ρ to first order, with H_ρ the
    // density scale height −ρ/(dρ/dz) of the standard atmosphere.
    //
    // The difference ln(V_n/V_c) between the shot with normal gravity and
    // the same shot with constant gravity equal to the muzzle value also
    // holds the gravity gradient's own change of the speed (v_y δv_y/V,
    // with δg ≈ 3.1e-6 s⁻² |y| over about 3 s of flight: a few parts in
    // 10³ of the atmosphere effect). That part is removed by subtracting
    // the same difference in a uniform atmosphere (the sea-level air of
    // the standard atmosphere), where the height of the air does not
    // matter.
    //
    // With constant C_D, d ln V/dx = −Ĉ/cos θ − g tan θ/V², Ĉ = ρ π C_D/(8C)
    // (McCoy (6.5)), θ the path angle. To first order in Δρ, with Ĉ and H_ρ
    // at the muzzle and θ = 0,
    //
    // δ ln V(X) = ∫₀^X Ĉ x²/(2a H_ρ) dx = Ĉ₀ X³/(6 a H_ρ).
    //
    // The path is fired flat, so it descends with y, θ < 0 and |y|, |θ|
    // growing with x. Neglected, relative to the effect, bounded at each
    // range X with the constant-gravity point there (y_X, V_X, t_X):
    // raising it
    //   (a) Ĉ ∝ ρ(y) above Ĉ₀: at most ρ(y_X)/ρ₀ − 1;
    //   (c) 1/cos θ − 1: at most tan²θ_X/2;
    // lowering it
    //   (b) H_ρ(y) above H_ρ(0) (the air is warmer below): at most
    //       1 − H_ρ(0)/H_ρ(y_X);
    //   (d) the feedback of the gravity term: V² → V²(1 + 2 δ ln V) adds
    //       2g tan θ/V² · δ ln V to d(δ ln V)/dx; with δ ln V ∝ x³ and
    //       |tan θ|/V² growing with x this is at most
    //       ∫₀^X 2g |tan θ_X|/V_X² (x/X)³ dx = g |tan θ_X| X/(2V_X²);
    //   (e) the change of the path angle: drag does not turn the path, but
    //       dθ/dt = −g cos θ/V makes δθ = ∫ g δ ln V/V dt
    //       ≤ g t_X δ ln V_X/(4V_X), which adds at most g δθ/V² to
    //       d(δ ln V)/dx: in all at most (g X/(5V_X²)) (g t_X/(4V_X)).
    // tan θ_X is bounded by integrating d tan θ/dx = −g/v_x²:
    // |tan θ_X| ≤ g X/(V_X² cos²θ_X) ≤ 1.02 g X/V_X² while |tan θ_X| < 0.14
    // (checked). Further, under 1e-4 together: the x²y/a² and x⁴/a³ terms
    // of the height, the second-order terms in Δρ, the change of y by the
    // two effects (δy/H_ρ against x²/(2aH_ρ)), and the difference between
    // the gravity effects in the two atmospheres (about |y|/H_ρ of a few
    // parts in 10³). The terms of each sign add; the tolerance is the
    // larger sum plus 1e-4.
    let cd = 0.2;
    let c = ArealDensity::from_kilograms_per_square_meter(400.0);
    let v0 = 800.0;
    let ranges: Vec<Length> = [500.0, 1000.0, 1500.0, 2000.0]
        .iter()
        .map(|&r| Length::from_meters(r))
        .collect();
    let standard = speed_effect(StandardAtmosphere::new(), cd, c, v0, &ranges);
    let uniform = speed_effect(sea_level_air(), cd, c, v0, &ranges);
    let atmosphere = StandardAtmosphere::new();
    let density = |z: f64| {
        atmosphere
            .air_at(Length::from_meters(z))
            .unwrap()
            .density
            .kilograms_per_cubic_meter()
    };
    let scale_height = |z: f64| -2.0 * 10.0 * density(z) / (density(z + 10.0) - density(z - 10.0));
    let rho0 = density(0.0);
    let h0 = scale_height(0.0);
    let c_hat = rho0 * core::f64::consts::PI * cd / (8.0 * c.kilograms_per_square_meter());
    let g0 = g(0.0, 0.0);
    for ((with_air, k), (gravity_only, _)) in standard.iter().zip(&uniform) {
        let x = k.range.meters();
        let (y, v, t) = (
            k.height.meters(),
            k.velocity.meters_per_second(),
            k.time.seconds(),
        );
        assert!(y < 0.0);
        let tan_theta = 1.02 * g0 * x / (v * v);
        assert!(tan_theta < 0.14);
        let raising = (density(y) / rho0 - 1.0) + 0.5 * tan_theta * tan_theta;
        let lowering = (1.0 - h0 / scale_height(y))
            + g0 * tan_theta * x / (2.0 * v * v)
            + g0 * x / (5.0 * v * v) * (g0 * t / (4.0 * v));
        let tolerance = raising.max(lowering) + 1e-4;
        let expected = c_hat * x.powi(3) / (6.0 * A * h0);
        let got = with_air - gravity_only;
        assert!(
            rel(got, expected) < tolerance,
            "at {x} m: δ ln V {got} vs {expected}, tolerance {tolerance}"
        );
    }
}

/// The smallest step limit with which the shot reaches all its ranges.
fn steps_needed<D, A>(shot: &Shot<D, A>, ranges: &[Length]) -> u64
where
    D: openballistics::drag::DragModel + Clone,
    A: openballistics::atmosphere::Atmosphere + Clone,
{
    let (mut low, mut high) = (1_u64, 10_000_000_u64);
    while low < high {
        let mid = low + (high - low) / 2;
        if shot.clone().with_max_steps(mid).trajectory(ranges).is_ok() {
            high = mid;
        } else {
            low = mid + 1;
        }
    }
    low
}

#[test]
fn default_integrator_converges_with_normal_gravity_and_a_varying_atmosphere() {
    // The convergence requirements of the point-mass tests with normal
    // gravity, whose height above the ellipsoid (rounded to about 1e-9 m)
    // now also sets the altitude of the atmosphere: height within 1 µm of
    // the tight reference and under 1/100 of the effect of 1 ft/s of
    // muzzle velocity, time and speed to the level of the accumulated
    // error at the default tolerances, about 1e-8 (as in
    // `analytic_drag.rs`; this drag table's
    // corners keep the speed error of this shot above 1e-9 with constant
    // gravity too) and the speed error under 1/100 of its 1 ft/s effect.
    // The irregular rounding of the height must neither raise the errors
    // nor the step count: both are compared with the same shot under
    // constant gravity equal to the muzzle value. The errors may differ by
    // the chance of the step sequence (a factor of 3 is allowed). So may
    // the step count: smooth changes of the path, far below its
    // integration error, move it by up to about 10 % (measured by
    // evaluating the atmosphere at y + x²/(2R) instead, for R from
    // 6.35e6 m to 6.40e6 m: 271 to 297 steps at the default tolerances and
    // 531 to 581 at the tight ones, against 270 and 541 with constant
    // gravity), so 25 % more is allowed; a step size driven by the
    // rounding would take many times more.
    let gravity = field(45.0, 1000.0, 30.0);
    let muzzle_gravity = gravity
        .magnitude_at(
            Length::from_meters(0.0),
            Length::from_meters(0.0),
            Length::from_meters(0.0),
        )
        .unwrap();
    let shot = |integrator: Integrator, fps: f64, normal: bool| {
        let base = Shot::new(
            Projectile::from_mass_and_diameter(
                support::drag_table(),
                mass(),
                support::diameter(),
                1.0,
            )
            .unwrap(),
            StandardAtmosphere::new(),
            Velocity::from_feet_per_second(fps),
        )
        .with_muzzle_altitude(Length::from_meters(1000.0))
        .with_elevation(Angle::from_nato_mils(14.95))
        .with_integrator(integrator);
        if normal {
            base.with_normal_gravity(gravity)
        } else {
            base.with_gravity(muzzle_gravity)
        }
    };
    let ranges: Vec<Length> = (1..=20)
        .map(|k| Length::from_meters(100.0 * f64::from(k)))
        .collect();
    // The largest height, time and speed errors over the ranges.
    let errors = |normal: bool| {
        let run = |integrator: Integrator, fps: f64| {
            shot(integrator, fps, normal).trajectory(&ranges).unwrap()
        };
        let reference = run(tight(), 2600.0);
        let default = run(Integrator::default(), 2600.0);
        let faster = run(tight(), 2601.0);
        let mut worst = [0.0_f64; 3];
        for ((d, r), f) in default.iter().zip(&reference).zip(&faster) {
            let error = (d.height.meters() - r.height.meters()).abs();
            let effect = (f.height.meters() - r.height.meters()).abs();
            assert!(error < 1e-6, "height error {error} at {:?}", r.range);
            assert!(error * 100.0 < effect, "error {error}, effect {effect}");
            let time = rel(d.time.seconds(), r.time.seconds());
            assert!(time < 1e-8, "time error {time} at {:?}", r.range);
            let (dv, rv, fv) = (
                d.velocity.meters_per_second(),
                r.velocity.meters_per_second(),
                f.velocity.meters_per_second(),
            );
            assert!(rel(dv, rv) < 1e-8, "speed error at {:?}", r.range);
            assert!((dv - rv).abs() * 100.0 < (fv - rv).abs());
            worst = [
                worst[0].max(error),
                worst[1].max(time),
                worst[2].max(rel(dv, rv)),
            ];
        }
        worst
    };
    let normal = errors(true);
    let constant = errors(false);
    for (n, c) in normal.iter().zip(&constant) {
        assert!(
            *n <= 3.0 * c,
            "normal gravity {normal:?}, constant {constant:?}"
        );
    }
    for integrator in [Integrator::default(), tight()] {
        let normal = steps_needed(&shot(integrator, 2600.0, true), &ranges);
        let constant = steps_needed(&shot(integrator, 2600.0, false), &ranges);
        assert!(
            normal * 4 <= constant * 5,
            "{normal} steps with normal gravity, {constant} with constant"
        );
    }
}

// ----------------------------------------------------------------- limits

#[test]
fn invalid_inputs_are_rejected() {
    let ok = Angle::from_degrees(10.0);
    let zero = Length::from_meters(0.0);
    for lat in [90.0001, -90.0001, f64::NAN] {
        assert!(matches!(
            NormalGravity::new(Angle::from_degrees(lat), zero, ok),
            Err(Error::InvalidParameter {
                parameter: "latitude",
                ..
            })
        ));
        assert!(matches!(
            normal_gravity(Angle::from_degrees(lat), zero),
            Err(Error::InvalidParameter {
                parameter: "latitude",
                ..
            })
        ));
    }
    assert!(matches!(
        NormalGravity::new(ok, zero, Angle::from_radians(f64::INFINITY)),
        Err(Error::InvalidParameter {
            parameter: "azimuth",
            ..
        })
    ));
    assert!(matches!(
        NormalGravity::new(ok, Length::from_meters(f64::NAN), ok),
        Err(Error::InvalidParameter {
            parameter: "ellipsoidal height",
            ..
        })
    ));
    for h in [-1000.001, 100_000.001, 1e7] {
        let expected = Error::GravityHeightOutOfRange {
            height_m: h,
            min_m: -1000.0,
            max_m: 100_000.0,
        };
        assert_eq!(
            NormalGravity::new(ok, Length::from_meters(h), ok),
            Err(expected.clone())
        );
        assert_eq!(normal_gravity(ok, Length::from_meters(h)), Err(expected));
    }
    // The limits themselves are valid.
    for h in [-1000.0, 100_000.0] {
        assert!(NormalGravity::new(ok, Length::from_meters(h), ok).is_ok());
        assert!(normal_gravity(ok, Length::from_meters(h)).is_ok());
    }
    let f = field(10.0, 0.0, 0.0);
    assert!(matches!(
        f.magnitude_at(Length::from_meters(f64::NAN), zero, zero),
        Err(Error::InvalidParameter { .. })
    ));
    assert!(matches!(
        f.magnitude_at(zero, Length::from_meters(-1500.0), zero),
        Err(Error::GravityHeightOutOfRange { .. })
    ));
}

#[test]
fn trajectory_leaving_the_valid_heights_is_an_error() {
    // From 99.99 km above the ellipsoid, fired steeply upward: the path
    // passes 100 km within the first range.
    let shot = vacuum_shot(300.0)
        .with_elevation(Angle::from_degrees(80.0))
        .with_normal_gravity(field(30.0, 99_990.0, 0.0));
    let result = shot.trajectory(&[Length::from_meters(100.0)]);
    assert!(
        matches!(result, Err(Error::GravityHeightOutOfRange { max_m, .. }) if max_m == 100_000.0),
        "{result:?}"
    );
}
