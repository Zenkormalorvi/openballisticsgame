// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Tests of the built-in G2, G5, G6, G7 and G8 drag functions against their
//! sources:
//!
//! - the tables of C_D against Mach number distributed by JBM Ballistics
//!   (jbmballistics.com, files `mcg2.txt`, `mcg5.txt`, `mcg6.txt`,
//!   `mcg7.txt` and `mcg8.txt`), cited below as "JBM mcgN.txt";
//! - R. L. McCoy, *Modern Exterior Ballistics*, Table 6.1 (p. 112).
//!
//! Every expected value is a number from these sources or a closed form
//! evaluated here from such numbers; none comes from the code under test.

use openballistics::Error;
use openballistics::atmosphere::StandardAtmosphere;
use openballistics::drag::{DragModel, G2Drag, G5Drag, G6Drag, G7Drag, G8Drag};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Projectile, Shot,
};
use openballistics::units::{Angle, AngularVelocity, ArealDensity, Length, Time, Velocity};

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

/// The five functions in the column order of McCoy's Table 6.1.
fn functions() -> [(&'static str, Box<dyn DragModel>); 5] {
    [
        ("G2", Box::new(G2Drag::new())),
        ("G5", Box::new(G5Drag::new())),
        ("G6", Box::new(G6Drag::new())),
        ("G7", Box::new(G7Drag::new())),
        ("G8", Box::new(G8Drag::new())),
    ]
}

#[test]
fn reproduces_distributed_points() {
    // (Mach, C_D) as distributed: the first and last points of each file
    // and a few in between, including points at the irregular spacings.
    let points: [&[(f64, f64)]; 5] = [
        // JBM mcg2.txt.
        &[
            (0.0, 0.2303),
            (0.775, 0.1664),
            (1.075, 0.4114),
            (3.1, 0.2262),
            (5.0, 0.1648),
        ],
        // JBM mcg5.txt.
        &[
            (0.0, 0.1710),
            (0.875, 0.1672),
            (1.4, 0.4406),
            (2.6, 0.3269),
            (5.0, 0.2280),
        ],
        // JBM mcg6.txt.
        &[
            (0.0, 0.2617),
            (1.15, 0.4497),
            (1.225, 0.4464),
            (4.2, 0.1794),
            (5.0, 0.1574),
        ],
        // JBM mcg7.txt.
        &[
            (0.0, 0.1198),
            (0.725, 0.1207),
            (1.0, 0.3803),
            (1.05, 0.4043),
            (1.5, 0.3440),
            (5.0, 0.1618),
        ],
        // JBM mcg8.txt.
        &[
            (0.0, 0.2105),
            (0.825, 0.2104),
            (1.075, 0.4493),
            (2.5, 0.2802),
            (5.0, 0.1713),
        ],
    ];
    for ((name, model), points) in functions().iter().zip(points) {
        assert_eq!(model.mach_range(), (0.0, 5.0), "{name}");
        for &(mach, cd) in points {
            let actual = model.drag_coefficient(mach).unwrap();
            assert!(rel(actual, cd) < 1e-15, "{name} at {mach}: {actual}");
        }
    }
}

#[test]
fn reproduces_mccoy_table_6_1() {
    // McCoy, Modern Exterior Ballistics, Table 6.1 (p. 112): columns
    // C_D2, C_D5, C_D6, C_D7 and C_D8 at its 22 Mach numbers, printed to
    // three decimals. Every one of these Mach numbers is a point of each
    // table, so no interpolation enters and the tolerance is the print's
    // rounding, ±0.0005 (four-decimal values ending in 5 round either way).
    let table_6_1: [(f64, [f64; 5]); 22] = [
        (0.0, [0.230, 0.171, 0.262, 0.120, 0.211]),
        (0.5, [0.198, 0.160, 0.216, 0.119, 0.210]),
        (0.6, [0.183, 0.153, 0.213, 0.119, 0.210]),
        (0.7, [0.170, 0.147, 0.212, 0.120, 0.210]),
        (0.8, [0.167, 0.149, 0.215, 0.124, 0.210]),
        (0.9, [0.183, 0.182, 0.230, 0.146, 0.211]),
        (0.95, [0.259, 0.241, 0.273, 0.205, 0.257]),
        (1.0, [0.398, 0.338, 0.360, 0.380, 0.407]),
        (1.05, [0.410, 0.403, 0.426, 0.404, 0.448]),
        (1.1, [0.411, 0.420, 0.447, 0.401, 0.448]),
        (1.2, [0.402, 0.434, 0.448, 0.388, 0.435]),
        (1.3, [0.390, 0.439, 0.439, 0.373, 0.421]),
        (1.4, [0.376, 0.441, 0.428, 0.358, 0.406]),
        (1.5, [0.359, 0.439, 0.416, 0.344, 0.392]),
        (1.6, [0.343, 0.433, 0.404, 0.332, 0.378]),
        (1.8, [0.315, 0.412, 0.379, 0.312, 0.352]),
        (2.0, [0.293, 0.386, 0.352, 0.298, 0.329]),
        (2.2, [0.277, 0.363, 0.325, 0.286, 0.308]),
        (2.5, [0.257, 0.335, 0.288, 0.270, 0.280]),
        (3.0, [0.231, 0.300, 0.241, 0.242, 0.243]),
        (3.5, [0.209, 0.275, 0.209, 0.215, 0.215]),
        (4.0, [0.191, 0.255, 0.187, 0.194, 0.195]),
    ];
    for (column, (name, model)) in functions().iter().enumerate() {
        for &(mach, row) in &table_6_1 {
            let printed = row[column];
            let actual = model.drag_coefficient(mach).unwrap();
            assert!(
                (actual - printed).abs() <= 0.0005 + 1e-12,
                "{name} at Mach {mach}: {actual} vs {printed}"
            );
        }
    }
}

/// C_D on [x1, x2] by the cubic Hermite polynomial through four
/// neighbouring points (x0..x3, y0..y3) of a strictly monotone stretch,
/// with interior slopes the weighted harmonic mean of the adjacent secants
/// (F. N. Fritsch and J. Butland, SIAM J. Sci. Stat. Comput. 5(2), 1984:
/// weights 2h_next + h_prev and h_next + 2h_prev), written out here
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
fn cubic_between_points() {
    // G7 in the drag rise (JBM mcg7.txt: 0.975 0.2993, 1.0 0.3803,
    // 1.025 0.4015, 1.05 0.4043) and G2 where the spacing changes from
    // 0.05 to 0.1 (JBM mcg2.txt: 2.95 0.2333, 3.00 0.2309, 3.10 0.2262,
    // 3.20 0.2217).
    // (model, four neighbouring Mach numbers, their C_D).
    type Case = (Box<dyn DragModel>, [f64; 4], [f64; 4]);
    let cases: [Case; 2] = [
        (
            Box::new(G7Drag::new()),
            [0.975, 1.0, 1.025, 1.05],
            [0.2993, 0.3803, 0.4015, 0.4043],
        ),
        (
            Box::new(G2Drag::new()),
            [2.95, 3.0, 3.1, 3.2],
            [0.2333, 0.2309, 0.2262, 0.2217],
        ),
    ];
    for (model, x, y) in &cases {
        for t in [0.1, 0.5, 0.8] {
            let mach = x[1] + t * (x[2] - x[1]);
            let expected = hermite_through(*x, *y, mach);
            let actual = model.drag_coefficient(mach).unwrap();
            assert!(
                rel(actual, expected) < 1e-12,
                "Mach {mach}: {actual} vs {expected}"
            );
            // Between the two points' values: no overshoot.
            let (lo, hi) = (y[1].min(y[2]), y[1].max(y[2]));
            assert!(actual > lo && actual < hi, "Mach {mach}");
        }
    }
}

#[test]
fn cubic_in_first_interval() {
    // G2 from Mach 0 to 0.05 (JBM mcg2.txt: 0.00 0.2303, 0.05 0.2298,
    // 0.10 0.2287). At the first point the slope is that of the quadratic
    // through the three end points: with secants δ0, δ1 over h0, h1 that
    // quadratic is p(x) = y0 + δ0 (x − x0) + c (x − x0)(x − x1) with
    // c = (δ1 − δ0)/(h0 + h1), so p'(x0) = δ0 − c h0
    // = ((2h0 + h1)δ0 − h0 δ1)/(h0 + h1). It is used unlimited because it
    // has the sign of δ0 and δ0, δ1 agree in sign. At the second point the
    // slope is the weighted harmonic mean of δ0 and δ1. Written out here
    // independently of the library.
    let (x, y) = ([0.0, 0.05, 0.10], [0.2303, 0.2298, 0.2287]);
    let (h0, h1) = (x[1] - x[0], x[2] - x[1]);
    let (d0, d1) = ((y[1] - y[0]) / h0, (y[2] - y[1]) / h1);
    let slope_0 = ((2.0 * h0 + h1) * d0 - h0 * d1) / (h0 + h1);
    assert!(slope_0 * d0 > 0.0 && d0 * d1 > 0.0);
    let (w1, w2) = (2.0 * h1 + h0, h1 + 2.0 * h0);
    let slope_1 = (w1 + w2) / (w1 / d0 + w2 / d1);
    let model = G2Drag::new();
    for t in [0.0, 0.2, 0.5, 0.9, 1.0] {
        let mach = x[0] + t * h0;
        let (t2, t3) = (t * t, t * t * t);
        let expected = (2.0 * t3 - 3.0 * t2 + 1.0) * y[0]
            + (t3 - 2.0 * t2 + t) * h0 * slope_0
            + (-2.0 * t3 + 3.0 * t2) * y[1]
            + (t3 - t2) * h0 * slope_1;
        let actual = model.drag_coefficient(mach).unwrap();
        assert!(
            rel(actual, expected) < 1e-13,
            "Mach {mach}: {actual} vs {expected}"
        );
    }
}

#[test]
fn continuous_with_continuous_slope() {
    // At points of each table, including points where the spacing changes
    // (0.70/0.725 and 1.40/1.50 in G7, 4.00/4.20 in all), the function is
    // continuous and its slope is continuous: one-sided second-order
    // difference quotients over 1e-7 in Mach agree.
    for (name, model) in functions() {
        for mach in [0.5, 0.7, 0.725, 0.9, 1.0, 1.4, 1.5, 2.5, 4.0, 4.2] {
            let cd = |m: f64| model.drag_coefficient(m).unwrap();
            let e = 1e-7;
            assert!(
                (cd(mach - 1e-12) - cd(mach + 1e-12)).abs() < 1e-11,
                "{name} {mach}"
            );
            let left = (3.0 * cd(mach) - 4.0 * cd(mach - e) + cd(mach - 2.0 * e)) / (2.0 * e);
            let right = (-3.0 * cd(mach) + 4.0 * cd(mach + e) - cd(mach + 2.0 * e)) / (2.0 * e);
            assert!(
                (left - right).abs() < 1e-4 * left.abs().max(1e-2),
                "{name} at Mach {mach}: slopes {left} and {right}"
            );
        }
    }
}

#[test]
fn range_errors_at_both_ends() {
    for (name, model) in functions() {
        assert!(model.drag_coefficient(0.0).is_ok(), "{name}");
        assert!(model.drag_coefficient(5.0).is_ok(), "{name}");
        for mach in [
            -1e-12,
            5.0 * (1.0 + 1e-12),
            -1.0,
            6.0,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            match model.drag_coefficient(mach) {
                Err(Error::MachOutOfRange { min, max, .. }) => {
                    assert_eq!((min, max), (0.0, 5.0), "{name}");
                }
                other => panic!("{name} at Mach {mach}: {other:?}"),
            }
        }
        let message = model.drag_coefficient(5.5).unwrap_err().to_string();
        assert!(message.contains("drag model"), "{message}");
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

/// A G7 rifle trajectory: ballistic coefficient 0.25 lb/in² referenced to
/// G7, 2800 ft/s, standard atmosphere, every 100 m to 1000 m, where the
/// speed falls to about Mach 1.
fn g7_rifle(integrator: Integrator, muzzle_fps: f64) -> Vec<(f64, f64, f64)> {
    let ranges: Vec<Length> = (1..=10)
        .map(|k| Length::from_meters(100.0 * f64::from(k)))
        .collect();
    Shot::new(
        Projectile::new(
            G7Drag::new(),
            BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.25)).unwrap(),
        ),
        StandardAtmosphere::new(),
        Velocity::from_feet_per_second(muzzle_fps),
    )
    .with_elevation(Angle::from_moa(40.0))
    .with_integrator(integrator)
    .trajectory(&ranges)
    .unwrap()
    .iter()
    .map(|p| {
        (
            p.height.meters(),
            p.velocity.meters_per_second(),
            p.time.seconds(),
        )
    })
    .collect()
}

#[test]
fn g7_trajectory_converges() {
    let reference = g7_rifle(adaptive(1e-13), 2800.0);
    let default = g7_rifle(Integrator::default(), 2800.0);
    let faster = g7_rifle(adaptive(1e-13), 2801.0);
    // Through the transonic drag rise by 1000 m (Mach 1 is about 340 m/s
    // in the standard atmosphere at sea level).
    assert!(reference.last().unwrap().1 < 350.0);
    // The tight reference agrees with fixed-step RK4 at 50 µs (an
    // independent integration without error control) far below the
    // default-tolerance error. Measured: 5.9e-11 m, 6.5e-12 relative.
    let fixed = g7_rifle(
        Integrator::FixedRungeKutta4 {
            step: Time::from_seconds(50e-6),
        },
        2800.0,
    );
    for (r, x) in reference.iter().zip(&fixed) {
        assert!((r.0 - x.0).abs() < 1e-8, "{r:?} vs {x:?}");
        assert!(rel(r.1, x.1) < 1e-9, "{r:?} vs {x:?}");
    }
    for ((d, r), f) in default.iter().zip(&reference).zip(&faster) {
        let error = (d.0 - r.0).abs();
        let effect = (f.0 - r.0).abs();
        let speed_error = (d.1 - r.1).abs();
        let speed_effect = (f.1 - r.1).abs();
        assert!(error < 1e-7, "height error {error}");
        assert!(speed_error < 1e-8 * r.1, "speed error {speed_error}");
        assert!(rel(d.2, r.2) < 1e-8);
        // At least two orders of magnitude below the effect of 1 ft/s in
        // muzzle velocity. Measured: height error up to 8.3e-9 m, speed
        // 1.6e-9 relative, time 6.8e-10 relative; effect/error at least
        // 7.2e5 in height and 3.1e5 in speed.
        assert!(error * 100.0 < effect, "error {error}, effect {effect}");
        assert!(
            speed_error * 100.0 < speed_effect,
            "{speed_error} vs {speed_effect}"
        );
    }
}

#[test]
fn g7_trajectory_error_falls_with_tolerance() {
    // Maximum relative speed error against relative tolerance 1e-14.
    let reference = g7_rifle(adaptive(1e-14), 2800.0);
    let mut previous = f64::INFINITY;
    for tolerance in [1e-9, 1e-10, 1e-11, 1e-12] {
        let error = g7_rifle(adaptive(tolerance), 2800.0)
            .iter()
            .zip(&reference)
            .map(|(a, b)| rel(a.1, b.1))
            .fold(0.0, f64::max);
        // Measured: 2.5e-8, 1.6e-9, 1.5e-10 and 1.4e-11, a factor of 10 to
        // 15 per decade.
        assert!(error < 0.4 * previous, "tolerance {tolerance}: {error}");
        assert!(error < 1e3 * tolerance, "tolerance {tolerance}: {error}");
        previous = error;
    }
}

#[cfg(feature = "serde")]
#[test]
fn serde_round_trip() {
    let json = serde_json::to_string(&G7Drag::new()).unwrap();
    assert_eq!(
        serde_json::from_str::<G7Drag>(&json).unwrap(),
        G7Drag::new()
    );
    let json = serde_json::to_string(&G2Drag::new()).unwrap();
    assert_eq!(
        serde_json::from_str::<G2Drag>(&json).unwrap(),
        G2Drag::new()
    );
}
