// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The G2, G5, G6, G7 and G8 standard drag functions, from tables of C_D
//! against Mach number.
//!
//! The tables are the US Army Ballistic Research Laboratory's standard drag
//! functions as distributed by JBM Ballistics (jbmballistics.com, files
//! `mcg2.txt`, `mcg5.txt`, `mcg6.txt`, `mcg7.txt` and `mcg8.txt`), who
//! state that they obtained them from BRL. They are held exactly as
//! distributed (`standard_tables.rs`, generated from the files by script):
//! C_D to four decimals at Mach steps of 0.025 to 0.2 from Mach 0 to 5.
//!
//! # Interpolation
//!
//! Between table points C_D is interpolated by piecewise cubic Hermite
//! interpolation in Mach number with shape-preserving slopes, the method of
//! [`Interpolation::MonotoneCubic`](super::Interpolation::MonotoneCubic):
//! the curve passes through every point, has a continuous slope and adds no
//! extremum. The slopes depend only on the neighbouring points, so they are
//! computed where they are needed and the evaluation does not allocate.
//!
//! The choice was made by comparison with linear interpolation:
//!
//! - Rebuilt from every second point only, the cubic reproduces the omitted
//!   points better than linear interpolation for all five tables (worst
//!   absolute C_D error, the two alternating halves: G2 0.011 against
//!   0.021, G5 0.0020 against 0.0080, G6 0.0014 against 0.0066, G7 0.019
//!   against 0.030, G8 0.0089 against 0.020; the r.m.s. error is 1.7 to 5.5
//!   times smaller).
//! - With the full tables the two differ by at most 0.0062 (G2), 0.0019
//!   (G5), 0.0017 (G6), 0.0075 (G7) and 0.0051 (G8) in C_D, all in the
//!   transonic drag rise near Mach 0.93 to 1.04 (up to 2.6 % of the linearly
//!   interpolated value);
//!   below Mach 0.85 and above Mach 1.25 by at most 0.0011 (G5, below
//!   Mach 0.85) and otherwise 0.00035.
//! - In a G7 rifle trajectory (ballistic coefficient 0.25 lb/in²,
//!   2800 ft/s, standard atmosphere, to 1000 m, where the speed falls to
//!   Mach 1.01) the two give speeds that differ by at most 0.027 m/s
//!   (6.3 × 10⁻⁵ relative) and heights that differ by 0.53 mm at 1000 m.
//! - Linear interpolation makes the slope of C_D jump at every point, which
//!   weakens the step-doubling error estimate of the adaptive integrator.
//!
//! The tables are not thinned, smoothed or refitted.

use crate::error::Error;

use super::standard_tables::{G2_TABLE, G5_TABLE, G6_TABLE, G7_TABLE, G8_TABLE};
use super::{DragModel, end_slope, hermite, interior_slope};

/// Width and secant slope of the interval from point `i` to `i + 1`.
fn secant(table: &[(f64, f64)], i: usize) -> Option<(f64, f64)> {
    let (&(x0, y0), &(x1, y1)) = (table.get(i)?, table.get(i + 1)?);
    let h = x1 - x0;
    Some((h, (y1 - y0) / h))
}

/// The shape-preserving slope dC_D/dM at point `i` (the slopes of
/// [`Interpolation::MonotoneCubic`](super::Interpolation::MonotoneCubic)):
/// the weighted harmonic mean of the adjacent secants inside the table, the
/// limited three-point slope at its ends.
fn slope(table: &[(f64, f64)], i: usize) -> Option<f64> {
    if i == 0 {
        let ((h0, d0), (h1, d1)) = (secant(table, 0)?, secant(table, 1)?);
        Some(end_slope(h0, d0, h1, d1))
    } else if i + 1 == table.len() {
        let ((h0, d0), (h1, d1)) = (secant(table, i - 1)?, secant(table, i.checked_sub(2)?)?);
        Some(end_slope(h0, d0, h1, d1))
    } else {
        let ((hp, dp), (hn, dn)) = (secant(table, i - 1)?, secant(table, i)?);
        Some(interior_slope(hp, dp, hn, dn))
    }
}

/// The Mach range of a table: its first and last Mach numbers.
fn range(table: &[(f64, f64)]) -> (f64, f64) {
    let min = table.first().map_or(0.0, |&(m, _)| m);
    let max = table.last().map_or(0.0, |&(m, _)| m);
    (min, max)
}

/// C_D at `mach` from `table` by the shape-preserving cubic, or
/// [`Error::MachOutOfRange`] outside the table.
fn evaluate(table: &[(f64, f64)], mach: f64) -> Result<f64, Error> {
    let (min, max) = range(table);
    let out_of_range = Error::MachOutOfRange { mach, min, max };
    if !(mach.is_finite() && mach >= min && mach <= max) {
        return Err(out_of_range);
    }
    // The interval [M_i, M_i+1] that contains `mach`: the first point above
    // it, less one (the last interval for the last point).
    let i = table
        .partition_point(|&(m, _)| m <= mach)
        .saturating_sub(1)
        .min(table.len().saturating_sub(2));
    let cubic = || {
        let (&(x0, y0), &(x1, y1)) = (table.get(i)?, table.get(i + 1)?);
        let h = x1 - x0;
        Some(hermite(
            (mach - x0) / h,
            h,
            y0,
            y1,
            slope(table, i)?,
            slope(table, i + 1)?,
        ))
    };
    cubic().ok_or(out_of_range)
}

/// Defines one standard drag function: a field-less type evaluated from
/// `$table`, with the documentation shared by all five.
macro_rules! standard_drag_function {
    (
        $(#[$doc:meta])*
        $name:ident, $table:ident, $function:literal, $points:literal
    ) => {
        $(#[$doc])*
        ///
        /// **Experimental**: the table may change if the original BRL table
        /// files become available.
        ///
        /// # Source
        ///
        #[doc = concat!(
            "The table is the US Army Ballistic Research Laboratory's ",
            $function,
            " standard drag function as distributed by JBM Ballistics ",
            "(jbmballistics.com), who state that they obtained it from BRL. ",
            "It has not been checked against the original BRL table files, ",
            "which are not publicly available. It agrees with the coarse ",
            "summary in R. L. McCoy, *Modern Exterior Ballistics*, Table 6.1, ",
            "at its 22 Mach numbers to the printed three decimals. The library ",
            "holds all ",
            $points,
            " points exactly as distributed (C_D to four decimals from Mach 0 ",
            "to 5); nothing is thinned, smoothed or refitted."
        )]
        ///
        /// # Evaluation
        ///
        /// C_D is interpolated in Mach number between the table points by
        /// piecewise cubic Hermite interpolation with shape-preserving
        /// slopes (those of
        /// [`Interpolation::MonotoneCubic`](super::Interpolation::MonotoneCubic)):
        /// it passes through every point, has a continuous slope and adds
        /// no extremum. Rebuilt from every second point, this cubic
        /// reproduces the omitted points of each of the five tables better
        /// than linear interpolation does. The two differ mainly in the
        /// transonic drag rise, by up to 0.0075 in C_D (about 2.6 %) in
        /// the five tables, and by at most 0.0011 below Mach 0.85 and
        /// above Mach 1.25. In a G7 rifle trajectory (0.25 lb/in²,
        /// 2800 ft/s, to 1000 m) the choice changes the speed by at most
        /// 6.3 × 10⁻⁵ relative and the height by 0.53 mm.
        ///
        /// # Integration
        ///
        /// The convergence test uses the G7 function, whose table is built
        /// and interpolated in the same way as the other four. In a G7
        /// trajectory (0.25 lb/in², 2800 ft/s, standard
        /// atmosphere, slowing to Mach 1.01 at 1000 m) the default
        /// tolerances agree with a tight-tolerance reference within
        /// 8.3 × 10⁻⁹ m in height and 1.6 × 10⁻⁹ relative in speed (at
        /// least 3 × 10⁵ times below the effect of a 1 ft/s change in
        /// muzzle velocity), and the error falls steadily, by a factor of
        /// about 10 per decade, as the tolerance is tightened.
        ///
        /// # Valid range
        ///
        /// Mach 0 to 5, the range of the table. Outside it,
        /// [`DragModel::drag_coefficient`] returns
        /// [`Error::MachOutOfRange`]; the function is not extrapolated.
        ///
        /// # Example
        ///
        /// ```
        #[doc = concat!("use openballistics::drag::{DragModel, ", stringify!($name), "};")]
        ///
        #[doc = concat!("let drag = ", stringify!($name), "::new();")]
        /// assert_eq!(drag.mach_range(), (0.0, 5.0));
        /// assert!(drag.drag_coefficient(5.5).is_err());
        /// # Ok::<(), openballistics::Error>(())
        /// ```
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
        #[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
        #[non_exhaustive]
        pub struct $name {}

        impl $name {
            #[doc = concat!("The ", $function, " drag function.")]
            #[must_use]
            pub const fn new() -> Self {
                Self {}
            }
        }

        impl DragModel for $name {
            fn drag_coefficient(&self, mach: f64) -> Result<f64, Error> {
                evaluate(&$table, mach)
            }

            fn mach_range(&self) -> (f64, f64) {
                range(&$table)
            }
        }
    };
}

standard_drag_function! {
    /// The G2 standard drag function (Projectile Type 2), for ballistic
    /// coefficients referenced to G2.
    G2Drag, G2_TABLE, "G2", "85"
}

standard_drag_function! {
    /// The G5 standard drag function (Projectile Type 5), for ballistic
    /// coefficients referenced to G5.
    G5Drag, G5_TABLE, "G5", "76"
}

standard_drag_function! {
    /// The G6 standard drag function (Projectile Type 6), for ballistic
    /// coefficients referenced to G6.
    G6Drag, G6_TABLE, "G6", "79"
}

standard_drag_function! {
    /// The G7 standard drag function (Projectile Type 7), for ballistic
    /// coefficients referenced to G7, as published for many long boattail
    /// rifle bullets.
    G7Drag, G7_TABLE, "G7", "84"
}

standard_drag_function! {
    /// The G8 standard drag function (Projectile Type 8), for ballistic
    /// coefficients referenced to G8.
    G8Drag, G8_TABLE, "G8", "78"
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use crate::drag::{DragTable, Interpolation};

    const TABLES: [(&str, &[(f64, f64)]); 5] = [
        ("G2", &G2_TABLE),
        ("G5", &G5_TABLE),
        ("G6", &G6_TABLE),
        ("G7", &G7_TABLE),
        ("G8", &G8_TABLE),
    ];

    /// The embedded tables have the structure of the distributed files:
    /// the point counts, Mach 0 to 5, strictly increasing Mach numbers and
    /// positive C_D.
    #[test]
    fn table_invariants() {
        let counts = [85, 76, 79, 84, 78];
        for ((name, table), count) in TABLES.iter().zip(counts) {
            assert_eq!(table.len(), count, "{name}");
            assert_eq!(table[0].0, 0.0, "{name}");
            assert_eq!(table[table.len() - 1].0, 5.0, "{name}");
            assert!(table.windows(2).all(|w| w[1].0 > w[0].0), "{name}");
            assert!(table.iter().all(|&(_, c)| c > 0.0 && c < 1.0), "{name}");
        }
    }

    /// The evaluation equals a [`DragTable`] of the same points with the
    /// default monotone cubic, whose slopes are computed for the whole
    /// table at once.
    #[test]
    fn equals_drag_table_with_monotone_cubic() {
        for (name, table) in TABLES {
            let reference =
                DragTable::with_interpolation(table, Interpolation::MonotoneCubic).unwrap();
            for k in 0..=5000 {
                let mach = f64::from(k) * 0.001;
                let expected = reference.drag_coefficient(mach).unwrap();
                let actual = evaluate(table, mach).unwrap();
                assert!(
                    (actual - expected).abs() <= 1e-15,
                    "{name} at {mach}: {actual} vs {expected}"
                );
            }
        }
    }

    /// The comparison with linear interpolation stated in the
    /// documentation: rebuilt from every second point (both alternating
    /// halves, ends kept), the cubic reproduces the omitted points with a
    /// smaller worst and r.m.s. error than linear interpolation, for every
    /// table; and with the full tables the two differ by at most the stated
    /// amounts. The expected values are the printed table points
    /// themselves; the bounds guard the documentation.
    #[test]
    fn comparison_with_linear_interpolation() {
        use alloc::vec::Vec;
        // Documented worst (cubic, linear) over both halves.
        let worst_doc = [
            (0.0112, 0.0207),
            (0.0021, 0.0081),
            (0.0015, 0.0067),
            (0.0189, 0.0300),
            (0.0090, 0.0201),
        ];
        for ((name, table), (cubic_doc, linear_doc)) in TABLES.iter().zip(worst_doc) {
            let (mut cubic_worst, mut linear_worst): (f64, f64) = (0.0, 0.0);
            for parity in [0, 1] {
                let omitted = |i: usize| i % 2 != parity && i != 0 && i + 1 != table.len();
                let kept: Vec<(f64, f64)> = table
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| !omitted(i))
                    .map(|(_, &p)| p)
                    .collect();
                let cubic = DragTable::new(&kept).unwrap();
                let linear = DragTable::with_interpolation(&kept, Interpolation::Linear).unwrap();
                let (mut cubic_squares, mut linear_squares): (f64, f64) = (0.0, 0.0);
                for (_, &(mach, cd)) in table.iter().enumerate().filter(|&(i, _)| omitted(i)) {
                    let c = (cubic.drag_coefficient(mach).unwrap() - cd).abs();
                    let l = (linear.drag_coefficient(mach).unwrap() - cd).abs();
                    cubic_worst = cubic_worst.max(c);
                    linear_worst = linear_worst.max(l);
                    cubic_squares += c * c;
                    linear_squares += l * l;
                }
                // The documented r.m.s. ratio (linear over cubic), 1.7 to
                // 5.5 (measured 1.655 to 5.484, so this guards the
                // documented values).
                let ratio = libm::sqrt(linear_squares / cubic_squares);
                assert!(
                    (1.65..=5.5).contains(&ratio),
                    "{name} half {parity}: {ratio}"
                );
            }
            assert!(cubic_worst < linear_worst, "{name}");
            assert!(cubic_worst <= cubic_doc, "{name}: {cubic_worst}");
            assert!(linear_worst <= linear_doc, "{name}: {linear_worst}");
        }
        // Full tables: documented maxima of |cubic − linear| overall and
        // outside Mach 0.85 to 1.25, sampled at 99 points per interval.
        let difference_doc = [0.0063, 0.0019, 0.0018, 0.0075, 0.0051];
        for ((name, table), overall) in TABLES.iter().zip(difference_doc) {
            let linear = DragTable::with_interpolation(table, Interpolation::Linear).unwrap();
            let (mut worst, mut outside): (f64, f64) = (0.0, 0.0);
            for w in table.windows(2) {
                for k in 1..100 {
                    let mach = w[0].0 + (w[1].0 - w[0].0) * f64::from(k) / 100.0;
                    let d = (evaluate(table, mach).unwrap()
                        - linear.drag_coefficient(mach).unwrap())
                    .abs();
                    worst = worst.max(d);
                    if !(0.85..=1.25).contains(&mach) {
                        outside = outside.max(d);
                    }
                }
            }
            assert!(worst <= overall, "{name}: {worst}");
            let outside_doc = if *name == "G5" { 0.0011 } else { 0.00035 };
            assert!(outside <= outside_doc, "{name}: {outside}");
        }
    }
}
