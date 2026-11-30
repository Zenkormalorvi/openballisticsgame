// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The G1 standard drag function, evaluated from the 1924 table of the US
//! Army Ordnance Department.
//!
//! # From the tabulated G(v) to a drag coefficient
//!
//! The 1924 volume (War Department Document No. 1107, pp. v–vi) writes the
//! retardation of a projectile as R = F(v) δ/K with F(v) = v G(v), and
//! δ/K = H(y)/C, where C = K/δ₀ is the ballistic coefficient and H(y) the
//! ratio of the air density at height y to the standard density δ₀ at the
//! muzzle (whose value, p. ix, is ρ₀ = 1.2034 kg/m³). With ρ the air
//! density, ρ/ρ₀ = H, so
//!
//!   R = (ρ/ρ₀) · G(v) · v / C.
//!
//! The volume does not state the unit of C. Its worked example for the
//! 75-mm gun (p. xxi) uses a summit ballistic coefficient C_s = 4.05 at a
//! summit height of 4807.98 m, that is C ≈ 2.46 at the gun
//! (log C = log C_s − 0.000045 y_s, p. xxi): the size of the US ballistic
//! coefficient C = w/(i d²) in lb/in², whereas in kg/m² it would be of the
//! order of 10³. C is taken in lb/in², with v in m/s and R in m/s². This is
//! an inference from that example; it is confirmed by the agreement with
//! the G1 column of R. L. McCoy, *Modern Exterior Ballistics*, Table 6.1
//! (all 21 rows from Mach 0.5 to 4.0 within 0.00056).
//!
//! The same retardation in terms of the drag coefficient is
//! R = ρ S C_D v² / (2m) with S = π d²/4 (McCoy, (5.2)–(5.3)), that is
//! R = π ρ C_D v² / (8 m/d²). With m/d² = c_u · C, where
//! c_u = 0.453 592 37 / 0.0254² kg/m² per lb/in² (exact, ≈ 703.0696),
//! equating the two expressions gives
//!
//!   π ρ C_D v² / (8 c_u C) = ρ G v / (ρ₀ C),
//!   C_D = (8 c_u / (π ρ₀)) · G(v) / v ≈ 1487.745 · G(v) / v.
//!
//! The density ρ cancels, so C_D depends on the velocity alone; it is then
//! applied as a function of Mach number through v = M · a₀.

use core::f64::consts::PI;

use crate::error::Error;
use crate::units::{Density, KILOGRAMS_PER_POUND, METERS_PER_FOOT, METERS_PER_INCH, Velocity};

use super::g1_table::{G1_TABLE, G1_TABLE_LEN};
use super::{DragModel, end_slope, hermite, interior_slope};

/// Speed of sound a₀ that converts Mach number to the velocity of the G1
/// table, 1120.27 ft/s (U.S. Army Materiel Command, *Engineering Design
/// Handbook: Elements of Armament Engineering, Part Two, Ballistics*,
/// AMCP 706-140, which takes the Type 1 function from this table), in m/s
/// via the exact international foot: 341.458 296 m/s.
const REFERENCE_SPEED_OF_SOUND_MPS: f64 = 1120.27 * METERS_PER_FOOT;

/// Standard air density δ₀ = 1.2034 kg/m³ at the muzzle of War Department
/// Document No. 1107 (p. ix, assumption 5: 15 °C, 750 mm of mercury).
const STANDARD_DENSITY_KG_PER_M3: f64 = 1.2034;

/// kg/m² per lb/in², exact: 0.453 592 37 kg / (0.0254 m)².
const KG_PER_M2_PER_LB_PER_IN2: f64 = KILOGRAMS_PER_POUND / (METERS_PER_INCH * METERS_PER_INCH);

/// C_D = DRAG_SCALE · G(v) / v with G in the table's units and v in m/s
/// (module documentation): 8 c_u / (π ρ₀) ≈ 1487.745.
const DRAG_SCALE: f64 = 8.0 * KG_PER_M2_PER_LB_PER_IN2 / (PI * STANDARD_DENSITY_KG_PER_M3);

/// The scale of the table's integers: values are 10⁴ (10 + log₁₀ G),
/// arguments v²/100.
const VALUE_SCALE: f64 = 1e4;
/// The integer value that stands for 10 + log₁₀ G = 10, i.e. G = 1.
const VALUE_OFFSET: i64 = 100_000;
/// v² per unit of the table's argument, m²/s².
const ARGUMENT_SCALE: f64 = 100.0;

/// First and last tabulated arguments (v = 10 m/s and ≈ 1813.8 m/s).
const FIRST_ARGUMENT: f64 = 1.0;
const LAST_ARGUMENT: f64 = 32_900.0;

/// The G1 standard drag function (Projectile Type 1, the Gâvre
/// Commission's function), from the 1924 table of the US Army Ordnance
/// Department.
///
/// This is the drag function of the usual G1 ballistic coefficient
/// C = w/(i d²) in lb/in²: use it with a
/// [`BallisticCoefficient`](crate::trajectory::BallisticCoefficient)
/// referenced to G1, as published for most bullets.
///
/// # Source
///
/// Table Ia, "Log G(v)", of Ordnance Department, U.S. Army, *Exterior
/// Ballistic Tables Based on Numerical Integration*, Vol. I, War Department
/// Document No. 1107, Government Printing Office, 1924, pp. 2–7. It
/// tabulates the function of the French Gâvre Commission (from firings of
/// 1888, smoothed in 1917); from 648 to 1200 m/s the 1924 values follow
/// Charbonnier's tables, and above 1200 m/s (Mach ≈ 3.514) up to the end
/// of the table, about 1800 m/s, they were obtained by the 1924 authors
/// "by a method of extrapolation" (pp. v–vi). AMCP 706-140 names this table as the source of
/// the Type 1 drag function. The library holds all 2947 printed values,
/// exactly as printed: 10 + log₁₀ G to four decimals against the argument
/// v²/100 (v in m/s), in steps of 1 up to 2010, of 10 up to 8990 and of
/// 100 from 9100 to 32900. The value printed for argument 9000 repeats that
/// of 8900 and contradicts its neighbours; it is a misprint and is left out
/// (the table is interpolated between 8990 and 9100 there). Nothing is
/// smoothed, thinned or refitted.
///
/// # Evaluation
///
/// The Mach number gives the velocity v = M · a₀ with a₀ = 1120.27 ft/s
/// ([`G1Drag::reference_speed_of_sound`]) and the argument A = v²/100.
/// log₁₀ G is interpolated between the printed values, as a function of
/// ln A, by piecewise cubic Hermite interpolation with shape-preserving
/// slopes (those of
/// [`Interpolation::MonotoneCubic`](super::Interpolation::MonotoneCubic),
/// through every printed value). Then
///
///   C_D = (8 c_u / (π ρ₀)) · G(v) / v ≈ 1487.745 · G(v) / v,
///
/// with c_u = 0.453 592 37 / 0.0254² kg/m² per lb/in² (exact) and the
/// volume's standard density ρ₀ = 1.2034 kg/m³
/// ([`G1Drag::standard_density`]), v in m/s. This follows from the
/// volume's R = (ρ/ρ₀) G(v) v / C with C in lb/in². The volume does not
/// state the unit of C: it is inferred from its worked example (a 75-mm
/// shell with C ≈ 2.46 at the gun, a value in lb/in²) and confirmed by the
/// agreement below. The function and its slope are continuous. The
/// interpolated log₁₀ G is monotone in ln A between entries, as the table
/// is; C_D itself is not monotone (it has a maximum near Mach 1.4).
///
/// # Interpolation
///
/// The table is arranged for linear interpolation in v²/100. Linear
/// interpolation of the printed values, which are rounded to four decimals,
/// makes the slope of C_D jump at every entry (every 0.1 to 1 m/s) by about
/// as much as the slope itself. Those jumps defeat the step-doubling error
/// estimate of the adaptive integrator: its error then no longer falls
/// steadily with the tolerance. The cubic has a continuous slope and
/// removes this. It is taken in ln A rather than A because at low speed,
/// where the drag is nearly proportional to v², log₁₀ G ≈ ½ log₁₀ A + const,
/// which is linear in ln A but strongly curved in A.
///
/// Above Mach 0.207 the cubic differs from linear interpolation in A by at
/// most 6.6 × 10⁻⁵ relative in C_D, below the rounding of the printed values
/// (±0.5 × 10⁻⁴ in log₁₀ G, ±1.15 × 10⁻⁴ relative in C_D), so the choice
/// changes nothing beyond the precision of the source. Below, the
/// difference is the error of linear interpolation, which grows as
/// log₁₀ G curves against A: 1.44 × 10⁻⁴ (Mach 0.131 to 0.207),
/// 2.0 × 10⁻³ (0.066 to 0.131) and 3.0 × 10⁻² (0.029 to 0.066). Rebuilt
/// from every second entry only, the cubic reproduces the omitted entries
/// below Mach 0.207 within 2.0 × 10⁻⁴ relative (linear interpolation in A:
/// 7 × 10⁻²), at twice the table's spacing; with the full table its error
/// is estimated to be at or below the rounding of the printed values
/// throughout.
///
/// # Agreement with McCoy
///
/// At the 21 Mach numbers from 0.5 to 4.0 of the G1 column of
/// R. L. McCoy, *Modern Exterior Ballistics*, Table 6.1 (three decimals),
/// this function agrees within 0.00056 (worst 0.000554, at Mach 1.0), the
/// print's rounding of ±0.0005 plus the rounding of the 1924 table
/// (±0.00006 at C_D 0.48). Integrated into the Siacci functions it reproduces McCoy's
/// G1 tables within 6 × 10⁻⁵ relative beyond their rounding from 4000 down
/// to 800 ft/s.
///
/// # Valid range
///
/// The tabulated arguments 1 to 32900, that is v from 10 m/s to
/// √3 290 000 ≈ 1813.8 m/s, or Mach 10/341.458… ≈ 0.0293 to ≈ 5.312.
/// Above 1200 m/s (Mach ≈ 3.514) the tabulated values are the 1924
/// authors' extrapolation, not measured data; they are part of the
/// standard function as tabulated and are used as printed. Where McCoy's
/// tables reach beyond 1200 m/s they agree with them: Table 6.1 at Mach 4.0
/// (within its rounding) and the G1 Siacci functions at 4000 ft/s
/// (integrated from 4500 ft/s, 1372 m/s). Outside the range,
/// [`DragModel::drag_coefficient`] returns [`Error::MachOutOfRange`]. The
/// function is not extrapolated to Mach 0 (the table's argument 0 is
/// printed blank).
///
/// # Mach similarity
///
/// In a trajectory the Mach number is the airspeed divided by the local
/// speed of sound, so the function is applied in Mach similarity, as
/// McCoy's Table 6.1 tabulates it. The 1924 tables applied it in velocity
/// with a density correction only, so at non-standard temperatures results
/// differ from computations with those tables.
///
/// # Integration
///
/// In a tested trajectory (G1 ballistic coefficient 0.45 lb/in²,
/// 2800 ft/s, slowing through Mach 1 within 1500 yd) the default
/// tolerances agree with a tight-tolerance reference within 1.3 × 10⁻⁷ m
/// in height and 9 × 10⁻⁹ relative in speed (at least 4 × 10⁴ times below
/// the effect of a 1 ft/s change in muzzle velocity), and
/// the error falls steadily as the tolerance is tightened.
///
/// # Example
///
/// ```
/// use openballistics::drag::{DragModel, G1Drag};
///
/// let g1 = G1Drag::new();
/// // McCoy, Modern Exterior Ballistics, Table 6.1: 0.657 at Mach 1.5.
/// assert!((g1.drag_coefficient(1.5)? - 0.657).abs() < 6e-4);
/// # Ok::<(), openballistics::Error>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct G1Drag {}

impl G1Drag {
    /// The G1 drag function.
    #[must_use]
    pub const fn new() -> Self {
        Self {}
    }

    /// The standard air density ρ₀ = 1.2034 kg/m³ of the 1924 tables (War
    /// Department Document No. 1107, p. ix), which relates the tabulated
    /// G(v) to a drag coefficient.
    #[must_use]
    pub fn standard_density() -> Density {
        Density::from_kilograms_per_cubic_meter(STANDARD_DENSITY_KG_PER_M3)
    }

    /// The speed of sound a₀ = 1120.27 ft/s (341.458 296 m/s) that converts
    /// Mach number to the velocity of the table (AMCP 706-140).
    #[must_use]
    pub fn reference_speed_of_sound() -> Velocity {
        Velocity::from_meters_per_second(REFERENCE_SPEED_OF_SOUND_MPS)
    }
}

impl DragModel for G1Drag {
    fn drag_coefficient(&self, mach: f64) -> Result<f64, Error> {
        let (min, max) = self.mach_range();
        let out_of_range = Error::MachOutOfRange { mach, min, max };
        if !(mach.is_finite() && mach >= min && mach <= max) {
            return Err(out_of_range);
        }
        let v = mach * REFERENCE_SPEED_OF_SOUND_MPS;
        // At the ends of the Mach range v²/100 may miss the end arguments
        // by an ulp or two; only that rounding is absorbed here.
        let argument = (v * v / ARGUMENT_SCALE).clamp(FIRST_ARGUMENT, LAST_ARGUMENT);
        // The interval [A_i, A_i+1] that contains the argument: the first
        // entry above it, less one (the last interval for the last
        // argument).
        let i = G1_TABLE
            .partition_point(|&(a, _)| f64::from(a) <= argument)
            .clamp(1, G1_TABLE_LEN - 1)
            - 1;
        let log_g = interpolate_log_g(i, libm::log(argument)).ok_or(out_of_range)?;
        Ok(DRAG_SCALE * libm::pow(10.0, log_g) / v)
    }

    fn mach_range(&self) -> (f64, f64) {
        (
            libm::sqrt(FIRST_ARGUMENT * ARGUMENT_SCALE) / REFERENCE_SPEED_OF_SOUND_MPS,
            libm::sqrt(LAST_ARGUMENT * ARGUMENT_SCALE) / REFERENCE_SPEED_OF_SOUND_MPS,
        )
    }
}

/// Entry `i` of the table as (ln A, log₁₀ G). The integer difference is
/// exact, so log₁₀ G is the printed value to the nearest double.
fn node(i: usize) -> Option<(f64, f64)> {
    let &(argument, value) = G1_TABLE.get(i)?;
    Some((
        libm::log(f64::from(argument)),
        (i64::from(value) - VALUE_OFFSET) as f64 / VALUE_SCALE,
    ))
}

/// Width and secant slope of the interval from entry `i` to `i + 1`, in
/// (ln A, log₁₀ G).
fn secant(i: usize) -> Option<(f64, f64)> {
    let ((x0, y0), (x1, y1)) = (node(i)?, node(i + 1)?);
    let h = x1 - x0;
    Some((h, (y1 - y0) / h))
}

/// The shape-preserving slope d log₁₀ G / d ln A at entry `i`: the weighted
/// harmonic mean of the adjacent secants inside the table, the limited
/// three-point slope at its ends (the slopes of
/// [`Interpolation::MonotoneCubic`](super::Interpolation::MonotoneCubic)).
/// It depends only on the neighbouring entries, so it is computed where it
/// is needed.
fn slope(i: usize) -> Option<f64> {
    if i == 0 {
        let ((h0, d0), (h1, d1)) = (secant(0)?, secant(1)?);
        Some(end_slope(h0, d0, h1, d1))
    } else if i + 1 == G1_TABLE_LEN {
        let ((h0, d0), (h1, d1)) = (secant(i - 1)?, secant(i.checked_sub(2)?)?);
        Some(end_slope(h0, d0, h1, d1))
    } else {
        let ((hp, dp), (hn, dn)) = (secant(i - 1)?, secant(i)?);
        Some(interior_slope(hp, dp, hn, dn))
    }
}

/// log₁₀ G at x = ln A on the interval from entry `i` to `i + 1`, by the
/// cubic Hermite polynomial with the shape-preserving slopes. It passes
/// through both printed values, so at a tabulated argument it returns the
/// printed value (t = 0 exactly), and its slope is continuous.
fn interpolate_log_g(i: usize, x: f64) -> Option<f64> {
    let ((x0, y0), (x1, y1)) = (node(i)?, node(i + 1)?);
    let h = x1 - x0;
    Some(hermite((x - x0) / h, h, y0, y1, slope(i)?, slope(i + 1)?))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    /// The embedded table has the structure stated in its source: 2947
    /// entries, strictly increasing arguments and values, steps of 1 from
    /// 1 to 2010, of 10 from 2010 to 8990, and of 100 from 9100 to 32900,
    /// with argument 9000 (a misprint) absent.
    #[test]
    fn table_invariants() {
        assert_eq!(G1_TABLE.len(), 2947);
        assert_eq!(G1_TABLE[0], (1, 72395));
        assert_eq!(G1_TABLE[G1_TABLE_LEN - 1], (32900, 97840));
        assert!(G1_TABLE.iter().all(|&(a, _)| a != 9000));
        for pair in G1_TABLE.windows(2) {
            let ((a0, l0), (a1, l1)) = (pair[0], pair[1]);
            assert!(l1 > l0, "values not increasing at {a1}");
            let step = a1 - a0;
            let expected = match a1 {
                2..=2010 => 1,
                2020..=8990 => 10,
                9100 => 110,
                9200..=32900 => 100,
                _ => 0,
            };
            assert_eq!(step, expected, "step at {a1}");
        }
    }

    /// log₁₀ G at argument `a` by linear interpolation in A.
    fn linear(a: f64) -> f64 {
        let i = G1_TABLE
            .partition_point(|&(x, _)| f64::from(x) <= a)
            .clamp(1, G1_TABLE_LEN - 1);
        let ((a0, l0), (a1, l1)) = (G1_TABLE[i - 1], G1_TABLE[i]);
        let t = (a - f64::from(a0)) / f64::from(a1 - a0);
        ((1.0 - t) * f64::from(l0) + t * f64::from(l1)) / VALUE_SCALE - 10.0
    }

    /// The differences from linear interpolation stated in the
    /// documentation, relative in C_D (ln 10 times the difference in
    /// log₁₀ G), sampled at 19 points inside every interval.
    #[test]
    fn difference_from_linear_interpolation() {
        // (lowest argument, end of the region, documented bound).
        let regions: [(u16, u16, f64); 7] = [
            (1, 5, 3.0e-2),
            (5, 20, 2.1e-3),
            (20, 50, 1.5e-4),
            (50, 100, 4.0e-5),
            (100, 2010, 2.5e-5),
            (2010, 9100, 7.0e-5),
            (9100, 32900, 3.5e-5),
        ];
        let rounding = 0.5e-4 * core::f64::consts::LN_10;
        for &(lo, hi, bound) in &regions {
            let mut worst: f64 = 0.0;
            for i in 0..G1_TABLE_LEN - 1 {
                let (a0, a1) = (G1_TABLE[i].0, G1_TABLE[i + 1].0);
                if a0 < lo || a0 >= hi {
                    continue;
                }
                for k in 1..20 {
                    let a = f64::from(a0) + f64::from(k) / 20.0 * f64::from(a1 - a0);
                    let cubic = interpolate_log_g(i, libm::log(a)).unwrap();
                    worst = worst.max((cubic - linear(a)).abs() * core::f64::consts::LN_10);
                }
            }
            assert!(worst <= bound, "[{lo}, {hi}): {worst}");
            // The bounds are the documented values (measured on this
            // code, so this guards the documentation, not the method).
            // Above argument 50 (Mach 0.207) within the printed rounding.
            if lo >= 50 {
                assert!(worst < rounding, "[{lo}, {hi}): {worst}");
            }
        }
    }

    /// The low-speed accuracy stated in the documentation: rebuilt from
    /// every second entry below argument 50, the same cubic in ln A
    /// reproduces the omitted printed values within 2.0e-4 relative in C_D,
    /// whereas linear interpolation in A misses them by up to 7e-2.
    #[test]
    fn low_speed_entries_reproduced_from_every_second_entry() {
        use crate::drag::{Interpolation, interpolate, shape_preserving_slopes};
        use alloc::vec::Vec;
        let kept: Vec<(u16, u32)> = G1_TABLE
            .iter()
            .copied()
            .filter(|&(a, _)| a > 50 || a % 2 == 1)
            .collect();
        let x: Vec<f64> = kept.iter().map(|&(a, _)| libm::log(f64::from(a))).collect();
        let a: Vec<f64> = kept.iter().map(|&(a, _)| f64::from(a)).collect();
        let y: Vec<f64> = kept
            .iter()
            .map(|&(_, l)| f64::from(l) / VALUE_SCALE)
            .collect();
        let slopes_ln = shape_preserving_slopes(&x, &y);
        let (mut cubic_worst, mut linear_worst): (f64, f64) = (0.0, 0.0);
        for &(arg, l) in G1_TABLE.iter().filter(|&&(a, _)| a <= 50 && a % 2 == 0) {
            let printed = f64::from(l) / VALUE_SCALE;
            let at = f64::from(arg);
            let cubic = interpolate(
                &x,
                &y,
                &slopes_ln,
                Interpolation::MonotoneCubic,
                libm::log(at),
            )
            .unwrap();
            let linear = interpolate(&a, &y, &slopes_ln, Interpolation::Linear, at).unwrap();
            cubic_worst = cubic_worst.max((cubic - printed).abs());
            linear_worst = linear_worst.max((linear - printed).abs());
        }
        let (cubic_worst, linear_worst) = (
            cubic_worst * core::f64::consts::LN_10,
            linear_worst * core::f64::consts::LN_10,
        );
        assert!(cubic_worst < 2.0e-4, "{cubic_worst}");
        assert!(linear_worst > 5e-2, "{linear_worst}");
    }
}
