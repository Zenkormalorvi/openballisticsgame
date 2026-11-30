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
//! ratio of the air density at height y to the standard density δ₀ (whose
//! value is ρ₀ = 1.2034 kg/m³). With ρ the air density, ρ/ρ₀ = H, so
//!
//!   R = (ρ/ρ₀) · G(v) · v / C.
//!
//! The volume does not state the unit of C. Its worked example for the
//! 75-mm gun (p. xxi) uses C = 4.05, the size of the US ballistic
//! coefficient C = w/(i d²) in lb/in² (in kg/m² it would be about 2850):
//! C is taken in lb/in², with v in m/s and R in m/s². This is an inference
//! from that example; it is confirmed by the agreement with the G1 column
//! of R. L. McCoy, *Modern Exterior Ballistics*, Table 6.1 (all 21 rows
//! from Mach 0.5 to 4.0 within 0.00055).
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

use super::DragModel;
use super::g1_table::{G1_TABLE, G1_TABLE_LEN};

/// Speed of sound a₀ that converts Mach number to the velocity of the G1
/// table, 1120.27 ft/s (U.S. Army Materiel Command, *Engineering Design
/// Handbook: Elements of Armament Engineering, Part Two, Ballistics*,
/// AMCP 706-140, which takes the Type 1 function from this table), in m/s
/// via the exact international foot: 341.458 296 m/s.
const REFERENCE_SPEED_OF_SOUND_MPS: f64 = 1120.27 * METERS_PER_FOOT;

/// Standard air density δ₀ = 1.2034 kg/m³ of War Department Document
/// No. 1107 (p. vi: 15 °C, 750 mm of mercury).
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
/// 1888, smoothed in 1917); above 648 m/s the 1924 values follow
/// Charbonnier's tables. AMCP 706-140 names this table as the source of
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
/// ([`G1Drag::reference_speed_of_sound`]). log₁₀ G is interpolated
/// linearly in the argument v²/100 between tabulated arguments, the
/// convention of the table, which is tabulated against v²/100 so that
/// linear interpolation suffices. Then
///
///   C_D = (8 c_u / (π ρ₀)) · G(v) / v ≈ 1487.745 · G(v) / v,
///
/// with c_u = 0.453 592 37 / 0.0254² kg/m² per lb/in² (exact) and the
/// volume's standard density ρ₀ = 1.2034 kg/m³
/// ([`G1Drag::standard_density`]), v in m/s. This follows from the
/// volume's R = (ρ/ρ₀) G(v) v / C with C in lb/in². The volume does not
/// state the unit of C: it is inferred from its worked example (C = 4.05
/// for a 75-mm shell, a value in lb/in²) and confirmed by the agreement
/// below. The function is continuous.
///
/// # Interpolation error
///
/// Bounded by |Δ²|/8 in log₁₀ G, with Δ² the second difference of the
/// printed values at the local step (which includes their rounding, so the
/// bound is conservative), and multiplied by ln 10 for C_D. Measured on the
/// table:
///
/// | Mach number      | v (m/s)     | C_D, relative |
/// |------------------|-------------|---------------|
/// | 0.293 to 2.79    | 100 to 954  | 2.9 × 10⁻⁵    |
/// | 2.79 to 5.31     | 954 to 1814 | 5.8 × 10⁻⁵    |
/// | 0.207 to 0.293   | 71 to 100   | 5.8 × 10⁻⁵    |
/// | 0.131 to 0.207   | 45 to 71    | 1.44 × 10⁻⁴   |
/// | 0.066 to 0.131   | 22 to 45    | 2.5 × 10⁻³    |
/// | 0.029 to 0.066   | 10 to 22    | 1.8 × 10⁻²    |
///
/// Above Mach 0.13 this is no larger than the rounding of the printed
/// values (±0.5 × 10⁻⁴ in log₁₀ G, ±1.15 × 10⁻⁴ relative in C_D). Below,
/// where log₁₀ G curves strongly against v², linear interpolation is
/// markedly less accurate: up to 1.8 % below Mach 0.066 (22 m/s).
///
/// # Agreement with McCoy
///
/// At the 21 Mach numbers from 0.5 to 4.0 of the G1 column of
/// R. L. McCoy, *Modern Exterior Ballistics*, Table 6.1 (three decimals),
/// this function agrees within 0.00055 (worst at Mach 1.0), the print's
/// rounding of ±0.0005 plus the rounding of the 1924 table (±0.00006 at
/// C_D 0.48). Integrated into the Siacci functions it reproduces McCoy's
/// G1 tables within 6 × 10⁻⁵ relative beyond their rounding from 4000 down
/// to 800 ft/s.
///
/// # Valid range
///
/// The tabulated arguments 1 to 32900, that is v from 10 m/s to
/// √3 290 000 ≈ 1813.8 m/s, or Mach 10/341.458… ≈ 0.0293 to ≈ 5.312.
/// Outside it, [`DragModel::drag_coefficient`] returns
/// [`Error::MachOutOfRange`]. The function is not extrapolated to Mach 0
/// (the table's argument 0 is printed blank).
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
/// The slope of the interpolated function changes at every table entry
/// (every 0.1 to 1 m/s of velocity), and since the printed values are
/// rounded to four decimals these changes are as large as the slope
/// itself. The adaptive integrator's step-doubling error estimate is less
/// reliable at such points than on a smooth curve. In a tested trajectory
/// (G1 ballistic coefficient 0.45 lb/in², 2800 ft/s, slowing through Mach 1
/// within 1500 yd) the default tolerances gave errors up to 1.1 × 10⁻⁶ m in
/// height and 2.3 × 10⁻⁷ relative in speed against a converged fixed-step
/// reference: at least 1000 times below the effect of a 1 ft/s change in
/// muzzle velocity, but well above the default relative tolerance, and
/// tightening the tolerances does not reduce the error steadily.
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
    /// Department Document No. 1107, p. vi), which relates the tabulated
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
        // The interval [A_lo, A_hi] that contains the argument: `upper` is
        // the first entry above it (the last entry for the last argument).
        let upper = G1_TABLE
            .partition_point(|&(a, _)| f64::from(a) <= argument)
            .clamp(1, G1_TABLE_LEN - 1);
        let (Some(&(a_lo, l_lo)), Some(&(a_hi, l_hi))) =
            (G1_TABLE.get(upper - 1), G1_TABLE.get(upper))
        else {
            return Err(out_of_range);
        };
        // Linear interpolation of log₁₀ G in v²/100. The integer
        // differences are exact, so log₁₀ G at a tabulated argument is the
        // printed value to the nearest double; the result is accurate to a
        // few ulps of log₁₀ G (≈ 1e-15 relative in C_D).
        let fraction = (argument - f64::from(a_lo)) / (f64::from(a_hi) - f64::from(a_lo));
        let log_lo = (i64::from(l_lo) - VALUE_OFFSET) as f64 / VALUE_SCALE;
        let rise = (i64::from(l_hi) - i64::from(l_lo)) as f64 / VALUE_SCALE;
        let log_g = log_lo + fraction * rise;
        Ok(DRAG_SCALE * libm::pow(10.0, log_g) / v)
    }

    fn mach_range(&self) -> (f64, f64) {
        (
            libm::sqrt(FIRST_ARGUMENT * ARGUMENT_SCALE) / REFERENCE_SPEED_OF_SOUND_MPS,
            libm::sqrt(LAST_ARGUMENT * ARGUMENT_SCALE) / REFERENCE_SPEED_OF_SOUND_MPS,
        )
    }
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

    /// The interpolation error bound stated in the documentation, from the
    /// printed values: |f''| h²/8 in log₁₀ G, with f'' from the second
    /// divided difference over three entries at the interval's own step.
    #[test]
    fn interpolation_error_bound() {
        let value = |a: u16| {
            G1_TABLE
                .iter()
                .find(|e| e.0 == a)
                .map(|e| f64::from(e.1) / VALUE_SCALE)
        };
        let second = |x0: u16, x1: u16, x2: u16| -> Option<f64> {
            let (y0, y1, y2) = (value(x0)?, value(x1)?, value(x2)?);
            let (x0, x1, x2) = (f64::from(x0), f64::from(x1), f64::from(x2));
            Some(2.0 * ((y2 - y1) / (x2 - x1) - (y1 - y0) / (x1 - x0)) / (x2 - x0))
        };
        // (lowest argument, end of the region, documented C_D bound).
        let regions: [(u16, u16, f64); 7] = [
            (1, 5, 1.8e-2),
            (5, 20, 2.5e-3),
            (20, 51, 1.44e-4),
            (51, 100, 5.8e-5),
            (100, 9100, 2.9e-5),
            (9100, 32900, 5.8e-5),
            (8990, 9100, 2.9e-5),
        ];
        for &(lo, hi, bound) in &regions {
            let mut worst: f64 = 0.0;
            for pair in G1_TABLE.windows(2) {
                let ((a, _), (b, _)) = (pair[0], pair[1]);
                if a < lo || a >= hi {
                    continue;
                }
                let h = b - a;
                let curvature = [
                    second(a.saturating_sub(h), a, b),
                    second(a, b, b + h),
                    second(a.saturating_sub(h), a, a + h),
                ]
                .into_iter()
                .flatten()
                .map(f64::abs)
                .fold(0.0, f64::max);
                let error = curvature * f64::from(h) * f64::from(h) / 8.0;
                worst = worst.max(error * core::f64::consts::LN_10);
            }
            assert!(worst > 0.0 && worst <= bound, "[{lo}, {hi}): {worst}");
            assert!(
                worst > 0.8 * bound,
                "[{lo}, {hi}): bound {bound} loose, {worst}"
            );
        }
    }
}
