// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Drag coefficient models.
//!
//! A drag model gives the zero-yaw drag coefficient C_D as a function of Mach
//! number. The drag force on a projectile of reference area S moving at
//! speed v through air of density ρ is ½ ρ v² S C_D (R. L. McCoy, *Modern
//! Exterior Ballistics*, Ch. 2, §2.2).
//!
//! [`DragTable`] holds a tabulated C_D-versus-Mach curve. Between table
//! points it interpolates with one of the methods in [`Interpolation`]; it
//! never extrapolates beyond the first or last Mach number and returns
//! [`Error::MachOutOfRange`] instead.
//!
//! Reference drag functions built in:
//!
//! - [`G1Drag`], the G1 standard drag function, evaluated from the 1924
//!   table of the US Army Ordnance Department;
//! - [`G2Drag`], [`G5Drag`], [`G6Drag`], [`G7Drag`] and [`G8Drag`], the
//!   G2, G5, G6, G7 and G8 standard drag functions, from the US Army
//!   Ballistic Research Laboratory's tables as distributed by JBM
//!   Ballistics (experimental);
//! - [`IngallsDrag`], the drag of the standard projectile of the Ingalls
//!   ballistic tables;
//! - [`SmallSphereDrag`], D. G. Miller's drag function for small spheres.
//!
//! Other reference drag functions can be supplied as a [`DragTable`].

mod analytic;
mod g1;
mod g1_table;
mod standard;
mod standard_tables;

use alloc::vec::Vec;

pub use analytic::{IngallsDrag, SmallSphereDrag};
pub use g1::G1Drag;
pub use standard::{G2Drag, G5Drag, G6Drag, G7Drag, G8Drag};

use crate::error::Error;

/// A drag coefficient as a function of Mach number.
///
/// Implement this trait to supply a custom drag model.
pub trait DragModel {
    /// Returns the zero-yaw drag coefficient C_D (dimensionless) at the given
    /// Mach number.
    ///
    /// # Errors
    ///
    /// Returns [`Error::MachOutOfRange`] if `mach` lies outside the range
    /// returned by [`DragModel::mach_range`], or is not finite. Custom
    /// models should report leaving their range with this variant: the
    /// adaptive integrator treats it as a signal to retry with a shorter
    /// step, whereas other errors stop the computation.
    fn drag_coefficient(&self, mach: f64) -> Result<f64, Error>;

    /// The closed interval of Mach numbers over which the model is defined.
    fn mach_range(&self) -> (f64, f64);
}

impl<T: DragModel + ?Sized> DragModel for &T {
    fn drag_coefficient(&self, mach: f64) -> Result<f64, Error> {
        (**self).drag_coefficient(mach)
    }

    fn mach_range(&self) -> (f64, f64) {
        (**self).mach_range()
    }
}

/// A drag model multiplied by a correction factor that varies with Mach
/// number: C_D(M) = C_D,base(M) · (1 + δ(M)), with δ interpolated linearly
/// between corrections δ_j given at Mach knots M_j.
///
/// This is the drag-curve adjustment fitted by
/// [`crate::truing::Truing::with_drag_correction`]. The correction is
/// defined only between the first and last knot: outside them, and outside
/// the base model's range, [`DragModel::drag_coefficient`] returns
/// [`Error::DragCorrectionOutOfRange`] (or the base model's own
/// [`Error::MachOutOfRange`]). It is never extrapolated.
#[derive(Debug, Clone, PartialEq)]
pub struct CorrectedDrag<D> {
    base: D,
    /// Knot Mach numbers, strictly increasing; empty for no correction.
    mach: Vec<f64>,
    /// δ_j at the knots.
    correction: Vec<f64>,
}

impl<D: DragModel> CorrectedDrag<D> {
    /// The base model corrected by `(Mach number, δ)` pairs.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless there are at least two
    /// knots, their Mach numbers are finite, non-negative and strictly
    /// increasing, and every δ is finite and greater than −1 (so the factor
    /// 1 + δ is positive everywhere).
    pub fn new(base: D, corrections: &[(f64, f64)]) -> Result<Self, Error> {
        if corrections.len() < 2 {
            return Err(Error::InvalidParameter {
                parameter: "drag correction knots",
                value: corrections.len() as f64,
                expected: "at least two knots",
            });
        }
        check_knots(corrections.iter().map(|&(m, _)| m))?;
        for &(_, delta) in corrections {
            if !(delta.is_finite() && delta > -1.0) {
                return Err(Error::InvalidParameter {
                    parameter: "drag correction",
                    value: delta,
                    expected: "a finite correction greater than −1",
                });
            }
        }
        Ok(Self {
            base,
            mach: corrections.iter().map(|&(m, _)| m).collect(),
            correction: corrections.iter().map(|&(_, d)| d).collect(),
        })
    }

    /// The base model with no correction (factor exactly 1).
    pub(crate) fn unchanged(base: D) -> Self {
        Self {
            base,
            mach: Vec::new(),
            correction: Vec::new(),
        }
    }

    /// The base model.
    pub fn base(&self) -> &D {
        &self.base
    }

    /// Iterates over the corrections as `(Mach number, δ)`.
    pub fn corrections(&self) -> impl Iterator<Item = (f64, f64)> + '_ {
        self.mach
            .iter()
            .copied()
            .zip(self.correction.iter().copied())
    }

    /// The factor 1 + δ(M), linear between knots.
    fn factor(&self, mach: f64) -> Result<f64, Error> {
        let (Some(&min), Some(&max)) = (self.mach.first(), self.mach.last()) else {
            return Ok(1.0);
        };
        if !(mach.is_finite() && mach >= min && mach <= max) {
            return Err(Error::DragCorrectionOutOfRange { mach, min, max });
        }
        let above = self.mach.partition_point(|&m| m <= mach);
        let i = above
            .saturating_sub(1)
            .min(self.mach.len().saturating_sub(2));
        let (Some(&m0), Some(&m1), Some(&d0), Some(&d1)) = (
            self.mach.get(i),
            self.mach.get(i + 1),
            self.correction.get(i),
            self.correction.get(i + 1),
        ) else {
            return Err(Error::DragCorrectionOutOfRange { mach, min, max });
        };
        let t = (mach - m0) / (m1 - m0);
        Ok(1.0 + ((1.0 - t) * d0 + t * d1))
    }
}

/// Checks that knot Mach numbers are finite, non-negative and strictly
/// increasing.
pub(crate) fn check_knots(mach: impl Iterator<Item = f64>) -> Result<(), Error> {
    let mut previous: Option<f64> = None;
    for m in mach {
        if !(m.is_finite() && m >= 0.0) {
            return Err(Error::InvalidParameter {
                parameter: "drag correction knot",
                value: m,
                expected: "a finite, non-negative Mach number",
            });
        }
        if let Some(p) = previous {
            if m <= p {
                return Err(Error::InvalidParameter {
                    parameter: "drag correction knot",
                    value: m,
                    expected: "Mach numbers in strictly increasing order",
                });
            }
        }
        previous = Some(m);
    }
    Ok(())
}

impl<D: DragModel> DragModel for CorrectedDrag<D> {
    fn drag_coefficient(&self, mach: f64) -> Result<f64, Error> {
        let factor = self.factor(mach)?;
        Ok(self.base.drag_coefficient(mach)? * factor)
    }

    fn mach_range(&self) -> (f64, f64) {
        let (lo, hi) = self.base.mach_range();
        match (self.mach.first(), self.mach.last()) {
            (Some(&min), Some(&max)) => (lo.max(min), hi.min(max)),
            _ => (lo, hi),
        }
    }
}

/// A drag coefficient that is the same at every Mach number.
///
/// This is an idealised model. It is useful for closed-form test cases (for
/// example the "square law" solutions in McCoy, Ch. 5, §5.5) and for
/// projectiles whose tabulated drag is constant over the speeds of
/// interest. It is valid for all non-negative Mach numbers.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "ConstantDragData", into = "ConstantDragData")
)]
pub struct ConstantDrag {
    drag_coefficient: f64,
}

impl ConstantDrag {
    /// Creates a constant drag model.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless `drag_coefficient` is finite
    /// and not negative.
    pub fn new(drag_coefficient: f64) -> Result<Self, Error> {
        if drag_coefficient.is_finite() && drag_coefficient >= 0.0 {
            Ok(Self { drag_coefficient })
        } else {
            Err(Error::InvalidParameter {
                parameter: "drag coefficient",
                value: drag_coefficient,
                expected: "a finite, non-negative number",
            })
        }
    }
}

/// Serialized form of a [`ConstantDrag`]; validated on deserialization.
#[cfg(feature = "serde")]
#[derive(Clone, Copy, serde::Serialize, serde::Deserialize)]
struct ConstantDragData {
    drag_coefficient: f64,
}

#[cfg(feature = "serde")]
impl TryFrom<ConstantDragData> for ConstantDrag {
    type Error = Error;
    fn try_from(data: ConstantDragData) -> Result<Self, Error> {
        Self::new(data.drag_coefficient)
    }
}

#[cfg(feature = "serde")]
impl From<ConstantDrag> for ConstantDragData {
    fn from(value: ConstantDrag) -> Self {
        Self {
            drag_coefficient: value.drag_coefficient,
        }
    }
}

impl DragModel for ConstantDrag {
    fn drag_coefficient(&self, mach: f64) -> Result<f64, Error> {
        if mach.is_finite() && mach >= 0.0 {
            Ok(self.drag_coefficient)
        } else {
            Err(Error::MachOutOfRange {
                mach,
                min: 0.0,
                max: f64::INFINITY,
            })
        }
    }

    fn mach_range(&self) -> (f64, f64) {
        (0.0, f64::INFINITY)
    }
}

/// How a [`DragTable`] interpolates between its points.
///
/// The choice matters on coarse tables. For example, with the 15-point
/// C_D table of the .308 in, 168 grain bullet of McCoy, *Modern Exterior
/// Ballistics*, Ch. 9 Appendix A, flown at 2750 ft/s in uniform air to
/// 1100 yd (just past Mach 1), the two interpolated curves differ by up to
/// 5.7 % in C_D between table points (in the transonic rise), which gives
/// about 0.12 % in remaining velocity and 0.02 % in drop. Use the interpolation the table
/// was made for when it states one; otherwise the default
/// [`Interpolation::MonotoneCubic`] follows a smooth curve through the
/// points without inventing overshoot.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Interpolation {
    /// Piecewise cubic Hermite interpolation with shape-preserving slopes
    /// (the default).
    ///
    /// The curve passes through every table point, has a continuous first
    /// derivative, and does not overshoot: on any interval where the table
    /// is monotone the interpolant is monotone too, and it adds no new
    /// extremum. Interior slopes are the weighted harmonic mean of the
    /// adjacent secant slopes (zero where the data has a local extremum);
    /// end slopes come from the quadratic through the three end points,
    /// limited to keep the shape. Fritsch and Carlson's sufficient condition
    /// for monotonicity (each slope at most three times the adjacent secant
    /// slope) holds by construction.
    ///
    /// Accuracy: on smooth data the interpolation error falls as the cube of
    /// the table spacing where the table is strictly monotone, and as the
    /// square of the spacing near a local extremum of the table (such as the
    /// transonic drag peak), where the slope is set to zero.
    #[default]
    MonotoneCubic,
    /// Straight lines between table points. Continuous, but the slope jumps
    /// at every point.
    Linear,
}

/// A tabulated drag coefficient curve, C_D versus Mach number.
///
/// Mach numbers must be finite, non-negative and strictly increasing, with
/// at least two points. Drag coefficients must be finite and non-negative.
/// The table is used exactly as given: it is never thinned, smoothed or
/// fitted.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "DragTableData", into = "DragTableData")
)]
pub struct DragTable {
    mach: Vec<f64>,
    drag_coefficient: Vec<f64>,
    /// dC_D/dM at each point (used by [`Interpolation::MonotoneCubic`]).
    slope: Vec<f64>,
    interpolation: Interpolation,
}

impl DragTable {
    /// Creates a drag table from `(mach, drag_coefficient)` points using the
    /// default interpolation ([`Interpolation::MonotoneCubic`]).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidDragTable`] if the points fail validation.
    ///
    /// # Example
    ///
    /// ```
    /// use openballistics::drag::{DragModel, DragTable};
    ///
    /// let table = DragTable::new(&[(0.0, 0.2), (1.0, 0.4), (2.0, 0.3)])?;
    /// assert_eq!(table.drag_coefficient(1.0)?, 0.4);
    /// # Ok::<(), openballistics::Error>(())
    /// ```
    pub fn new(points: &[(f64, f64)]) -> Result<Self, Error> {
        Self::with_interpolation(points, Interpolation::default())
    }

    /// Creates a drag table from `(mach, drag_coefficient)` points with the
    /// given interpolation method.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidDragTable`] if the points fail validation.
    pub fn with_interpolation(
        points: &[(f64, f64)],
        interpolation: Interpolation,
    ) -> Result<Self, Error> {
        validate(points)?;
        let mach: Vec<f64> = points.iter().map(|&(m, _)| m).collect();
        let drag_coefficient: Vec<f64> = points.iter().map(|&(_, c)| c).collect();
        let slope = shape_preserving_slopes(&mach, &drag_coefficient);
        Ok(Self {
            mach,
            drag_coefficient,
            slope,
            interpolation,
        })
    }

    /// The interpolation method in use.
    #[must_use]
    pub fn interpolation(&self) -> Interpolation {
        self.interpolation
    }

    /// Iterates over the table points as `(mach, drag_coefficient)`.
    pub fn points(&self) -> impl Iterator<Item = (f64, f64)> + '_ {
        self.mach
            .iter()
            .copied()
            .zip(self.drag_coefficient.iter().copied())
    }

    fn out_of_range(&self, mach: f64) -> Error {
        let (min, max) = self.mach_range();
        Error::MachOutOfRange { mach, min, max }
    }
}

/// Serialized form of a [`DragTable`]: its points and interpolation method.
/// Deserializing validates the points and recomputes the slopes.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct DragTableData {
    points: Vec<(f64, f64)>,
    interpolation: Interpolation,
}

#[cfg(feature = "serde")]
impl TryFrom<DragTableData> for DragTable {
    type Error = Error;
    fn try_from(data: DragTableData) -> Result<Self, Error> {
        Self::with_interpolation(&data.points, data.interpolation)
    }
}

#[cfg(feature = "serde")]
impl From<DragTable> for DragTableData {
    fn from(table: DragTable) -> Self {
        Self {
            points: table.points().collect(),
            interpolation: table.interpolation,
        }
    }
}

impl DragModel for DragTable {
    fn drag_coefficient(&self, mach: f64) -> Result<f64, Error> {
        let (min, max) = self.mach_range();
        if !(mach.is_finite() && mach >= min && mach <= max) {
            return Err(self.out_of_range(mach));
        }
        interpolate(
            &self.mach,
            &self.drag_coefficient,
            &self.slope,
            self.interpolation,
            mach,
        )
        .ok_or_else(|| self.out_of_range(mach))
    }

    fn mach_range(&self) -> (f64, f64) {
        let min = self.mach.first().copied().unwrap_or(0.0);
        let max = self.mach.last().copied().unwrap_or(0.0);
        (min, max)
    }
}

/// Interpolates tabulated values `y` (with slopes `slope` for the cubic
/// method) at `x`, which must lie within the first and last of the strictly
/// increasing abscissae `xs`. Returns `None` if it does not or the slices
/// do not match.
pub(crate) fn interpolate(
    xs: &[f64],
    y: &[f64],
    slope: &[f64],
    interpolation: Interpolation,
    x: f64,
) -> Option<f64> {
    let (min, max) = (*xs.first()?, *xs.last()?);
    if !(x.is_finite() && x >= min && x <= max) {
        return None;
    }
    // Index of the interval [x_i, x_{i+1}] that contains `x`. The
    // partition point is the first index whose abscissa exceeds `x`; the
    // last point belongs to the last interval.
    let above = xs.partition_point(|&m| m <= x);
    let i = above.saturating_sub(1).min(xs.len().saturating_sub(2));
    let (x0, x1, y0, y1, d0, d1) = (
        *xs.get(i)?,
        *xs.get(i + 1)?,
        *y.get(i)?,
        *y.get(i + 1)?,
        *slope.get(i)?,
        *slope.get(i + 1)?,
    );
    let h = x1 - x0;
    let t = (x - x0) / h;
    Some(match interpolation {
        Interpolation::Linear => (1.0 - t) * y0 + t * y1,
        Interpolation::MonotoneCubic => hermite(t, h, y0, y1, d0, d1),
    })
}

/// Evaluates the cubic Hermite polynomial on one interval.
///
/// With t = (M − M_i)/h in [0, 1], the basis functions are
/// h00 = 2t³ − 3t² + 1, h10 = t³ − 2t² + t, h01 = −2t³ + 3t², h11 = t³ − t²,
/// and p = h00·y0 + h10·h·d0 + h01·y1 + h11·h·d1. This reproduces y0, y1 at
/// the ends and has slopes d0, d1 there.
pub(super) fn hermite(t: f64, h: f64, y0: f64, y1: f64, d0: f64, d1: f64) -> f64 {
    let t2 = t * t;
    let t3 = t2 * t;
    let h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
    let h10 = t3 - 2.0 * t2 + t;
    let h01 = -2.0 * t3 + 3.0 * t2;
    let h11 = t3 - t2;
    h00 * y0 + h10 * h * d0 + h01 * y1 + h11 * h * d1
}

fn validate(points: &[(f64, f64)]) -> Result<(), Error> {
    if points.len() < 2 {
        return Err(Error::InvalidDragTable {
            reason: "a drag table needs at least two points",
            row: 0,
        });
    }
    for (row, &(mach, cd)) in points.iter().enumerate() {
        if !(mach.is_finite() && mach >= 0.0) {
            return Err(Error::InvalidDragTable {
                reason: "Mach number must be finite and not negative",
                row,
            });
        }
        if !(cd.is_finite() && cd >= 0.0) {
            return Err(Error::InvalidDragTable {
                reason: "drag coefficient must be finite and not negative",
                row,
            });
        }
    }
    for (row, pair) in points.windows(2).enumerate() {
        if let [(m0, c0), (m1, c1)] = pair {
            if m1 <= m0 {
                return Err(Error::InvalidDragTable {
                    reason: "Mach numbers must be strictly increasing",
                    row: row + 1,
                });
            }
            // Spacing so small that the slope overflows would make the
            // interpolant produce non-finite values.
            if !((c1 - c0) / (m1 - m0)).is_finite() {
                return Err(Error::InvalidDragTable {
                    reason: "Mach spacing is too small: the slope between rows is not finite",
                    row: row + 1,
                });
            }
        }
    }
    Ok(())
}

/// Computes shape-preserving slopes dC_D/dM at each table point.
///
/// With h_k = x_{k+1} − x_k and secant slopes δ_k = (y_{k+1} − y_k)/h_k:
///
/// - Interior point i: if δ_{i−1} and δ_i are of opposite sign or either is
///   zero, the slope is zero (local extremum or flat). Otherwise it is the
///   weighted harmonic mean
///   d_i = (w1 + w2) / (w1/δ_{i−1} + w2/δ_i), with w1 = 2h_i + h_{i−1} and
///   w2 = h_i + 2h_{i−1}. Dropping one positive term from the denominator
///   gives d_i ≤ δ_i (w1 + w2)/w2 and d_i ≤ δ_{i−1} (w1 + w2)/w1, and both
///   weight ratios are at most 3, so 0 < d_i/δ ≤ 3 for both neighbouring
///   secants. That is Fritsch and Carlson's sufficient condition for a
///   monotone interpolant (F. N. Fritsch and R. E. Carlson, "Monotone
///   Piecewise Cubic Interpolation", SIAM J. Numer. Anal. 17(2), 238–246,
///   1980). The weighted harmonic mean is the slope formula of F. N. Fritsch
///   and J. Butland, "A Method for Constructing Local Monotone Piecewise
///   Cubic Interpolants", SIAM J. Sci. Stat. Comput. 5(2), 300–304, 1984.
/// - End point: the slope of the quadratic through the three end points,
///   d_0 = ((2h_0 + h_1)δ_0 − h_0 δ_1)/(h_0 + h_1), set to zero if its sign
///   differs from δ_0, and limited to 3δ_0 if δ_0 and δ_1 differ in sign
///   and |d_0| > 3|δ_0|. The last point is treated the same way, mirrored.
/// - Two points only: both slopes equal the single secant slope, so the
///   interpolant is the straight line.
pub(crate) fn shape_preserving_slopes(x: &[f64], y: &[f64]) -> Vec<f64> {
    let secants: Vec<(f64, f64)> = x
        .windows(2)
        .zip(y.windows(2))
        .filter_map(|(xs, ys)| match (xs, ys) {
            ([x0, x1], [y0, y1]) => Some((x1 - x0, (y1 - y0) / (x1 - x0))),
            _ => None,
        })
        .collect();

    let mut slopes = Vec::with_capacity(x.len());
    match secants.as_slice() {
        [] => {}
        [(_, delta)] => {
            slopes.push(*delta);
            slopes.push(*delta);
        }
        [(h0, d0), (h1, d1), ..] => {
            slopes.push(end_slope(*h0, *d0, *h1, *d1));
            for pair in secants.windows(2) {
                if let [(h_prev, delta_prev), (h_next, delta_next)] = pair {
                    slopes.push(interior_slope(*h_prev, *delta_prev, *h_next, *delta_next));
                }
            }
            if let [.., (h_a, d_a), (h_b, d_b)] = secants.as_slice() {
                // Mirror: the outermost interval is (h_b, d_b), the next one in
                // is (h_a, d_a).
                slopes.push(end_slope(*h_b, *d_b, *h_a, *d_a));
            }
        }
    }
    slopes
}

/// Weighted harmonic mean slope at an interior point (see
/// [`shape_preserving_slopes`]). `h_prev`, `delta_prev` describe the interval
/// to the left of the point and `h_next`, `delta_next` the one to the right.
pub(super) fn interior_slope(h_prev: f64, delta_prev: f64, h_next: f64, delta_next: f64) -> f64 {
    if delta_prev * delta_next <= 0.0 {
        return 0.0;
    }
    let w1 = 2.0 * h_next + h_prev;
    let w2 = h_next + 2.0 * h_prev;
    (w1 + w2) / (w1 / delta_prev + w2 / delta_next)
}

/// Shape-preserving three-point end slope (see [`shape_preserving_slopes`]).
/// `h_end`, `delta_end` describe the outermost interval; `h_in`, `delta_in`
/// the next interval inward.
pub(super) fn end_slope(h_end: f64, delta_end: f64, h_in: f64, delta_in: f64) -> f64 {
    let d = ((2.0 * h_end + h_in) * delta_end - h_end * delta_in) / (h_end + h_in);
    if d * delta_end <= 0.0 {
        0.0
    } else if delta_end * delta_in < 0.0 && libm::fabs(d) > 3.0 * libm::fabs(delta_end) {
        3.0 * delta_end
    } else {
        d
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_bad_tables() {
        assert!(DragTable::new(&[(0.0, 0.2)]).is_err());
        assert!(DragTable::new(&[(0.0, 0.2), (0.0, 0.3)]).is_err());
        assert!(DragTable::new(&[(1.0, 0.2), (0.5, 0.3)]).is_err());
        assert!(DragTable::new(&[(-0.1, 0.2), (0.5, 0.3)]).is_err());
        assert!(DragTable::new(&[(0.0, f64::NAN), (0.5, 0.3)]).is_err());
        assert!(DragTable::new(&[(0.0, -0.1), (0.5, 0.3)]).is_err());
    }

    #[test]
    fn reproduces_table_points_exactly() {
        let pts = [
            (0.0, 0.2),
            (0.7, 0.21),
            (1.0, 0.38),
            (1.3, 0.41),
            (2.0, 0.33),
        ];
        for interp in [Interpolation::MonotoneCubic, Interpolation::Linear] {
            let t = DragTable::with_interpolation(&pts, interp).unwrap();
            for &(m, c) in &pts {
                assert_eq!(t.drag_coefficient(m).unwrap(), c);
            }
        }
    }

    #[test]
    fn refuses_to_extrapolate() {
        let t = DragTable::new(&[(0.5, 0.2), (2.0, 0.3)]).unwrap();
        assert!(matches!(
            t.drag_coefficient(0.49),
            Err(Error::MachOutOfRange { .. })
        ));
        assert!(matches!(
            t.drag_coefficient(2.01),
            Err(Error::MachOutOfRange { .. })
        ));
        assert!(t.drag_coefficient(f64::NAN).is_err());
    }

    #[test]
    fn two_points_give_a_straight_line() {
        let t = DragTable::new(&[(0.0, 0.2), (2.0, 0.4)]).unwrap();
        assert!((t.drag_coefficient(0.5).unwrap() - 0.25).abs() < 1e-15);
    }

    #[test]
    fn reproduces_linear_data_to_rounding() {
        // For data on a straight line every secant is equal, so every slope
        // equals that secant and the Hermite cubic is the line itself.
        let pts: Vec<(f64, f64)> = (0..10)
            .map(|k| {
                let m = 0.3 * f64::from(k) * f64::from(k) / 9.0 + 0.1 * f64::from(k);
                (m, 0.5 - 0.1 * m)
            })
            .collect();
        let t = DragTable::new(&pts).unwrap();
        for k in 0..=200 {
            let m = 1.2 * f64::from(k) / 200.0;
            let expected = 0.5 - 0.1 * m;
            assert!((t.drag_coefficient(m).unwrap() - expected).abs() < 1e-15);
        }
    }

    #[test]
    fn monotone_data_gives_monotone_curve() {
        // A sharp transonic-style rise: flat, steep, flat. A natural cubic
        // spline overshoots on data like this; the shape-preserving
        // interpolant must not.
        let pts = [
            (0.0, 0.20),
            (0.8, 0.20),
            (0.9, 0.21),
            (1.0, 0.40),
            (1.1, 0.42),
            (1.2, 0.42),
            (2.0, 0.42),
        ];
        let t = DragTable::new(&pts).unwrap();
        let mut prev = t.drag_coefficient(0.0).unwrap();
        for k in 1..=2000 {
            let m = 2.0 * f64::from(k) / 2000.0;
            let c = t.drag_coefficient(m).unwrap();
            assert!(c >= prev - 1e-15, "not monotone at M = {m}");
            assert!((0.20 - 1e-15..=0.42 + 1e-15).contains(&c));
            prev = c;
        }
    }

    #[test]
    fn interpolation_error_decreases_with_table_spacing() {
        // Sample a smooth, strictly increasing function on a uniform grid and
        // measure the worst interpolation error midway between points. On
        // strictly monotone smooth data the method is third order, so halving
        // the spacing must reduce the error by close to 8x.
        fn f(m: f64) -> f64 {
            0.2 + 0.1 * libm::tanh(4.0 * (m - 1.0)) + 0.02 * m
        }
        fn max_error(n: u32) -> f64 {
            let pts: Vec<(f64, f64)> = (0..=n)
                .map(|k| {
                    let m = 2.0 * f64::from(k) / f64::from(n);
                    (m, f(m))
                })
                .collect();
            let t = DragTable::new(&pts).unwrap();
            (0..n)
                .map(|k| {
                    let m = 2.0 * (f64::from(k) + 0.5) / f64::from(n);
                    (t.drag_coefficient(m).unwrap() - f(m)).abs()
                })
                .fold(0.0, f64::max)
        }
        let e1 = max_error(40);
        let e2 = max_error(80);
        let e3 = max_error(160);
        assert!(e1 / e2 > 7.0, "ratio {}", e1 / e2);
        assert!(e2 / e3 > 7.0, "ratio {}", e2 / e3);
    }

    #[test]
    fn second_order_near_a_peak() {
        // Near a local maximum the slope is forced to zero, so the method is
        // second order there. One halving is not reliably 4x at a peak;
        // two halvings (spacing / 4) must reduce the error by about 16x.
        fn f(m: f64) -> f64 {
            0.3 + 0.2 * libm::exp(-8.0 * (m - 1.13) * (m - 1.13))
        }
        fn max_error(n: u32) -> f64 {
            let pts: Vec<(f64, f64)> = (0..=n)
                .map(|k| {
                    let m = 2.0 * f64::from(k) / f64::from(n);
                    (m, f(m))
                })
                .collect();
            let t = DragTable::new(&pts).unwrap();
            (0..=20 * n)
                .map(|k| {
                    let m = 2.0 * f64::from(k) / f64::from(20 * n);
                    (t.drag_coefficient(m).unwrap() - f(m)).abs()
                })
                .fold(0.0, f64::max)
        }
        let ratio = max_error(40) / max_error(160);
        assert!(ratio > 14.0, "ratio {ratio}");
    }

    #[test]
    fn linear_reproduces_last_point_exactly() {
        let t = DragTable::with_interpolation(&[(0.0, 0.84), (1.0, 0.2)], Interpolation::Linear)
            .unwrap();
        assert_eq!(t.drag_coefficient(1.0).unwrap(), 0.2);
        assert_eq!(t.drag_coefficient(0.0).unwrap(), 0.84);
    }

    #[test]
    fn rejects_spacing_that_overflows_the_slope() {
        assert!(DragTable::new(&[(0.0, 0.1), (1e-320, 0.5)]).is_err());
        assert!(DragTable::new(&[(0.0, 0.1), (1e-320, 0.5), (1.0, 0.4)]).is_err());
    }

    #[test]
    fn weights_on_a_non_uniform_grid() {
        // Points (0,0), (1,1), (3,5). By hand: end slope at 0 is
        // ((2·1+2)·1 − 1·2)/3 = 2/3; interior slope w1 = 5, w2 = 4,
        // d1 = 9/(5/1 + 4/2) = 9/7; end slope at 3 is ((2·2+1)·2 − 2·1)/3 = 8/3.
        // Hermite at t = 1/2 on [0,1]: (0 + 1)/2 + (1/8)(2/3 − 9/7) = 71/168.
        // On [1,3], h = 2, t = 1/2: (1 + 5)/2 + (2/8)(9/7 − 8/3) = 223/84.
        let t = DragTable::new(&[(0.0, 0.0), (1.0, 1.0), (3.0, 5.0)]).unwrap();
        assert!((t.drag_coefficient(0.5).unwrap() - 71.0 / 168.0).abs() < 1e-15);
        assert!((t.drag_coefficient(2.0).unwrap() - 223.0 / 84.0).abs() < 1e-14);
    }

    #[test]
    fn end_slope_of_wrong_sign_is_zeroed() {
        // Points (0,1), (1,0.9), (2,0): raw end slope (3·(−0.1) + 0.9)/2 = +0.3
        // has the wrong sign and becomes 0; interior slope 6/(−30 − 10/3)
        // = −0.18. At t = 1/2: (1 + 0.9)/2 + (1/8)(0 − (−0.18)) = 0.9725.
        // Without zeroing it would be 1.01, above the table maximum.
        let t = DragTable::new(&[(0.0, 1.0), (1.0, 0.9), (2.0, 0.0)]).unwrap();
        assert!((t.drag_coefficient(0.5).unwrap() - 0.9725).abs() < 1e-15);
    }

    #[test]
    fn end_slope_is_limited_to_three_times_the_secant() {
        // Points (0,0), (1,1), (1.1,0): δ0 = 1, δ1 = −10, raw end slope
        // (2.1·1 + 10)/1.1 = 11 is limited to 3; interior slope is 0.
        // At t = 1/2: 0.5 + (1/8)(3 − 0) = 0.875.
        let t = DragTable::new(&[(0.0, 0.0), (1.0, 1.0), (1.1, 0.0)]).unwrap();
        assert!((t.drag_coefficient(0.5).unwrap() - 0.875).abs() < 1e-15);
        // Points (0,0), (1,1), (2,0): end slope (3·1 + 1)/2 = 2, not limited.
        // At t = 1/2: 0.5 + (1/8)(2 − 0) = 0.75 on both sides by symmetry.
        let t = DragTable::new(&[(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)]).unwrap();
        assert!((t.drag_coefficient(0.5).unwrap() - 0.75).abs() < 1e-15);
        assert!((t.drag_coefficient(1.5).unwrap() - 0.75).abs() < 1e-15);
    }

    #[test]
    fn constant_drag() {
        let c = ConstantDrag::new(0.205).unwrap();
        assert_eq!(c.drag_coefficient(0.0).unwrap(), 0.205);
        assert_eq!(c.drag_coefficient(3.0).unwrap(), 0.205);
        assert!(c.drag_coefficient(-1.0).is_err());
        assert!(ConstantDrag::new(-0.1).is_err());
    }
}
