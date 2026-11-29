// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Wind models.

use alloc::vec::Vec;

use crate::error::Error;
use crate::units::{Acceleration, Angle, Length, Velocity};

/// A wind velocity relative to the ground, in the earth frame of the
/// trajectory (x downrange along the azimuth of fire, horizontal; y up; z to
/// the right). Used as a constant wind, or as one value of a wind profile.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct Wind {
    /// Horizontal component along the azimuth of fire; positive is a
    /// tailwind.
    pub downrange: Velocity,
    /// Vertical component; positive is upward.
    pub vertical: Velocity,
    /// Horizontal component across the line of fire; positive blows from
    /// left to right (toward +z).
    pub crossrange: Velocity,
}

impl Wind {
    /// A wind with the given components (see the field docs for signs).
    #[must_use]
    pub fn new(downrange: Velocity, vertical: Velocity, crossrange: Velocity) -> Self {
        Self {
            downrange,
            vertical,
            crossrange,
        }
    }

    /// A horizontal wind of the given speed blowing *from* the compass
    /// direction `from_direction`, for a shot fired toward the compass
    /// azimuth `shot_azimuth` (both measured clockwise from north).
    ///
    /// With Δ = from_direction − shot_azimuth the components are
    /// downrange −s cos Δ and crossrange −s sin Δ. Derivation: in (north,
    /// east) components the wind vector is −s (cos δ, sin δ); the downrange
    /// unit vector is (cos α, sin α) and the unit vector to the right of the
    /// line of fire is (−sin α, cos α); the dot products give the
    /// components. A wind from behind the shooter (Δ = 180°) is a tailwind;
    /// a wind from the left (Δ = −90°) blows left to right.
    #[must_use]
    pub fn from_compass(speed: Velocity, from_direction: Angle, shot_azimuth: Angle) -> Self {
        let delta = from_direction - shot_azimuth;
        Self {
            downrange: -(speed * delta.cos()),
            vertical: Velocity::from_meters_per_second(0.0),
            crossrange: -(speed * delta.sin()),
        }
    }

    /// A horizontal wind of the given speed blowing *from* a clock position
    /// relative to the shooter facing the target: 12 o'clock is from the
    /// target (a headwind), 3 o'clock from the right, 6 o'clock from behind,
    /// 9 o'clock from the left. Fractional hours are allowed. Equivalent to
    /// [`Wind::from_compass`] with a direction difference of
    /// `hours` × 30°.
    #[must_use]
    pub fn from_clock(speed: Velocity, hours: f64) -> Self {
        Self::from_compass(
            speed,
            Angle::from_degrees(30.0 * hours),
            Angle::from_radians(0.0),
        )
    }
}

/// The rate of change of the wind experienced by a moving projectile,
/// dW⃗/dt = (∂W⃗/∂x) V_x + (∂W⃗/∂y) V_y, by component (see [`Wind`] for the
/// axes and signs).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct WindRate {
    /// Rate of change of the downrange component.
    pub downrange: Acceleration,
    /// Rate of change of the vertical component.
    pub vertical: Acceleration,
    /// Rate of change of the crossrange component.
    pub crossrange: Acceleration,
}

/// A wind that may vary with the projectile's position.
///
/// The wind is a function of the horizontal range x (along the azimuth of
/// fire, from the muzzle) and the height y above the muzzle. It must be
/// continuous in both, except at the horizontal ranges reported by
/// [`WindModel::next_discontinuity`], which the trajectory solver lands on
/// exactly so that no integration step straddles a jump. Between
/// discontinuities the solver evaluates the model only at ranges within the
/// current interval, so the value just before a jump is taken from the
/// interval being left.
///
/// Positions near a discontinuity are resolved to the event tolerance:
/// 1e-13 m, or 1e-13 of the step length when a step covers more than
/// 1 m. Landing on a requested range moves the state along the line of
/// sight by up to that much (so the horizontal range of a projectile
/// resting exactly on a discontinuity, as in a shot vertical in horizontal
/// range with one at the muzzle, can be nudged across it), and a
/// projectile held on a discontinuity by winds that push it back from both
/// sides with excursions no larger than that is reported with
/// [`Error::WindBoundarySliding`]. Discontinuities closer together than a
/// few times that are therefore not resolved, and a projectile that
/// oscillates between such closely spaced discontinuities can be carried
/// across one it would not reach. Keep discontinuities at least
/// [`MIN_WIND_DISCONTINUITY_SPACING`] (1e-9 m) apart, as
/// [`RangeSegmentedWind`] requires.
pub trait WindModel {
    /// The wind at horizontal range `horizontal_range` and height `height`
    /// above the muzzle.
    ///
    /// # Errors
    ///
    /// Returns an error if the model is not defined at that point. Report a
    /// height outside the model's range with [`Error::WindHeightOutOfRange`]:
    /// the adaptive integrator treats it as a signal to retry with a shorter
    /// step, whereas other errors stop the computation.
    fn wind_at(&self, horizontal_range: Length, height: Length) -> Result<Wind, Error>;

    /// The rate of change of the wind along the path of a projectile at the
    /// given point moving with the given horizontal and vertical ground
    /// velocity: (∂W⃗/∂x) V_x + (∂W⃗/∂y) V_y. Used to find where the airspeed
    /// is stationary (for ballistic-coefficient bands), so it must be exact
    /// wherever the wind is differentiable; where the slope changes, use the
    /// one-sided derivative in the direction of motion.
    ///
    /// # Errors
    ///
    /// Returns an error if the model is not defined at that point.
    fn wind_rate(
        &self,
        horizontal_range: Length,
        height: Length,
        horizontal_velocity: Velocity,
        vertical_velocity: Velocity,
    ) -> Result<WindRate, Error>;

    /// The smallest horizontal range strictly greater than
    /// `horizontal_range` at which the wind is discontinuous, if any.
    ///
    /// The result must be strictly greater than the argument: the solver
    /// moves from one interval to the next with it, and a model that
    /// returns the argument itself (or less, or NaN) makes the trajectory
    /// return [`Error::InvalidParameter`] (parameter
    /// `"next wind discontinuity"`).
    fn next_discontinuity(&self, horizontal_range: Length) -> Option<Length>;

    /// The greatest horizontal range strictly less than `horizontal_range`
    /// at which the wind is discontinuous, if any. Used when the
    /// projectile's horizontal range decreases (for example in steep fire
    /// into a headwind). It must describe the same set of discontinuities
    /// as [`WindModel::next_discontinuity`]; the solver relies on that to
    /// land on every boundary in either direction. The result must be
    /// strictly less than the argument; otherwise the trajectory returns
    /// [`Error::InvalidParameter`] (parameter
    /// `"previous wind discontinuity"`).
    fn previous_discontinuity(&self, horizontal_range: Length) -> Option<Length>;
}

impl WindModel for Wind {
    fn wind_at(&self, _horizontal_range: Length, _height: Length) -> Result<Wind, Error> {
        Ok(*self)
    }

    fn wind_rate(
        &self,
        _horizontal_range: Length,
        _height: Length,
        _horizontal_velocity: Velocity,
        _vertical_velocity: Velocity,
    ) -> Result<WindRate, Error> {
        Ok(WindRate::default())
    }

    fn next_discontinuity(&self, _horizontal_range: Length) -> Option<Length> {
        None
    }

    fn previous_discontinuity(&self, _horizontal_range: Length) -> Option<Length> {
        None
    }
}

fn check_wind(wind: &Wind) -> Result<(), Error> {
    for (parameter, v) in [
        ("wind (downrange)", wind.downrange),
        ("wind (vertical)", wind.vertical),
        ("wind (crossrange)", wind.crossrange),
    ] {
        if !v.is_finite() {
            return Err(Error::InvalidParameter {
                parameter,
                value: v.meters_per_second(),
                expected: "a finite speed (m/s)",
            });
        }
    }
    Ok(())
}

/// The smallest spacing of wind discontinuities that the trajectory solver
/// resolves reliably, 1e-9 m: ten thousand times the event tolerance of
/// 1e-13 m (1e-13 of the step length for steps longer than 1 m) to which
/// positions near a discontinuity are found (see [`WindModel`]).
/// [`RangeSegmentedWind::new`] refuses closer segment starts, to within
/// two rounding units of the later start: beyond about 2e6 m those units
/// approach 1e-9 m, so the spacing can no longer be represented or checked
/// to that precision there.
pub const MIN_WIND_DISCONTINUITY_SPACING: Length = Length::from_meters(1e-9);

/// A wind that is constant over successive intervals of horizontal range
/// and changes abruptly from one interval to the next.
///
/// Each segment starts at a horizontal range (measured along the azimuth of
/// fire from the muzzle, not along the line of sight) and applies up to the
/// start of the next; the last applies to every greater range, and the first
/// also to any negative range. The segment starts are landed on exactly by
/// the solver in either direction: the horizontal range may decrease along
/// the path (for example in steep fire into a headwind), and the solver then
/// crosses the boundaries backward.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "WindPointsData", into = "WindPointsData")
)]
pub struct RangeSegmentedWind {
    /// (start, wind), first start zero, strictly increasing.
    segments: Vec<(Length, Wind)>,
}

impl RangeSegmentedWind {
    /// Wind segments as `(start, wind)` pairs. The first start must be zero
    /// and the starts must be finite and increasing by at least
    /// [`MIN_WIND_DISCONTINUITY_SPACING`] (see [`WindModel`] for why), to
    /// within two rounding units of the later start (see
    /// [`MIN_WIND_DISCONTINUITY_SPACING`] for ranges beyond about 2e6 m).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the list is empty, the first
    /// start is not zero, the starts are not finite or not increasing by at
    /// least [`MIN_WIND_DISCONTINUITY_SPACING`], or a wind component is not
    /// finite.
    pub fn new(segments: &[(Length, Wind)]) -> Result<Self, Error> {
        let Some(&(first, _)) = segments.first() else {
            return Err(Error::InvalidParameter {
                parameter: "wind segments",
                value: 0.0,
                expected: "at least one segment",
            });
        };
        if first.meters() != 0.0 {
            return Err(Error::InvalidParameter {
                parameter: "first wind segment start",
                value: first.meters(),
                expected: "zero, so that every range is covered (m)",
            });
        }
        check_points(segments, "wind segment start")?;
        for pair in segments.windows(2) {
            if let [(a, _), (b, _)] = pair {
                // Allowing for the rounding of the starts themselves
                // (k · 1e-9 m is not exactly representable): the
                // difference of two rounded starts is off by at most half
                // a unit of each, no more than one unit of b, and
                // 2 ε |b| is one to two units.
                let rounding = Length::from_meters(2.0 * f64::EPSILON * b.meters().abs());
                if *b - *a < MIN_WIND_DISCONTINUITY_SPACING - rounding {
                    return Err(Error::InvalidParameter {
                        parameter: "wind segment start",
                        value: b.meters(),
                        expected: "at least 1e-9 m beyond the previous start (m)",
                    });
                }
            }
        }
        Ok(Self {
            segments: segments.to_vec(),
        })
    }

    /// The segments, as `(start, wind)` pairs.
    pub fn segments(&self) -> &[(Length, Wind)] {
        &self.segments
    }
}

fn check_points(points: &[(Length, Wind)], parameter: &'static str) -> Result<(), Error> {
    for (at, w) in points {
        if !at.is_finite() {
            return Err(Error::InvalidParameter {
                parameter,
                value: at.meters(),
                expected: "a finite length (m)",
            });
        }
        check_wind(w)?;
    }
    for pair in points.windows(2) {
        if let [(a, _), (b, _)] = pair {
            if b <= a {
                return Err(Error::InvalidParameter {
                    parameter,
                    value: b.meters(),
                    expected: "values in strictly increasing order (m)",
                });
            }
        }
    }
    Ok(())
}

impl WindModel for RangeSegmentedWind {
    fn wind_at(&self, horizontal_range: Length, _height: Length) -> Result<Wind, Error> {
        let i = self
            .segments
            .partition_point(|(start, _)| *start <= horizontal_range)
            .saturating_sub(1);
        self.segments
            .get(i)
            .map(|(_, w)| *w)
            .ok_or(Error::InvalidParameter {
                parameter: "wind segment",
                value: horizontal_range.meters(),
                expected: "a range covered by a segment (m)",
            })
    }

    fn wind_rate(
        &self,
        _horizontal_range: Length,
        _height: Length,
        _horizontal_velocity: Velocity,
        _vertical_velocity: Velocity,
    ) -> Result<WindRate, Error> {
        // Constant within each segment; the jumps are landed on.
        Ok(WindRate::default())
    }

    fn next_discontinuity(&self, horizontal_range: Length) -> Option<Length> {
        self.segments
            .iter()
            .skip(1)
            .map(|(start, _)| *start)
            .find(|start| *start > horizontal_range)
    }

    fn previous_discontinuity(&self, horizontal_range: Length) -> Option<Length> {
        self.segments
            .iter()
            .skip(1)
            .map(|(start, _)| *start)
            .rev()
            .find(|start| *start < horizontal_range)
    }
}

/// A wind that varies with height above the muzzle, linearly between given
/// heights.
///
/// Between consecutive points (h_i, W⃗_i) and (h_{i+1}, W⃗_{i+1}) the wind is
/// W⃗_i + (W⃗_{i+1} − W⃗_i) (y − h_i) / (h_{i+1} − h_i). It is continuous; its
/// slope changes at the given heights. Outside the lowest and highest
/// heights the profile is not defined and the trajectory fails with
/// [`Error::WindHeightOutOfRange`]: it is never extrapolated. The height is
/// measured from the muzzle, so the profile must include zero.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "WindPointsData", into = "WindPointsData")
)]
pub struct HeightProfileWind {
    /// (height, wind), at least two, strictly increasing heights.
    points: Vec<(Length, Wind)>,
}

impl HeightProfileWind {
    /// A profile through `(height above the muzzle, wind)` points. At least
    /// two points are needed and the heights must be finite and strictly
    /// increasing.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if there are fewer than two
    /// points, the heights are not finite and strictly increasing, or a wind
    /// component is not finite.
    pub fn new(points: &[(Length, Wind)]) -> Result<Self, Error> {
        if points.len() < 2 {
            return Err(Error::InvalidParameter {
                parameter: "wind profile points",
                value: points.len() as f64,
                expected: "at least two points",
            });
        }
        check_points(points, "wind profile height")?;
        Ok(Self {
            points: points.to_vec(),
        })
    }

    /// The points, as `(height, wind)` pairs.
    pub fn points(&self) -> &[(Length, Wind)] {
        &self.points
    }

    /// The interval containing `height`: the lower and upper points. A
    /// height equal to an interior point belongs to the interval above it,
    /// or to the one below it if `downward`.
    fn interval(&self, height: Length, downward: bool) -> Result<[(Length, Wind); 2], Error> {
        let out_of_range = || {
            let min = self.points.first().map_or(f64::NAN, |p| p.0.meters());
            let max = self.points.last().map_or(f64::NAN, |p| p.0.meters());
            Error::WindHeightOutOfRange {
                height_m: height.meters(),
                min_m: min,
                max_m: max,
            }
        };
        let (Some(first), Some(last)) = (self.points.first(), self.points.last()) else {
            return Err(out_of_range());
        };
        if !(height >= first.0 && height <= last.0) {
            return Err(out_of_range());
        }
        let n = self.points.len();
        let i = self
            .points
            .partition_point(|(h, _)| *h <= height)
            .saturating_sub(1)
            .min(n.saturating_sub(2));
        let at_knot = self.points.get(i).is_some_and(|p| p.0 >= height);
        let i = if downward && at_knot {
            i.saturating_sub(1)
        } else {
            i
        };
        match (self.points.get(i), self.points.get(i + 1)) {
            (Some(a), Some(b)) => Ok([*a, *b]),
            _ => Err(out_of_range()),
        }
    }
}

impl WindModel for HeightProfileWind {
    fn wind_at(&self, _horizontal_range: Length, height: Length) -> Result<Wind, Error> {
        let [(h0, w0), (h1, w1)] = self.interval(height, false)?;
        let f = (height - h0) / (h1 - h0);
        Ok(Wind {
            downrange: w0.downrange + (w1.downrange - w0.downrange) * f,
            vertical: w0.vertical + (w1.vertical - w0.vertical) * f,
            crossrange: w0.crossrange + (w1.crossrange - w0.crossrange) * f,
        })
    }

    fn wind_rate(
        &self,
        _horizontal_range: Length,
        height: Length,
        _horizontal_velocity: Velocity,
        vertical_velocity: Velocity,
    ) -> Result<WindRate, Error> {
        // dW/dt = (dW/dy) V_y with the slope of the current interval; at an
        // interior point, the interval in the direction of vertical motion.
        let vy = vertical_velocity.meters_per_second();
        let [(h0, w0), (h1, w1)] = self.interval(height, vy < 0.0)?;
        let dy = (h1 - h0).meters();
        let rate = |a: Velocity, b: Velocity| {
            Acceleration::from_meters_per_second_squared((b - a).meters_per_second() / dy * vy)
        };
        Ok(WindRate {
            downrange: rate(w0.downrange, w1.downrange),
            vertical: rate(w0.vertical, w1.vertical),
            crossrange: rate(w0.crossrange, w1.crossrange),
        })
    }

    fn next_discontinuity(&self, _horizontal_range: Length) -> Option<Length> {
        None
    }

    fn previous_discontinuity(&self, _horizontal_range: Length) -> Option<Length> {
        None
    }
}

/// Serialized form of the wind profiles; validated on deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct WindPointsData {
    points: Vec<(Length, Wind)>,
}

#[cfg(feature = "serde")]
impl TryFrom<WindPointsData> for RangeSegmentedWind {
    type Error = Error;
    fn try_from(data: WindPointsData) -> Result<Self, Error> {
        Self::new(&data.points)
    }
}

#[cfg(feature = "serde")]
impl From<RangeSegmentedWind> for WindPointsData {
    fn from(value: RangeSegmentedWind) -> Self {
        Self {
            points: value.segments,
        }
    }
}

#[cfg(feature = "serde")]
impl TryFrom<WindPointsData> for HeightProfileWind {
    type Error = Error;
    fn try_from(data: WindPointsData) -> Result<Self, Error> {
        Self::new(&data.points)
    }
}

#[cfg(feature = "serde")]
impl From<HeightProfileWind> for WindPointsData {
    fn from(value: HeightProfileWind) -> Self {
        Self {
            points: value.points,
        }
    }
}
