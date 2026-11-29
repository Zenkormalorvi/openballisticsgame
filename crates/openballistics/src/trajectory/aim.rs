// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Zeroing, zero ranges and moving-target lead.

use alloc::vec::Vec;

use super::{Shot, TrajectoryPoint, WindModel, check_positive};
use crate::atmosphere::Atmosphere;
use crate::drag::DragModel;
use crate::error::Error;
use crate::units::{Angle, Length, Time, Velocity};

/// Absolute part of the miss distance at which zeroing, zero-range and lead
/// iterations stop, in metres.
const MISS_TOLERANCE_M: f64 = 1e-9;
/// Relative part of the stopping miss distance, per metre of distance: the
/// iterations stop when the miss is at most
/// max(1e-9 m, 1e-9 × distance), i.e. about 1e-9 rad seen from the muzzle
/// (10⁴ times inside 0.01 mrad), which is at or above the resolution of the
/// default integrator, so convergence is not blocked by integration noise.
const MISS_TOLERANCE_PER_METER: f64 = 1e-9;

/// Stopping miss distance for an aim point at `distance_m` metres.
fn miss_tolerance(distance_m: f64) -> f64 {
    libm::fmax(
        MISS_TOLERANCE_M,
        MISS_TOLERANCE_PER_METER * libm::fabs(distance_m),
    )
}
/// Change of bore angle below which the zeroing iteration has converged, in
/// radians.
const ANGLE_TOLERANCE_RAD: f64 = 1e-12;
/// Step of the central differences for the zeroing Jacobian, in radians.
const JACOBIAN_STEP_RAD: f64 = 1e-7;
/// Number of step halvings tried in one zeroing iteration.
const BACKTRACK_LIMIT: usize = 30;
/// Iteration limit of the zeroing and lead iterations.
const MAX_ITERATIONS: usize = 50;
/// Number of intervals of the grid on which zero ranges are bracketed.
const ZERO_RANGE_GRID: u32 = 1000;

/// The desired point of impact relative to the line of sight at the zero
/// distance, in the target plane (normal to the line of sight).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct ZeroOffset {
    /// Height above the line of sight (positive upward).
    pub height: Length,
    /// Horizontal offset (positive to the right).
    pub windage: Length,
}

impl ZeroOffset {
    /// An offset of `height` above and `windage` to the right of the line
    /// of sight. [`ZeroOffset::default`] is the point on the line of sight.
    #[must_use]
    pub fn new(height: Length, windage: Length) -> Self {
        Self { height, windage }
    }
}

/// The bore angles found by [`Shot::zero`], relative to the line of sight in
/// the rifle's frame; use them with [`Shot::with_elevation`] and
/// [`Shot::with_windage`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct ZeroSolution {
    /// Elevation of the bore.
    pub elevation: Angle,
    /// Windage angle of the bore.
    pub windage: Angle,
}

/// The lead on a moving target found by [`Shot::lead`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Lead {
    /// The windage angle of the bore that hits the moving target.
    pub windage: Angle,
    /// The lead angle: the windage angle that hits the moving target minus
    /// the one that hits the same target at rest. Positive to the right.
    pub angle: Angle,
    /// The linear lead: the distance the target moves during the time of
    /// flight (positive to the right).
    pub distance: Length,
    /// The time of flight to the target distance.
    pub time_of_flight: Time,
}

impl<D: DragModel, A: Atmosphere, W: WindModel> Shot<D, A, W> {
    /// Finds the bore elevation and windage angles (relative to the line of
    /// sight) that put the projectile at `offset` from the line of sight at
    /// the distance `distance` along it, in the shot's own conditions
    /// (atmosphere, wind, line-of-sight angle, cant and sight geometry). The
    /// shot's own elevation and windage are ignored.
    ///
    /// Method: Newton iteration on the two miss components (height and
    /// windage at `distance`), with a Jacobian from central differences of
    /// 1e-7 rad, each evaluation a full trajectory with the shot's
    /// integrator. Each Newton step is halved (up to 30 times) until the
    /// miss decreases and the trajectory can be computed, so an overshoot
    /// into angles where the trajectory fails is retried with a shorter
    /// step. It stops when both miss components are within
    /// max(1e-9 m, 1e-9 × distance) (about 1e-9 rad, far inside 0.01 mrad)
    /// and the next change of angle is within 1e-12 rad, or, once the miss is
    /// within that bound, when no step reduces it further (the integration's own
    /// resolution has been reached). At most 50 iterations. The miss is
    /// computed with the shot's integrator, so the converged angles carry
    /// only its error; the difference step affects only the rate of
    /// convergence.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if `distance` is not finite and
    /// positive or the offset is not finite, [`Error::ZeroNotConverged`] if
    /// the iteration does not converge, and any error of
    /// [`Shot::trajectory`] (for example if the distance cannot be reached
    /// from the starting angles, or no shortened step can be computed).
    pub fn zero(&self, distance: Length, offset: ZeroOffset) -> Result<ZeroSolution, Error> {
        let r = distance.meters();
        check_positive("zero distance", r, "a finite, positive distance (m)")?;
        let (dh, dw) = (offset.height.meters(), offset.windage.meters());
        check_finite("zero offset", dh)?;
        check_finite("zero offset", dw)?;
        let miss = |tv: f64, th: f64| -> Result<[f64; 2], Error> {
            let p = self.point_at(distance, tv, th)?;
            Ok([
                p.height_above_line_of_sight.meters() - dh,
                p.windage.meters() - dw,
            ])
        };

        // Starting point: aim at the offset point as seen from the muzzle,
        // plus the vacuum drop normal to the line of sight, g R cos A /
        // (2 V0²), expressed in the rifle frame (rotated by the cant).
        let (sight_up, sight_right) = self.sight_in_line_of_sight_frame();
        let v0 = self.muzzle_velocity.meters_per_second();
        let g = self.gravity.meters_per_second_squared();
        let aim_up = libm::atan((dh + sight_up) / r)
            + 0.5 * g * r * self.line_of_sight_angle.cos() / (v0 * v0);
        let aim_right = libm::atan((dw + sight_right) / r);
        let (sk, ck) = (self.cant.sin(), self.cant.cos());
        let mut theta = [aim_up * ck + aim_right * sk, -aim_up * sk + aim_right * ck];

        let within = |th: &[f64; 2]| {
            libm::fabs(th[0]) < core::f64::consts::FRAC_PI_2
                && libm::fabs(th[1]) < core::f64::consts::FRAC_PI_2
        };
        let norm_of = |f: &[f64; 2]| libm::fmax(libm::fabs(f[0]), libm::fabs(f[1]));
        let mut f = miss(theta[0], theta[1])?;
        let mut norm = norm_of(&f);
        for _ in 0..MAX_ITERATIONS {
            if !norm.is_finite() {
                break;
            }
            let d = JACOBIAN_STEP_RAD;
            let fv_plus = miss(theta[0] + d, theta[1])?;
            let fv_minus = miss(theta[0] - d, theta[1])?;
            let fh_plus = miss(theta[0], theta[1] + d)?;
            let fh_minus = miss(theta[0], theta[1] - d)?;
            // J = [[∂h/∂θv, ∂h/∂θh], [∂w/∂θv, ∂w/∂θh]].
            let j00 = (fv_plus[0] - fv_minus[0]) / (2.0 * d);
            let j10 = (fv_plus[1] - fv_minus[1]) / (2.0 * d);
            let j01 = (fh_plus[0] - fh_minus[0]) / (2.0 * d);
            let j11 = (fh_plus[1] - fh_minus[1]) / (2.0 * d);
            let det = j00 * j11 - j01 * j10;
            if !(det.is_finite() && det != 0.0) {
                break;
            }
            // Newton step Δθ = −J⁻¹ F.
            let step = [
                -(j11 * f[0] - j01 * f[1]) / det,
                -(-j10 * f[0] + j00 * f[1]) / det,
            ];
            let change = libm::fmax(libm::fabs(step[0]), libm::fabs(step[1]));
            if norm <= miss_tolerance(r) && change <= ANGLE_TOLERANCE_RAD {
                return Ok(solution(theta));
            }
            // Backtracking: halve the step until the miss decreases and the
            // trajectory can be computed.
            let mut accepted = None;
            let mut last_error = None;
            let mut lambda = 1.0;
            for _ in 0..BACKTRACK_LIMIT {
                let trial = [theta[0] + lambda * step[0], theta[1] + lambda * step[1]];
                if within(&trial) {
                    match miss(trial[0], trial[1]) {
                        Ok(ft) if norm_of(&ft) < norm => {
                            accepted = Some((trial, ft));
                            break;
                        }
                        Ok(_) => {}
                        Err(e) => last_error = Some(e),
                    }
                }
                lambda *= 0.5;
            }
            let Some((trial, ft)) = accepted else {
                // No step reduces the miss: converged if it is within the
                // tolerance (the integration's own resolution is reached).
                if norm <= miss_tolerance(r) {
                    return Ok(solution(theta));
                }
                return Err(last_error.unwrap_or(Error::ZeroNotConverged { residual_m: norm }));
            };
            theta = trial;
            f = ft;
            norm = norm_of(&f);
        }
        if norm <= miss_tolerance(r) {
            return Ok(solution(theta));
        }
        Err(Error::ZeroNotConverged { residual_m: norm })
    }

    /// Finds the distances along the line of sight in (0, `max_range`] at
    /// which the path crosses the line `height_offset` above the line of
    /// sight, with the shot's own bore angles: typically the near and far
    /// zero for a height offset of zero. Sorted, nearest first; empty if
    /// there is none.
    ///
    /// Method: the height is computed on a grid of 1000 equal intervals of
    /// `max_range` in one trajectory, each sign change of the height
    /// difference is bracketed, and each bracket is refined by the Illinois
    /// method on the range (one trajectory per evaluation) until the height
    /// difference is within 1e-9 m. Two crossings closer together than
    /// `max_range`/1000 can be missed.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if `max_range` is not finite and
    /// positive or the offset is not finite, [`Error::ZeroNotConverged`] if a
    /// refinement does not converge, and any error of [`Shot::trajectory`]
    /// (for example if `max_range` cannot be reached).
    pub fn zero_ranges(
        &self,
        max_range: Length,
        height_offset: Length,
    ) -> Result<Vec<Length>, Error> {
        let r_max = max_range.meters();
        check_positive("maximum range", r_max, "a finite, positive distance (m)")?;
        let dh = height_offset.meters();
        check_finite("height offset", dh)?;
        let n = ZERO_RANGE_GRID;
        let grid: Vec<Length> = (0..=n)
            .map(|k| Length::from_meters(r_max * f64::from(k) / f64::from(n)))
            .collect();
        let table = self.trajectory(&grid)?;
        let f: Vec<(f64, f64)> = table
            .iter()
            .map(|p| (p.range.meters(), p.height_above_line_of_sight.meters() - dh))
            .collect();
        let mut zeros = Vec::new();
        for pair in f.windows(2) {
            let [(ra, fa), (rb, fb)] = pair else {
                continue;
            };
            if *fb == 0.0 {
                zeros.push(Length::from_meters(*rb));
            } else if *fa != 0.0 && (*fa < 0.0) != (*fb < 0.0) {
                zeros.push(Length::from_meters(
                    self.refine_zero(*ra, *fa, *rb, *fb, dh)?,
                ));
            }
        }
        Ok(zeros)
    }

    /// Illinois iteration on the range for h(ρ) − Δh = 0 in the bracket
    /// [a, b] where the difference changes sign.
    fn refine_zero(&self, a0: f64, fa0: f64, b0: f64, fb0: f64, dh: f64) -> Result<f64, Error> {
        let eval = |rho: f64| -> Result<f64, Error> {
            let p = self.point_at(
                Length::from_meters(rho),
                self.elevation.radians(),
                self.windage.radians(),
            )?;
            Ok(p.height_above_line_of_sight.meters() - dh)
        };
        let (mut a, mut fa, mut b, mut fb) = (a0, fa0, b0, fb0);
        let mut side = 0_i8;
        let mut best = libm::fmin(libm::fabs(fa), libm::fabs(fb));
        for _ in 0..200 {
            let c = ((a * fb - b * fa) / (fb - fa)).clamp(a, b);
            let fc = eval(c)?;
            if !fc.is_finite() {
                break;
            }
            best = libm::fmin(best, libm::fabs(fc));
            if libm::fabs(fc) <= MISS_TOLERANCE_M
                || libm::fabs(b - a) <= 4.0 * f64::EPSILON * libm::fabs(b)
            {
                return Ok(c);
            }
            if (fc < 0.0) == (fa < 0.0) {
                a = c;
                fa = fc;
                if side == -1 {
                    fb *= 0.5;
                }
                side = -1;
            } else {
                b = c;
                fb = fc;
                if side == 1 {
                    fa *= 0.5;
                }
                side = 1;
            }
        }
        Err(Error::ZeroNotConverged { residual_m: best })
    }

    /// Finds the lead on a target crossing the line of sight at
    /// `target_velocity` (horizontal, normal to the line of sight; positive
    /// to the right) at the distance `distance` along the line of sight,
    /// with the shot's elevation held fixed.
    ///
    /// The windage angle θh is found such that the projectile reaches the
    /// target plane (range `distance`) with windage v_t t_f, where t_f is its
    /// own time of flight there; the lead angle is θh minus the windage
    /// angle that hits the target at rest (windage zero). Method: secant
    /// iteration on θh until the miss is within max(1e-9 m, 1e-9 × distance), at most 50
    /// iterations, each evaluation a full trajectory. The rifle must not be
    /// canted. Target motion along the line of sight is not modelled.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if `distance` is not finite and
    /// positive, `target_velocity` is not finite or the shot has a non-zero
    /// cant, [`Error::LeadNotConverged`] if an iteration does not converge,
    /// and any error of [`Shot::trajectory`].
    pub fn lead(&self, distance: Length, target_velocity: Velocity) -> Result<Lead, Error> {
        let r = distance.meters();
        check_positive("target distance", r, "a finite, positive distance (m)")?;
        let vt = target_velocity.meters_per_second();
        check_finite("target velocity", vt)?;
        if self.cant.radians() != 0.0 {
            return Err(Error::InvalidParameter {
                parameter: "cant",
                value: self.cant.radians(),
                expected: "zero: lead is computed for a level rifle (rad)",
            });
        }
        let tv = self.elevation.radians();
        // Miss and time of flight for a windage angle, against a target
        // moving at `speed`.
        let miss = |th: f64, speed: f64| -> Result<(f64, f64), Error> {
            let p = self.point_at(distance, tv, th)?;
            let t = p.time.seconds();
            Ok((p.windage.meters() - speed * t, t))
        };
        let start = self.windage.radians();
        let at_rest = secant(start, miss_tolerance(r), |th| miss(th, 0.0))?;
        let (moving, t_f) = {
            let th = secant(at_rest, miss_tolerance(r), |th| miss(th, vt))?;
            (th, miss(th, vt)?.1)
        };
        Ok(Lead {
            windage: Angle::from_radians(moving),
            angle: Angle::from_radians(moving - at_rest),
            distance: Length::from_meters(vt * t_f),
            time_of_flight: Time::from_seconds(t_f),
        })
    }

    /// The single trajectory point at `range` with the given bore angles.
    fn point_at(
        &self,
        range: Length,
        elevation: f64,
        windage: f64,
    ) -> Result<TrajectoryPoint, Error> {
        self.trajectory_with(
            &[range],
            Angle::from_radians(elevation),
            Angle::from_radians(windage),
        )?
        .first()
        .copied()
        .ok_or(Error::InvalidParameter {
            parameter: "range",
            value: range.meters(),
            expected: "a reachable distance (m)",
        })
    }

    /// The sight position in the line-of-sight frame: (S·u, S·r) =
    /// (H cos κ − L sin κ, H sin κ + L cos κ).
    fn sight_in_line_of_sight_frame(&self) -> (f64, f64) {
        let (sk, ck) = (self.cant.sin(), self.cant.cos());
        let h = self.sight_height.meters();
        let l = self.lateral_sight_offset.meters();
        (h * ck - l * sk, h * sk + l * ck)
    }
}

/// Secant iteration for f(θ) = 0 from θ0 and θ0 + 1e-4 rad, until the miss
/// is within `tolerance` metres.
fn secant(
    start: f64,
    tolerance: f64,
    f: impl Fn(f64) -> Result<(f64, f64), Error>,
) -> Result<f64, Error> {
    let (mut a, mut fa) = (start, f(start)?.0);
    if libm::fabs(fa) <= tolerance {
        return Ok(a);
    }
    let mut b = start + 1e-4;
    let mut fb = f(b)?.0;
    let mut best = libm::fmin(libm::fabs(fa), libm::fabs(fb));
    for _ in 0..MAX_ITERATIONS {
        if libm::fabs(fb) <= tolerance {
            return Ok(b);
        }
        if !(fb.is_finite() && fa.is_finite()) || fb - fa == 0.0 {
            break;
        }
        let c = b - fb * (b - a) / (fb - fa);
        if libm::fabs(c) >= core::f64::consts::FRAC_PI_2 || c.is_nan() {
            break;
        }
        a = b;
        fa = fb;
        b = c;
        fb = f(b)?.0;
        best = libm::fmin(best, libm::fabs(fb));
    }
    Err(Error::LeadNotConverged { residual_m: best })
}

fn solution(theta: [f64; 2]) -> ZeroSolution {
    ZeroSolution {
        elevation: Angle::from_radians(theta[0]),
        windage: Angle::from_radians(theta[1]),
    }
}

fn check_finite(parameter: &'static str, value: f64) -> Result<(), Error> {
    if value.is_finite() {
        Ok(())
    } else {
        Err(Error::InvalidParameter {
            parameter,
            value,
            expected: "a finite value",
        })
    }
}
