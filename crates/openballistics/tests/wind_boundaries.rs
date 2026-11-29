// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

//! A projectile whose horizontal speed is exactly zero on or near a wind
//! discontinuity. The bore is set vertical in horizontal range: a line of
//! sight of 0.7853981633974483 rad with an elevation of 0.7853981633974484
//! rad above it makes the bore's horizontal component cos θ cos A − sin θ sin A
//! exactly zero in `f64` (the two rounded products are equal), so the muzzle
//! velocity has V_x = 0 exactly. The first test depends on that: its error
//! is returned only when V_x is exactly zero on the boundary. Landing on a
//! requested range moves the state along the line of sight by a correction
//! of the order of the event tolerance, which changes x by some 1e-14 m.
//! With no Earth rotation, gravity has no horizontal component and the only
//! horizontal force is drag on the air-relative velocity: with
//! u_x = V_x − W_x, dV_x/dt = −Ĉ |u| u_x (McCoy, *Modern Exterior
//! Ballistics*, (8.1)–(8.6)), so at V_x = 0 a tailwind (W_x > 0) pushes the
//! projectile downrange and a headwind pushes it back. Expected values come
//! from that sign argument and the bounds derived in each test, or from a
//! second description of the same physical problem; never from pasted
//! solver output.

use std::sync::mpsc;
use std::thread;
use std::time::Duration;

use openballistics::Error;
use openballistics::atmosphere::UniformAtmosphere;
use openballistics::drag::ConstantDrag;
use openballistics::trajectory::{
    BallisticCoefficient, MIN_WIND_DISCONTINUITY_SPACING, Projectile, RangeSegmentedWind, Shot,
    TrajectoryPoint, Wind, WindModel, WindRate,
};
use openballistics::units::{
    Acceleration, Angle, ArealDensity, Density, Length, Temperature, Velocity,
};

/// The line of sight, π/4 rounded to `f64` (0.7853981633974483 rad).
const LINE_OF_SIGHT: f64 = core::f64::consts::FRAC_PI_4;

/// The elevation above it: the next `f64` above π/4 (0.7853981633974484
/// rad).
fn elevation() -> f64 {
    f64::from_bits(LINE_OF_SIGHT.to_bits() + 1)
}

fn uniform_air() -> UniformAtmosphere {
    UniformAtmosphere::new(
        Density::from_kilograms_per_cubic_meter(1.225),
        Velocity::from_meters_per_second(340.294),
        Temperature::from_celsius(15.0),
    )
    .unwrap()
}

fn mps(v: f64) -> Velocity {
    Velocity::from_meters_per_second(v)
}

fn downrange(v: f64) -> Wind {
    Wind::new(mps(v), mps(0.0), mps(0.0))
}

fn vertical_shot() -> Shot<ConstantDrag, UniformAtmosphere, Wind> {
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.25)).unwrap();
    Shot::new(
        Projectile::new(ConstantDrag::new(0.3).unwrap(), bc),
        uniform_air(),
        mps(800.0),
    )
    .with_line_of_sight_angle(Angle::from_radians(LINE_OF_SIGHT))
    .with_elevation(Angle::from_radians(elevation()))
}

fn ranges() -> [Length; 2] {
    [Length::from_meters(50.0), Length::from_meters(100.0)]
}

/// Runs `f` on another thread and fails the test if it has not returned
/// within a generous time, so that a regression to an endless loop fails
/// instead of hanging the test run.
fn within_time_limit<T: Send + 'static>(f: impl FnOnce() -> T + Send + 'static) -> T {
    let (sender, receiver) = mpsc::channel();
    thread::spawn(move || {
        let _ = sender.send(f());
    });
    receiver
        .recv_timeout(Duration::from_secs(60))
        .expect("the trajectory did not return within 60 s")
}

/// A wind with one discontinuity, at x = `at` (m): `behind` for x < `at`
/// and `ahead` for x ≥ `at` (downrange components, m/s). Unlike
/// [`RangeSegmentedWind`] it accepts a discontinuity at or arbitrarily
/// close to the muzzle.
#[derive(Debug, Clone, Copy)]
struct Step {
    at: f64,
    behind: f64,
    ahead: f64,
}

impl WindModel for Step {
    fn wind_at(&self, x: Length, _y: Length) -> Result<Wind, Error> {
        Ok(downrange(if x.meters() < self.at {
            self.behind
        } else {
            self.ahead
        }))
    }
    fn wind_rate(
        &self,
        _x: Length,
        _y: Length,
        _vx: Velocity,
        _vy: Velocity,
    ) -> Result<WindRate, Error> {
        Ok(WindRate::default())
    }
    fn next_discontinuity(&self, x: Length) -> Option<Length> {
        (x.meters() < self.at).then(|| Length::from_meters(self.at))
    }
    fn previous_discontinuity(&self, x: Length) -> Option<Length> {
        (x.meters() > self.at).then(|| Length::from_meters(self.at))
    }
}

fn at_muzzle(behind: f64, ahead: f64, ranges: &[Length]) -> Result<Vec<TrajectoryPoint>, Error> {
    let shot = vertical_shot().with_wind(Step {
        at: 0.0,
        behind,
        ahead,
    });
    let ranges = ranges.to_vec();
    within_time_limit(move || shot.trajectory(&ranges))
}

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

fn assert_same_trajectory(a: &[TrajectoryPoint], b: &[TrajectoryPoint]) {
    assert_eq!(a.len(), b.len());
    for (p, q) in a.iter().zip(b) {
        assert!(rel(p.time.seconds(), q.time.seconds()) < 1e-12);
        assert!(rel(p.height.meters(), q.height.meters()) < 1e-12);
        assert!(
            rel(
                p.velocity.meters_per_second(),
                q.velocity.meters_per_second()
            ) < 1e-12
        );
        assert!((p.horizontal_range.meters() - q.horizontal_range.meters()).abs() < 1e-12);
    }
}

#[test]
fn winds_converging_on_the_muzzle_boundary_are_reported() {
    // A tailwind behind x = 0 pushes the projectile downrange (dV_x/dt > 0)
    // and a headwind beyond it pushes it back (dV_x/dt < 0): on either side
    // the motion heads for the boundary, so the projectile would slide
    // along it, a motion the piecewise wind does not define.
    match at_muzzle(5.0, -5.0, &ranges()) {
        Err(Error::WindBoundarySliding {
            horizontal_range_m,
            time_s,
        }) => {
            assert_eq!(horizontal_range_m, 0.0);
            assert_eq!(time_s, 0.0);
        }
        other => panic!("expected WindBoundarySliding, got {other:?}"),
    }
}

#[test]
fn winds_diverging_from_the_muzzle_boundary_keep_the_muzzle_interval() {
    // A headwind behind x = 0 and a tailwind beyond it: each side pushes
    // the projectile away from the boundary, so either is consistent. The
    // solver keeps the interval the wind model assigns to x = 0 (x ≥ 0),
    // in which the projectile moves downrange and never returns to x = 0;
    // the trajectory is then that of a uniform 5 m/s tailwind.
    let table = at_muzzle(-5.0, 5.0, &ranges()).unwrap();
    let uniform = vertical_shot()
        .with_wind(downrange(5.0))
        .trajectory(&ranges())
        .unwrap();
    assert!(table.iter().all(|p| p.horizontal_range.meters() > 0.0));
    assert_same_trajectory(&table, &uniform);
}

#[test]
fn a_tailwind_onto_still_air_at_the_boundary_holds_the_projectile_there() {
    // Behind x = 0 a tailwind pushes the projectile across the boundary;
    // beyond it, in still air, there is no horizontal force at V_x = 0, so
    // it stays at x = 0 with V_x = 0 under the dynamics of x ≥ 0: the
    // trajectory of a shot with no wind.
    // One range only: landing on a range nudges x by about 1e-14 m (see
    // the module documentation), which would move it off the boundary.
    let range = [Length::from_meters(100.0)];
    let table = at_muzzle(5.0, 0.0, &range).unwrap();
    let calm = vertical_shot().trajectory(&range).unwrap();
    assert!(table[0].horizontal_range.meters().abs() < 1e-13);
    assert_same_trajectory(&table, &calm);
}

#[test]
fn a_headwind_onto_still_air_at_the_boundary_holds_the_projectile_there() {
    // Beyond x = 0 a headwind pushes the projectile back across the
    // boundary; behind it, in still air, there is no horizontal force at
    // V_x = 0, so it stays at x = 0 under the still-air dynamics: again the
    // trajectory of a shot with no wind.
    // One range only: landing on a range nudges x by about 1e-14 m (see
    // the module documentation), which would move it off the boundary.
    let range = [Length::from_meters(100.0)];
    let table = at_muzzle(0.0, -5.0, &range).unwrap();
    let calm = vertical_shot().trajectory(&range).unwrap();
    assert!(table[0].horizontal_range.meters().abs() < 1e-13);
    assert_same_trajectory(&table, &calm);
}

// `amplitude_decays`: the amplitude of an oscillation about a boundary
// between winds of ±W (W = 5 m/s here) in the vertical shot. Near the
// boundary b, dV_x/dt = −Ĉ|u|(V_x − W_x) = −a sgn(x − b) − k V_x with
// k = Ĉ|u| and a = kW. With E = V_x²/2 + a|x − b|,
// dE/dt = −k V_x² + (da/dt)|x − b|. Averaged over an oscillation in the
// potential a|x − b| (the virial theorem gives ⟨V_x²/2⟩ = E/3 and
// ⟨a|x − b|⟩ = 2E/3; an oscillation lasts some 0.1 ms against 1/k ≈ 1.5 s),
// d ln E/dt = (2/3)(−k + d ln a/dt). The amplitude A = E/a therefore obeys
// d ln A/dt = −(2/3)k − (1/3) d ln a/dt, and with d ln a/dt = d ln|u|/dt
// = −k − g/|u| for the vertical climb (d|u|/dt = −Ĉ|u|² − g),
// d ln A/dt = −k/3 + g/(3|u|) < 0, since drag Ĉ|u|² (above 400 m/s²) far
// exceeds g here. So A never exceeds its value at the first crossing:
// the distance from rest to the boundary.

#[test]
fn a_boundary_just_ahead_of_a_vertical_muzzle_is_landed_on() {
    // A 5 m/s tailwind up to x = 1 nm and a 5 m/s headwind beyond. From
    // V_x = 0 the tailwind accelerates the projectile toward the boundary
    // at a = Ĉ|u|·5 ≈ 3.3 m/s² (Ĉ = ρπC_D/(8C) ≈ 8.2e-4 /m, |u| ≈ 800 m/s),
    // so it arrives at speed v = √(2a·1e-9 m). Beyond, the headwind
    // decelerates it at about the same rate, so it turns back within about
    // v²/(2a) ≈ 1 nm of the boundary, recrosses at −v, and so on. The
    // exact solution of the piecewise equations is this oscillation about
    // the boundary, of amplitude A ≤ 1 nm (see `amplitude_decays`), so x
    // stays within [0, 2 nm]. A first step that ignored the boundary would
    // carry the projectile some h²a/2 ≈ 16 nm past it with the initial
    // step of 0.1 ms, and twice that before the headwind turned it.
    let boundary = 1e-9;
    let wind = RangeSegmentedWind::new(&[
        (Length::from_meters(0.0), downrange(5.0)),
        (Length::from_meters(boundary), downrange(-5.0)),
    ])
    .unwrap();
    let shot = vertical_shot().with_wind(wind);
    let table = within_time_limit(move || shot.trajectory(&ranges())).unwrap();
    for p in &table {
        let x = p.horizontal_range.meters();
        assert!((x - boundary).abs() <= boundary, "x = {x} m");
    }
}

/// A wind with one discontinuity at x = `boundary`: behind it, a tailwind
/// growing with height as 100 s⁻¹ · y up to 5 m/s at 5 cm (constant above);
/// beyond it, a 5 m/s headwind.
#[derive(Debug, Clone, Copy)]
struct ShearThenHeadwind {
    boundary: f64,
}

const SHEAR: f64 = 100.0;
const SHEAR_TOP: f64 = 0.05;

impl WindModel for ShearThenHeadwind {
    fn wind_at(&self, x: Length, y: Length) -> Result<Wind, Error> {
        Ok(downrange(if x.meters() < self.boundary {
            SHEAR * y.meters().clamp(0.0, SHEAR_TOP)
        } else {
            -5.0
        }))
    }
    fn wind_rate(
        &self,
        x: Length,
        y: Length,
        _vx: Velocity,
        vy: Velocity,
    ) -> Result<WindRate, Error> {
        // dW_x/dt = (∂W_x/∂y) V_y, one-sided in the direction of motion at
        // the ends of the shear layer.
        let (y, vy) = (y.meters(), vy.meters_per_second());
        let in_shear = x.meters() < self.boundary
            && ((y > 0.0 && y < SHEAR_TOP)
                || (y == 0.0 && vy > 0.0)
                || (y == SHEAR_TOP && vy < 0.0));
        Ok(WindRate {
            downrange: Acceleration::from_meters_per_second_squared(if in_shear {
                SHEAR * vy
            } else {
                0.0
            }),
            ..WindRate::default()
        })
    }
    fn next_discontinuity(&self, x: Length) -> Option<Length> {
        (x.meters() < self.boundary).then(|| Length::from_meters(self.boundary))
    }
    fn previous_discontinuity(&self, x: Length) -> Option<Length> {
        (x.meters() > self.boundary).then(|| Length::from_meters(self.boundary))
    }
}

#[test]
fn a_boundary_reached_through_higher_order_motion_is_landed_on() {
    // At the muzzle W_x = 0, so u_x = 0 and both V_x and dV_x/dt are zero:
    // the first-order direction of horizontal motion is undefined. As the
    // projectile climbs the tailwind grows, and d²V_x/dt² = Ĉ|u|·100 s⁻¹·V_y
    // = j ≈ 8.2e-4 · 800 · 100 · 800 ≈ 5.2e4 m/s³ gives x = j t³/6. The
    // boundary at 0.1 nm is reached at t = (6·1e-10/j)^(1/3) ≈ 23 µs, at
    // V_x = j t²/2 ≈ 1.4e-5 m/s. The 5 m/s headwind beyond decelerates it
    // at about 3.3 m/s², so it turns back within V_x²/(2·3.3 m/s²) ≈
    // 0.03 nm; behind, the tailwind (about 2 m/s at the first return, at
    // y ≈ 2 cm, and 5 m/s above 5 cm) decelerates it at Ĉ|u|·W_x ≈ 1.3 to
    // 3.3 m/s², so it turns back within about 0.07 nm, less as the tailwind
    // grows. A deceleration that rises during an excursion pumps the
    // oscillation: entering at speed v against a₁, the projectile stops
    // after v²/(2a₁) and returns at v² a₂/a₁ if the deceleration is a₂ on
    // the way back. While the tailwind grows, a behind the boundary rises
    // monotonically from about 1.3 to 3.3 m/s², so over all excursions the
    // factors multiply to at most 3.3/1.3 ≈ 2.5: V² ≤ 2.5 · (1.4e-5 m/s)²,
    // and the excursions are at most V²/(2 · 3.3 m/s²) ≈ 0.075 nm. As |u|
    // then falls, the drag term −k V_x and the falling |u| together shrink
    // the excursions (see `amplitude_decays`, which applies once the
    // tailwind is 5 m/s above 5 cm). So |x − b| stays below about 0.075 nm
    // at the requested ranges: the exact solution of the
    // piecewise equations oscillates about the boundary from t ≈ 23 µs on.
    // A first step of 0.1 ms that ignored the boundary would put it
    // j h³/6 ≈ 9 nm downrange.
    let boundary = 1e-10;
    let shot = vertical_shot().with_wind(ShearThenHeadwind { boundary });
    let table = within_time_limit(move || shot.trajectory(&ranges())).unwrap();
    for p in &table {
        let x = p.horizontal_range.meters();
        assert!((x - boundary).abs() <= boundary, "x = {x} m");
    }
}

#[test]
fn a_converging_boundary_within_the_landing_tolerance_is_reported() {
    // As in the zero-speed case, but with the discontinuity a hair ahead of
    // the muzzle. From rest a distance d behind it the projectile
    // oscillates about it with excursions of at most d (see
    // `amplitude_decays`). Positions near a discontinuity are resolved to
    // 1e-13 m, so for d ≤ 1e-13 m the projectile is held on the
    // discontinuity at that resolution, the sliding case; following the
    // oscillation would take steps of order √(d/a), without limit as d → 0.
    // The step limit makes a regression fail instead of running for
    // millions of steps.
    // 0.9e-13 m rather than 1e-13 m: at exactly the resolution the result
    // would hinge on the two sides' decelerations differing in the seventh
    // digit.
    for boundary in [1e-300, 1e-15, 1e-14, 0.9e-13] {
        let wind = Step {
            at: boundary,
            behind: 5.0,
            ahead: -5.0,
        };
        let shot = vertical_shot().with_wind(wind).with_max_steps(10_000);
        match within_time_limit(move || shot.trajectory(&ranges())) {
            Err(Error::WindBoundarySliding {
                horizontal_range_m, ..
            }) => assert_eq!(horizontal_range_m, boundary),
            other => panic!("boundary {boundary} m: expected WindBoundarySliding, got {other:?}"),
        }
    }
}

/// A wind with one discontinuity, at x = 0: a downrange component growing
/// with height as `behind` · y for x < 0 and `ahead` · y for x ≥ 0
/// (s⁻¹), up to a height of 5 cm and constant above.
#[derive(Debug, Clone, Copy)]
struct ShearStep {
    behind: f64,
    ahead: f64,
}

impl ShearStep {
    fn rate(&self, x: Length) -> f64 {
        if x.meters() < 0.0 {
            self.behind
        } else {
            self.ahead
        }
    }
}

impl WindModel for ShearStep {
    fn wind_at(&self, x: Length, y: Length) -> Result<Wind, Error> {
        Ok(downrange(self.rate(x) * y.meters().clamp(0.0, SHEAR_TOP)))
    }
    fn wind_rate(
        &self,
        x: Length,
        y: Length,
        _vx: Velocity,
        vy: Velocity,
    ) -> Result<WindRate, Error> {
        let (y, vy) = (y.meters(), vy.meters_per_second());
        let in_shear =
            (y > 0.0 && y < SHEAR_TOP) || (y == 0.0 && vy > 0.0) || (y == SHEAR_TOP && vy < 0.0);
        Ok(WindRate {
            downrange: Acceleration::from_meters_per_second_squared(if in_shear {
                self.rate(x) * vy
            } else {
                0.0
            }),
            ..WindRate::default()
        })
    }
    fn next_discontinuity(&self, x: Length) -> Option<Length> {
        (x.meters() < 0.0).then(|| Length::from_meters(0.0))
    }
    fn previous_discontinuity(&self, x: Length) -> Option<Length> {
        (x.meters() > 0.0).then(|| Length::from_meters(0.0))
    }
}

#[test]
fn higher_order_motion_that_agrees_on_both_sides_enters_that_side() {
    // Headwinds growing with height on both sides of x = 0 (−100 y behind,
    // −50 y ahead). At the muzzle W_x = 0, so V_x = dV_x/dt = 0 with either
    // wind, but d²V_x/dt² = Ĉ|u|·(∂W_x/∂y)·V_y < 0 on both sides: x moves
    // back on either side, so the motion into the interval behind is
    // consistent with its own wind. There V_x relaxes from 0 toward
    // W_x ≤ 0 from above (dV_x/dt = −Ĉ|u|(V_x − W_x)) and never becomes
    // positive, so x stays below 0 and the trajectory is that of the wind
    // −100 y everywhere.
    let shot = vertical_shot().with_wind(ShearStep {
        behind: -100.0,
        ahead: -50.0,
    });
    let table = within_time_limit(move || shot.trajectory(&ranges())).unwrap();
    let everywhere = vertical_shot()
        .with_wind(ShearStep {
            behind: -100.0,
            ahead: -100.0,
        })
        .trajectory(&ranges())
        .unwrap();
    assert!(table.iter().all(|p| p.horizontal_range.meters() < 0.0));
    assert_same_trajectory(&table, &everywhere);
}

#[test]
fn higher_order_motion_toward_each_other_is_reported() {
    // A tailwind growing with height behind x = 0 (+100 y) and a headwind
    // growing with height ahead (−100 y): V_x = dV_x/dt = 0 on both sides at
    // the muzzle, and at third order each side moves x toward the other.
    let shot = vertical_shot().with_wind(ShearStep {
        behind: 100.0,
        ahead: -100.0,
    });
    match within_time_limit(move || shot.trajectory(&ranges())) {
        Err(Error::WindBoundarySliding {
            horizontal_range_m,
            time_s,
        }) => {
            assert_eq!(horizontal_range_m, 0.0);
            assert_eq!(time_s, 0.0);
        }
        other => panic!("expected WindBoundarySliding, got {other:?}"),
    }
}

/// A wind model that breaks the discontinuity contract: its "next"
/// discontinuity after 10 m is 10 m itself.
#[derive(Debug, Clone, Copy)]
struct StuckDiscontinuity;

impl WindModel for StuckDiscontinuity {
    fn wind_at(&self, x: Length, _y: Length) -> Result<Wind, Error> {
        Ok(downrange(if x.meters() < 10.0 { 0.0 } else { -3.0 }))
    }
    fn wind_rate(
        &self,
        _x: Length,
        _y: Length,
        _vx: Velocity,
        _vy: Velocity,
    ) -> Result<WindRate, Error> {
        Ok(WindRate::default())
    }
    fn next_discontinuity(&self, x: Length) -> Option<Length> {
        (x.meters() <= 10.0).then(|| Length::from_meters(10.0))
    }
    fn previous_discontinuity(&self, x: Length) -> Option<Length> {
        (x.meters() > 10.0).then(|| Length::from_meters(10.0))
    }
}

#[test]
fn a_discontinuity_not_beyond_its_argument_is_an_error() {
    // A flat shot reaches x = 10 m, where the model reports 10 m again as
    // the next discontinuity; the solver would change intervals there
    // without moving.
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.25)).unwrap();
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(0.3).unwrap(), bc),
        uniform_air(),
        mps(800.0),
    )
    .with_wind(StuckDiscontinuity)
    .with_max_steps(10_000);
    match within_time_limit(move || shot.trajectory(&[Length::from_meters(100.0)])) {
        Err(Error::InvalidParameter {
            parameter, value, ..
        }) => {
            assert_eq!(parameter, "next wind discontinuity");
            assert_eq!(value, 10.0);
        }
        other => panic!("expected InvalidParameter, got {other:?}"),
    }
}

#[test]
fn closely_spaced_discontinuities_are_followed() {
    // Fifty discontinuities at the closest spacing a range-segmented wind
    // accepts, 1 nm, alternating between 5 m/s tailwind and headwind
    // (tailwind on [0, 1 nm), headwind on [1, 2 nm), ...). From rest at
    // x = 0 the projectile oscillates about x = 1 nm with an amplitude
    // that starts at 1 nm and only decreases (see `amplitude_decays`), so
    // the exact solution never reaches the next discontinuity at 2 nm:
    // 0 ≤ x ≤ 2 nm throughout. Reaching it would let the tailwind beyond
    // carry the projectile away.
    let spacing = MIN_WIND_DISCONTINUITY_SPACING.meters();
    let segments: Vec<(Length, Wind)> = (0..=50)
        .map(|k| {
            let w = if k % 2 == 0 { 5.0 } else { -5.0 };
            (Length::from_meters(f64::from(k) * spacing), downrange(w))
        })
        .collect();
    let shot = vertical_shot().with_wind(RangeSegmentedWind::new(&segments).unwrap());
    let table = within_time_limit(move || shot.trajectory(&ranges())).unwrap();
    for p in &table {
        let x = p.horizontal_range.meters();
        assert!((x - spacing).abs() <= spacing, "x = {x} m");
    }
}

#[test]
fn range_segments_closer_than_the_minimum_spacing_are_refused() {
    let segments = |second: f64| {
        RangeSegmentedWind::new(&[
            (Length::from_meters(0.0), downrange(5.0)),
            (Length::from_meters(second), downrange(-5.0)),
        ])
    };
    assert_eq!(MIN_WIND_DISCONTINUITY_SPACING.meters(), 1e-9);
    assert!(segments(1e-9).is_ok());
    for second in [1e-300, 1e-15, 0.999e-9] {
        match segments(second) {
            Err(Error::InvalidParameter {
                parameter, value, ..
            }) => {
                assert_eq!(parameter, "wind segment start");
                assert_eq!(value, second);
            }
            other => panic!("expected InvalidParameter, got {other:?}"),
        }
    }
}

#[test]
fn the_minimum_spacing_is_checked_far_from_the_muzzle() {
    // At 1e6 m a rounding unit of the range is 1.16e-10 m: one unit apart
    // is refused, a nominal 1e-9 m (rounded to a multiple of the unit) is
    // accepted.
    let segments = |second: f64| {
        RangeSegmentedWind::new(&[
            (Length::from_meters(0.0), downrange(0.0)),
            (Length::from_meters(1e6), downrange(5.0)),
            (Length::from_meters(second), downrange(-5.0)),
        ])
    };
    let one_unit = f64::from_bits(1e6_f64.to_bits() + 1);
    assert!((one_unit - 1e6 - 1.164_153_218_269_348e-10).abs() < 1e-24);
    assert!(matches!(
        segments(one_unit),
        Err(Error::InvalidParameter {
            parameter: "wind segment start",
            ..
        })
    ));
    assert!(segments(1e6 + 1e-9).is_ok());
}
