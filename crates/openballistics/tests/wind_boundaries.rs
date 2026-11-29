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
    BallisticCoefficient, Projectile, RangeSegmentedWind, Shot, TrajectoryPoint, Wind, WindModel,
    WindRate,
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

/// A wind with one discontinuity, at x = 0: `behind` for x < 0 and `ahead`
/// for x ≥ 0 (downrange components, m/s).
#[derive(Debug, Clone, Copy)]
struct StepAtMuzzle {
    behind: f64,
    ahead: f64,
}

impl WindModel for StepAtMuzzle {
    fn wind_at(&self, x: Length, _y: Length) -> Result<Wind, Error> {
        Ok(downrange(if x.meters() < 0.0 {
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
        (x.meters() < 0.0).then(|| Length::from_meters(0.0))
    }
    fn previous_discontinuity(&self, x: Length) -> Option<Length> {
        (x.meters() > 0.0).then(|| Length::from_meters(0.0))
    }
}

fn at_muzzle(behind: f64, ahead: f64, ranges: &[Length]) -> Result<Vec<TrajectoryPoint>, Error> {
    let shot = vertical_shot().with_wind(StepAtMuzzle { behind, ahead });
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

#[test]
fn a_boundary_just_ahead_of_a_vertical_muzzle_is_landed_on() {
    // A 5 m/s tailwind up to x = 1 nm and a 5 m/s headwind beyond. From
    // V_x = 0 the tailwind accelerates the projectile toward the boundary
    // at a = Ĉ|u|·5 ≈ 3.3 m/s² (Ĉ = ρπC_D/(8C) ≈ 8.2e-4 /m, |u| ≈ 800 m/s),
    // so it arrives at speed v = √(2a·1e-9 m). Beyond, the headwind
    // decelerates it at about the same rate, so it turns back within about
    // v²/(2a) ≈ 1 nm of the boundary, recrosses at −v, and so on. The
    // exact solution of the piecewise equations is this oscillation about
    // the boundary between about x = 0 and 2 nm, which a solver that lands
    // on every crossing follows. The excursion grows only as a^(−1/3) (the action
    // ∮V_x dx ∝ a^(1/2)A^(3/2) is an adiabatic invariant while a changes
    // slowly), about 5 % as |u| falls from 800 to about 700 m/s by 141 m
    // of height. A first step that ignored the boundary would carry the
    // projectile some h²a/2 ≈ 16 nm past it with the initial step of
    // 0.1 ms, and twice that before the headwind turned it.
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
        assert!((x - boundary).abs() <= 1.5 * boundary, "x = {x} m");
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
    // grows. The growing tailwind pumps the oscillation a little: with the
    // action ∮V_x dx ∝ V³(1/a₊ + 1/a₋) conserved while the decelerations
    // change slowly, V² grows by at most (1.05/0.6)^(2/3) ≈ 1.45, so the
    // excursions stay within about 0.05 nm at the requested ranges: the
    // exact solution of the piecewise equations oscillates about the
    // boundary from t ≈ 23 µs on. A first step of 0.1 ms that
    // ignored the boundary would put it j h³/6 ≈ 9 nm downrange.
    let boundary = 1e-10;
    let shot = vertical_shot().with_wind(ShearThenHeadwind { boundary });
    let table = within_time_limit(move || shot.trajectory(&ranges())).unwrap();
    for p in &table {
        let x = p.horizontal_range.meters();
        assert!((x - boundary).abs() <= boundary, "x = {x} m");
    }
}
