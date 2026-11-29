// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

//! Edge cases of shot geometry and wind: trial steps that leave a model's
//! domain, paths whose horizontal range decreases, wind gradients that
//! decide the sign of the airspeed rate, equivalent descriptions of the same
//! physical shot, and the point where the range along the line of sight
//! stops increasing. Expected values come from closed forms derived in the
//! comments, or from a second description of the same physical problem;
//! never from pasted solver output.

use openballistics::Error;
use openballistics::atmosphere::{ArmyStandardMetro, UniformAtmosphere};
use openballistics::drag::{ConstantDrag, DragTable, Interpolation};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, HeightProfileWind, Integrator, Projectile,
    RangeSegmentedWind, Shot, Wind, WindModel, WindRate, ZeroOffset,
};
use openballistics::units::{
    Acceleration, Angle, AngularVelocity, ArealDensity, Density, Length, Temperature, Velocity,
};

fn vacuum() -> UniformAtmosphere {
    UniformAtmosphere::new(
        Density::from_kilograms_per_cubic_meter(0.0),
        Velocity::from_meters_per_second(340.0),
        Temperature::from_celsius(15.0),
    )
    .unwrap()
}

fn uniform_air() -> UniformAtmosphere {
    UniformAtmosphere::new(
        Density::from_kilograms_per_cubic_meter(1.225),
        Velocity::from_meters_per_second(340.294),
        Temperature::from_celsius(15.0),
    )
    .unwrap()
}

fn bc(lb_per_in2: f64) -> BallisticCoefficient {
    BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(lb_per_in2)).unwrap()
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

fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

fn mps(v: f64) -> Velocity {
    Velocity::from_meters_per_second(v)
}

fn m(v: f64) -> Length {
    Length::from_meters(v)
}

fn wind(x: f64, y: f64, z: f64) -> Wind {
    Wind::new(mps(x), mps(y), mps(z))
}

fn ranges(step: f64, n: u32) -> Vec<Length> {
    (1..=n).map(|i| m(step * f64::from(i))).collect()
}

/// Made-up smooth drag curve (no physical claim), sampled every 0.05 in
/// Mach from `from` to `to`.
fn rifle_like_points(from: u32, to: u32) -> Vec<(f64, f64)> {
    (from..=to)
        .map(|k| {
            let m = 0.05 * f64::from(k);
            let cd = 0.12 + 0.18 / (1.0 + (-(m - 1.0) * 12.0).exp()) - 0.025 * (m - 1.0).max(0.0);
            (m, cd)
        })
        .collect()
}

fn drag_factor(cd: f64, c_lb: f64) -> f64 {
    // k = ρ π C_D / (8 C), McCoy (6.5), uniform air ρ = 1.225 kg/m³.
    let c = ArealDensity::from_pounds_per_square_inch(c_lb).kilograms_per_square_meter();
    1.225 * std::f64::consts::PI * cd / (8.0 * c)
}

/// Closed form for straight-line flight with drag and no gravity in a
/// constant wind W: the air-relative velocity u = V − W obeys
/// du/dt = −k |u| u, so it keeps its direction ê and its magnitude is
/// U / (1 + k U τ); the air-relative path length is s = ln(1 + k U τ)/k.
/// Ground position P(τ) = P0 + ê s + W τ, ground velocity ê U/(1 + k U τ) + W.
#[derive(Clone, Copy)]
struct Phase {
    p: [f64; 3],
    v: [f64; 3],
    w: [f64; 3],
    k: f64,
}

impl Phase {
    fn at(&self, tau: f64) -> ([f64; 3], [f64; 3]) {
        let u = [
            self.v[0] - self.w[0],
            self.v[1] - self.w[1],
            self.v[2] - self.w[2],
        ];
        let big_u = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
        let e = [u[0] / big_u, u[1] / big_u, u[2] / big_u];
        let s = (1.0 + self.k * big_u * tau).ln() / self.k;
        let sp = big_u / (1.0 + self.k * big_u * tau);
        let p = [
            self.p[0] + e[0] * s + self.w[0] * tau,
            self.p[1] + e[1] * s + self.w[1] * tau,
            self.p[2] + e[2] * s + self.w[2] * tau,
        ];
        let v = [
            e[0] * sp + self.w[0],
            e[1] * sp + self.w[1],
            e[2] * sp + self.w[2],
        ];
        (p, v)
    }

    /// Time at which the horizontal ground velocity is zero:
    /// ê_x U/(1 + k U τ) + W_x = 0.
    fn horizontal_turn(&self) -> f64 {
        let u = [
            self.v[0] - self.w[0],
            self.v[1] - self.w[1],
            self.v[2] - self.w[2],
        ];
        let big_u = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
        let ex = u[0] / big_u;
        let sp = -self.w[0] / ex;
        (big_u / sp - 1.0) / (self.k * big_u)
    }
}

/// Root of f in [lo, hi] by bisection (f(lo) and f(hi) of opposite sign).
fn bisect(f: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    let f_lo = f(lo);
    assert!(f_lo * f(hi) <= 0.0, "no bracket");
    for _ in 0..300 {
        let mid = 0.5 * (lo + hi);
        if (f(mid) < 0.0) == (f_lo < 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

#[test]
fn trial_steps_above_a_wind_profile_shrink_instead_of_failing() {
    // No drag, V0 = 300 m/s, θ = 0.02 rad: the summit is
    // V0² sin² θ / (2 g) = 1.835 m (McCoy (3.21)), below the top of the wind
    // profile at 2.02 m, so the path never leaves the profile even though a
    // large trial step would. Heights then follow the vacuum closed form
    // y = x tan θ − g x² / (2 V0² cos² θ) (McCoy (3.14)).
    let g = 9.806_65;
    let (v0, th) = (300.0_f64, 0.02_f64);
    let summit = v0 * v0 * th.sin() * th.sin() / (2.0 * g);
    assert!((summit - 1.835).abs() < 5e-4 && summit < 2.02);
    let profile = HeightProfileWind::new(&[
        (m(-1000.0), wind(0.0, 0.0, 1.0)),
        (m(2.02), wind(0.0, 0.0, 2.0)),
    ])
    .unwrap();
    for integrator in [Integrator::default(), tight()] {
        let shot = Shot::new(
            Projectile::new(ConstantDrag::new(0.0).unwrap(), bc(0.3)),
            vacuum(),
            mps(v0),
        )
        .with_elevation(Angle::from_radians(th))
        .with_integrator(integrator)
        .with_wind(profile.clone());
        let table = shot.trajectory(&ranges(100.0, 10)).unwrap();
        for p in table {
            let x = p.range.meters();
            let y = x * th.tan() - g * x * x / (2.0 * v0 * v0 * th.cos() * th.cos());
            assert!((p.height.meters() - y).abs() < 1e-8 * x, "y at {x}");
        }
    }
}

#[test]
fn trial_steps_below_a_drag_table_shrink_instead_of_failing() {
    // A table covering Mach 1.0–3.0 only. The same linearly interpolated
    // values over Mach 0–5 give the same drag wherever the path stays in
    // [1, 3], so the range where the Mach number falls to 1.0015 is found from
    // a dense run with the full table; targets from 0.5 m to 15 m short of it
    // keep every point of the path above Mach 1.0015. The short table must
    // reach each target and agree with the full table.
    let full =
        DragTable::with_interpolation(&rifle_like_points(0, 100), Interpolation::Linear).unwrap();
    let short =
        DragTable::with_interpolation(&rifle_like_points(20, 60), Interpolation::Linear).unwrap();
    let shot = |drag: DragTable, integrator: Integrator| {
        Shot::new(
            Projectile::new(drag, bc(0.25)),
            ArmyStandardMetro::standard(),
            mps(850.0),
        )
        .with_integrator(integrator)
    };
    let dense = shot(full.clone(), tight())
        .trajectory(&ranges(0.1, 25_000))
        .unwrap();
    let r_limit = dense
        .iter()
        .find(|p| p.mach < 1.0015)
        .map(|p| p.range.meters())
        .unwrap();
    for integrator in [Integrator::default(), tight()] {
        for i in 0..30 {
            let target = m(r_limit - 0.5 - 0.5 * f64::from(i));
            let a = shot(short.clone(), integrator)
                .trajectory(&[target])
                .unwrap()[0];
            let b = shot(full.clone(), integrator)
                .trajectory(&[target])
                .unwrap()[0];
            assert!(a.mach > 1.0);
            assert!((a.height.meters() - b.height.meters()).abs() < 1e-6);
            assert!(rel(a.time.seconds(), b.time.seconds()) < 1e-9);
        }
    }
}

#[test]
fn unreached_wind_boundary_does_not_stop_a_backward_moving_path() {
    // Nearly vertical fire (A = 85°, θ = 4°) into a 30 m/s headwind with no
    // gravity: the horizontal range turns back while the range along the
    // line of sight keeps increasing. A wind segment starting at
    // x = 5000 m is never approached, so the result must equal that of the
    // constant wind.
    let w = wind(-30.0, 0.0, 0.0);
    let base = Shot::new(
        Projectile::new(ConstantDrag::new(0.3).unwrap(), bc(0.25)),
        uniform_air(),
        mps(300.0),
    )
    .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
    .with_line_of_sight_angle(Angle::from_degrees(85.0))
    .with_elevation(Angle::from_degrees(4.0))
    .with_integrator(tight());
    let r = ranges(50.0, 6);
    let constant = base.clone().with_wind(w).trajectory(&r).unwrap();
    assert!(constant[5].horizontal_range < constant[3].horizontal_range);
    let segmented =
        RangeSegmentedWind::new(&[(m(0.0), w), (m(5000.0), wind(5.0, 0.0, 0.0))]).unwrap();
    let table = base.with_wind(segmented).trajectory(&r).unwrap();
    for (a, b) in constant.iter().zip(&table) {
        assert!((a.height.meters() - b.height.meters()).abs() < 1e-9);
        assert!((a.horizontal_range.meters() - b.horizontal_range.meters()).abs() < 1e-9);
    }
}

#[test]
fn wind_boundary_crossed_forward_and_back_matches_closed_form() {
    // No gravity, uniform air, constant C_D. Fired at 89° above the
    // horizontal (A = 85°, θ = 4°) into a headwind of 30 m/s for x < 0.5 m and
    // 20 m/s for x ≥ 0.5 m. The horizontal range rises through 0.5 m, turns
    // back while in the second segment and falls through 0.5 m again. Each
    // phase is straight-line flight in the air frame (`Phase`); crossing
    // times are found by bisection on the closed form.
    let k = drag_factor(0.3, 0.25);
    let (a, th, v0) = (85.0_f64.to_radians(), 4.0_f64.to_radians(), 300.0);
    let xb = 0.5;
    let (w1, w2) = ([-30.0, 0.0, 0.0], [-20.0, 0.0, 0.0]);
    let phi = a + th;
    let p1 = Phase {
        p: [0.0; 3],
        v: [v0 * phi.cos(), v0 * phi.sin(), 0.0],
        w: w1,
        k,
    };
    let turn1 = p1.horizontal_turn();
    assert!(p1.at(turn1).0[0] > xb);
    let tau1 = bisect(|t| p1.at(t).0[0] - xb, 0.0, turn1);
    let (pos, vel) = p1.at(tau1);
    let p2 = Phase {
        p: pos,
        v: vel,
        w: w2,
        k,
    };
    let turn2 = p2.horizontal_turn();
    let tau2 = bisect(|t| p2.at(t).0[0] - xb, turn2, 100.0);
    let (pos, vel) = p2.at(tau2);
    let p3 = Phase {
        p: pos,
        v: vel,
        w: w1,
        k,
    };
    let rho = |p: [f64; 3]| p[0] * a.cos() + p[1] * a.sin();
    let rho_1 = rho(p1.at(tau1).0);
    let rho_2 = rho(p3.p);
    let expected = |r: f64| {
        let (phase, start, end, t0) = if r <= rho_1 {
            (p1, 0.0, tau1, 0.0)
        } else if r <= rho_2 {
            (p2, 0.0, tau2, tau1)
        } else {
            (p3, 0.0, 100.0, tau1 + tau2)
        };
        let tau = bisect(|t| rho(phase.at(t).0) - r, start, end);
        let (p, v) = phase.at(tau);
        (t0 + tau, p, norm(v))
    };
    let segmented = RangeSegmentedWind::new(&[
        (m(0.0), wind(w1[0], 0.0, 0.0)),
        (m(xb), wind(w2[0], 0.0, 0.0)),
    ])
    .unwrap();
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(0.3).unwrap(), bc(0.25)),
        uniform_air(),
        mps(v0),
    )
    .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
    .with_line_of_sight_angle(Angle::from_radians(a))
    .with_elevation(Angle::from_radians(th))
    .with_integrator(tight())
    .with_wind(segmented);
    let requested = [20.0, rho_1 + 10.0, 0.5 * (rho_1 + rho_2), rho_2 + 10.0];
    assert!(requested.windows(2).all(|w| w[0] < w[1]));
    let table = shot.trajectory(&requested.map(m)).unwrap();
    for (pt, r) in table.iter().zip(requested) {
        let (t, p, v) = expected(r);
        assert!(rel(pt.time.seconds(), t) < 1e-9, "t at {r}");
        assert!(
            (pt.horizontal_range.meters() - p[0]).abs() < 1e-8,
            "x at {r}"
        );
        assert!((pt.height.meters() - p[1]).abs() < 1e-8, "y at {r}");
        assert!(rel(pt.velocity.meters_per_second(), v) < 1e-9, "v at {r}");
    }
}

/// The same piecewise-linear wind as a `HeightProfileWind`, written
/// independently: a search over the knots and linear interpolation, with
/// the slope of the interval in the direction of vertical motion.
#[derive(Clone)]
struct TestProfile {
    heights: Vec<f64>,
    winds: Vec<[f64; 3]>,
}

impl TestProfile {
    fn interval(&self, y: f64, vy: f64) -> Result<usize, Error> {
        let n = self.heights.len();
        if y < self.heights[0] || y > self.heights[n - 1] {
            return Err(Error::WindHeightOutOfRange {
                height_m: y,
                min_m: self.heights[0],
                max_m: self.heights[n - 1],
            });
        }
        for i in 0..n - 1 {
            let (lo, hi) = (self.heights[i], self.heights[i + 1]);
            let inside = if vy < 0.0 {
                y > lo && y <= hi
            } else {
                y >= lo && y < hi
            };
            if inside {
                return Ok(i);
            }
        }
        Ok(if vy < 0.0 { 0 } else { n - 2 })
    }
}

impl WindModel for TestProfile {
    fn wind_at(&self, _x: Length, y: Length) -> Result<Wind, Error> {
        let y = y.meters();
        let i = self.interval(y, 0.0)?;
        let f = (y - self.heights[i]) / (self.heights[i + 1] - self.heights[i]);
        let c = |j: usize| self.winds[i][j] + f * (self.winds[i + 1][j] - self.winds[i][j]);
        Ok(wind(c(0), c(1), c(2)))
    }
    fn wind_rate(
        &self,
        _x: Length,
        y: Length,
        _vx: Velocity,
        vy: Velocity,
    ) -> Result<WindRate, Error> {
        let vy = vy.meters_per_second();
        let i = self.interval(y.meters(), vy)?;
        let dh = self.heights[i + 1] - self.heights[i];
        let c = |j: usize| {
            Acceleration::from_meters_per_second_squared(
                (self.winds[i + 1][j] - self.winds[i][j]) / dh * vy,
            )
        };
        Ok(WindRate {
            downrange: c(0),
            vertical: c(1),
            crossrange: c(2),
        })
    }
    fn next_discontinuity(&self, _x: Length) -> Option<Length> {
        None
    }
    fn previous_discontinuity(&self, _x: Length) -> Option<Length> {
        None
    }
}

#[test]
fn height_profile_matches_an_independent_implementation() {
    // A multi-knot profile with gravity, a high-angle shot that crosses the
    // knots on the way up and down, and ballistic-coefficient bands whose
    // crossings depend on the airspeed rate (which includes dW/dt).
    let heights = vec![-3000.0, -50.0, 120.0, 400.0, 700.0, 3000.0];
    let winds = vec![
        [2.0, 0.0, -1.0],
        [-1.0, 0.5, 2.0],
        [-4.0, 0.0, 6.0],
        [3.0, -0.5, 9.0],
        [6.0, 0.0, 4.0],
        [10.0, 0.0, 0.0],
    ];
    let points: Vec<(Length, Wind)> = heights
        .iter()
        .zip(&winds)
        .map(|(h, w)| (m(*h), wind(w[0], w[1], w[2])))
        .collect();
    let profile = HeightProfileWind::new(&points).unwrap();
    let independent = TestProfile { heights, winds };
    let banded = BallisticCoefficient::banded(&[
        (mps(0.0), ArealDensity::from_pounds_per_square_inch(0.8)),
        (mps(150.0), ArealDensity::from_pounds_per_square_inch(1.0)),
    ])
    .unwrap();
    let base = Shot::new(
        Projectile::new(ConstantDrag::new(0.3).unwrap(), banded),
        uniform_air(),
        mps(250.0),
    )
    .with_elevation(Angle::from_degrees(45.0))
    .with_integrator(tight());
    let r = ranges(300.0, 8);
    let a = base.clone().with_wind(profile).trajectory(&r).unwrap();
    let b = base.with_wind(independent).trajectory(&r).unwrap();
    for (p, q) in a.iter().zip(&b) {
        assert!((p.height.meters() - q.height.meters()).abs() < 1e-9);
        assert!((p.windage.meters() - q.windage.meters()).abs() < 1e-9);
        assert!(rel(p.time.seconds(), q.time.seconds()) < 1e-12);
    }
}

#[test]
fn wind_gradient_alone_makes_the_airspeed_rise_through_a_band_bound() {
    // No gravity: drag alone always lowers the airspeed (u·dV/dt = −k|u|³).
    // A headwind growing with height, W_x = −0.5 s⁻¹ · y, makes the airspeed
    // of a climbing projectile rise: d|u|/dt = [u·dV/dt − u·dW/dt]/|u| with
    // −u·dW/dt = 0.5 V_y u_x > 0, about 25 m/s² here against about
    // 0.4 m/s² of drag. So the airspeed crosses the inert bound at 110 m/s
    // upward and keeps rising; only the dW/dt term gives the right sign for
    // the band-entry check. The result must equal the unbanded one.
    let profile = HeightProfileWind::new(&[
        (m(-10.0), wind(5.0, 0.0, 0.0)),
        (m(1000.0), wind(-500.0, 0.0, 0.0)),
    ])
    .unwrap();
    let run = |b: BallisticCoefficient| {
        Shot::new(
            Projectile::new(ConstantDrag::new(0.3).unwrap(), b),
            uniform_air(),
            mps(100.0),
        )
        .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
        .with_elevation(Angle::from_degrees(45.0))
        .with_integrator(tight())
        .with_wind(profile.clone())
        .trajectory(&ranges(50.0, 4))
        .unwrap()
    };
    let banded = BallisticCoefficient::banded(&[
        (mps(0.0), ArealDensity::from_pounds_per_square_inch(5.0)),
        (mps(110.0), ArealDensity::from_pounds_per_square_inch(5.0)),
    ])
    .unwrap();
    let single = run(bc(5.0));
    let with_bands = run(banded);
    assert!(single[3].airspeed.meters_per_second() > 110.0);
    for (p, q) in single.iter().zip(&with_bands) {
        assert!((p.height.meters() - q.height.meters()).abs() < 1e-9);
        assert!(rel(p.time.seconds(), q.time.seconds()) < 1e-12);
    }
}

#[test]
fn height_profile_rate_uses_the_interval_in_the_direction_of_motion() {
    // Knots at 0, 10 and 20 m with downrange winds 0, 2 and 8 m/s: slopes
    // 0.2 s⁻¹ below 10 m and 0.6 s⁻¹ above. At exactly 10 m, rising at
    // 3 m/s gives 0.6 · 3 = 1.8 m/s²; falling at 3 m/s gives 0.2 · (−3) =
    // −0.6 m/s².
    let profile = HeightProfileWind::new(&[
        (m(0.0), wind(0.0, 0.0, 0.0)),
        (m(10.0), wind(2.0, 0.0, 0.0)),
        (m(20.0), wind(8.0, 0.0, 0.0)),
    ])
    .unwrap();
    let rate = |vy: f64| {
        profile
            .wind_rate(m(0.0), m(10.0), mps(100.0), mps(vy))
            .unwrap()
            .downrange
            .meters_per_second_squared()
    };
    assert!((rate(3.0) - 1.8).abs() < 1e-12);
    assert!((rate(-3.0) + 0.6).abs() < 1e-12);
}

#[test]
fn inclined_fire_with_drag_equals_level_fire_at_the_combined_elevation() {
    // With no sight offset, a shot along a line of sight at angle A with
    // elevation θ from it is physically the same as a level-sight shot at
    // elevation A + θ. Compare at the same horizontal positions; the range
    // along the inclined line of sight and the height above it are then
    // recomputed from (x, y): ρ = x cos A + y sin A, h = −x sin A + y cos A.
    let th = Angle::from_degrees(2.0).radians();
    for a_deg in [20.0_f64, -30.0, 45.0] {
        let a = a_deg.to_radians();
        let shot = |los: f64, el: f64| {
            Shot::new(
                Projectile::new(
                    DragTable::new(&rifle_like_points(0, 100)).unwrap(),
                    bc(0.25),
                ),
                ArmyStandardMetro::standard(),
                mps(800.0),
            )
            .with_line_of_sight_angle(Angle::from_radians(los))
            .with_elevation(Angle::from_radians(el))
            .with_wind(wind(-2.0, 0.0, 4.0))
            .with_integrator(tight())
        };
        let requested = ranges(100.0, 6);
        let inclined = shot(a, th).trajectory(&requested).unwrap();
        let xs: Vec<Length> = inclined.iter().map(|p| p.horizontal_range).collect();
        let level = shot(0.0, a + th).trajectory(&xs).unwrap();
        for ((p, q), r) in inclined.iter().zip(&level).zip(&requested) {
            let (x, y) = (q.horizontal_range.meters(), q.height.meters());
            assert!((p.height.meters() - y).abs() < 1e-8, "y at {a_deg}");
            assert!(rel(p.time.seconds(), q.time.seconds()) < 1e-10);
            assert!(
                rel(
                    p.velocity.meters_per_second(),
                    q.velocity.meters_per_second()
                ) < 1e-10
            );
            assert!((p.windage.meters() - q.windage.meters()).abs() < 1e-8);
            assert!((x * a.cos() + y * a.sin() - r.meters()).abs() < 1e-8);
            assert!(
                (p.height_above_line_of_sight.meters() - (-x * a.sin() + y * a.cos())).abs() < 1e-8
            );
        }
    }
}

#[test]
fn canted_shot_with_drag_equals_the_equivalent_uncanted_bore() {
    // With no sight offset, a cant κ only turns the bore: b = cos θ ℓ +
    // sin θ (cos κ u + sin κ r). The same direction without cant has
    // elevation θv' = asin(sin θ cos κ) and windage θh' =
    // atan2(sin θ sin κ, cos θ) (matching the u, r and ℓ components of
    // cos θv' cos θh' ℓ + sin θv' u + cos θv' sin θh' r).
    let (th, kappa) = (0.003_f64, 30.0_f64.to_radians());
    let tv = (th.sin() * kappa.cos()).asin();
    let thh = (th.sin() * kappa.sin()).atan2(th.cos());
    let base = Shot::new(
        Projectile::new(
            DragTable::new(&rifle_like_points(0, 100)).unwrap(),
            bc(0.25),
        ),
        ArmyStandardMetro::standard(),
        mps(850.0),
    )
    .with_wind(wind(-1.0, 0.0, 4.0))
    .with_integrator(tight());
    let r = ranges(100.0, 8);
    let canted = base
        .clone()
        .with_cant(Angle::from_radians(kappa))
        .with_elevation(Angle::from_radians(th))
        .trajectory(&r)
        .unwrap();
    let plain = base
        .with_elevation(Angle::from_radians(tv))
        .with_windage(Angle::from_radians(thh))
        .trajectory(&r)
        .unwrap();
    for (p, q) in canted.iter().zip(&plain) {
        assert!(
            (p.height_above_line_of_sight.meters() - q.height_above_line_of_sight.meters()).abs()
                < 1e-9
        );
        assert!((p.windage.meters() - q.windage.meters()).abs() < 1e-9);
        assert!(rel(p.time.seconds(), q.time.seconds()) < 1e-12);
    }
}

#[test]
fn zero_on_an_inclined_line_of_sight_with_cant_and_crosswind() {
    let shot = Shot::new(
        Projectile::new(
            DragTable::new(&rifle_like_points(0, 100)).unwrap(),
            bc(0.25),
        ),
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(2800.0),
    )
    .with_line_of_sight_angle(Angle::from_degrees(15.0))
    .with_cant(Angle::from_degrees(5.0))
    .with_sight_height(Length::from_inches(1.5))
    .with_lateral_sight_offset(Length::from_inches(0.1))
    .with_wind(Wind::new(
        mps(-1.0),
        mps(0.0),
        Velocity::from_miles_per_hour(10.0),
    ));
    let r = m(300.0);
    let (dh, dw) = (0.02, -0.01);
    let sol = shot.zero(r, ZeroOffset::new(m(dh), m(dw))).unwrap();
    let p = shot
        .clone()
        .with_elevation(sol.elevation)
        .with_windage(sol.windage)
        .trajectory(&[r])
        .unwrap()[0];
    assert!((p.height_above_line_of_sight.meters() - dh).abs() < 1e-9);
    assert!((p.windage.meters() - dw).abs() < 1e-9);
}

#[test]
fn greatest_range_along_the_line_of_sight_is_reached_and_not_exceeded() {
    // Vacuum, A = 60°, θ = 20° from the line of sight. From McCoy (3.38)
    // and (3.40) the range along the line of sight, X̃ = V0 t cos θ −
    // ½ g t² sin A, is greatest at t* = V0 cos θ / (g sin A), where
    // X̃ = V0² cos² θ / (2 g sin A). That distance can be reported; 1e-9 m
    // beyond it cannot be reached.
    let g = 9.806_65;
    let (v0, a, th) = (100.0_f64, 60.0_f64.to_radians(), 20.0_f64.to_radians());
    let x_max = v0 * v0 * th.cos() * th.cos() / (2.0 * g * a.sin());
    let t_star = v0 * th.cos() / (g * a.sin());
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(0.0).unwrap(), bc(0.3)),
        vacuum(),
        mps(v0),
    )
    .with_line_of_sight_angle(Angle::from_radians(a))
    .with_elevation(Angle::from_radians(th))
    .with_integrator(tight());
    let p = shot.trajectory(&[m(x_max)]).unwrap()[0];
    assert!(rel(p.time.seconds(), t_star) < 1e-5);
    assert!(matches!(
        shot.trajectory(&[m(x_max + 1e-9)]),
        Err(Error::NotMovingDownrange { .. })
    ));
}

#[test]
fn wind_boundary_at_a_requested_range_on_a_downhill_line_of_sight() {
    // No gravity, uniform air, constant C_D, fired along a line of sight
    // 10° downhill (θ = 0). With no wind in the first segment the path is a
    // straight line along the line of sight: ρ = s, x = s cos A,
    // y = s sin A, t = (e^{k s} − 1)/(k V0), V = V0 e^{−k s} (McCoy (6.5)
    // drag factor k). The second segment starts at x = R cos A, exactly
    // where ρ = R is requested; beyond it the wind (−5, 0, 3) m/s gives the
    // `Phase` closed form.
    let k = drag_factor(0.3, 0.25);
    let (a, v0, r_b) = ((-10.0_f64).to_radians(), 800.0, 400.0);
    let w2 = [-5.0, 0.0, 3.0];
    let segmented = RangeSegmentedWind::new(&[
        (m(0.0), wind(0.0, 0.0, 0.0)),
        (m(r_b * a.cos()), wind(w2[0], w2[1], w2[2])),
    ])
    .unwrap();
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(0.3).unwrap(), bc(0.25)),
        uniform_air(),
        mps(v0),
    )
    .with_gravity(Acceleration::from_meters_per_second_squared(0.0))
    .with_line_of_sight_angle(Angle::from_radians(a))
    .with_integrator(tight())
    .with_wind(segmented);
    let t_b = ((k * r_b).exp() - 1.0) / (k * v0);
    let v_b = v0 * (-k * r_b).exp();
    let phase = Phase {
        p: [r_b * a.cos(), r_b * a.sin(), 0.0],
        v: [v_b * a.cos(), v_b * a.sin(), 0.0],
        w: w2,
        k,
    };
    let table = shot.trajectory(&[m(200.0), m(r_b), m(600.0)]).unwrap();
    for p in &table[..2] {
        let s = p.range.meters();
        let t = ((k * s).exp() - 1.0) / (k * v0);
        assert!(rel(p.time.seconds(), t) < 1e-10);
        assert!((p.height.meters() - s * a.sin()).abs() < 1e-8);
        assert!(p.windage.meters().abs() < 1e-9);
    }
    let tau = bisect(
        |t| {
            let (q, _) = phase.at(t);
            q[0] * a.cos() + q[1] * a.sin() - 600.0
        },
        0.0,
        10.0,
    );
    let (q, v) = phase.at(tau);
    let p = &table[2];
    assert!(rel(p.time.seconds(), t_b + tau) < 1e-10);
    assert!((p.height.meters() - q[1]).abs() < 1e-8);
    assert!((p.windage.meters() - q[2]).abs() < 1e-8);
    assert!(rel(p.velocity.meters_per_second(), norm(v)) < 1e-10);
}

#[test]
fn zero_near_the_greatest_reachable_distance_converges() {
    // A draggy projectile whose greatest reachable distance is a little
    // over 1850 m (it is not reached at 1900 m): near that limit the miss is
    // strongly non-linear in the elevation and a full Newton step can
    // overshoot. Check the residual of the solved angles.
    let shot = Shot::new(
        Projectile::new(ConstantDrag::new(0.3).unwrap(), bc(0.25)),
        uniform_air(),
        mps(300.0),
    )
    .with_max_steps(100_000);
    for r in [1800.0, 1850.0] {
        let sol = shot.zero(m(r), ZeroOffset::default()).unwrap();
        let p = shot
            .clone()
            .with_elevation(sol.elevation)
            .with_windage(sol.windage)
            .trajectory(&[m(r)])
            .unwrap()[0];
        assert!(p.height_above_line_of_sight.meters().abs() < 1e-9);
        assert!(p.windage.meters().abs() < 1e-9);
    }
    assert!(shot.zero(m(1900.0), ZeroOffset::default()).is_err());
}
