# OpenBallistics

OpenBallistics is an exterior ballistics library for small arms, written in
Rust. It computes point-mass trajectories from a drag model, a ballistic
coefficient and the state of the air, with every equation taken from a cited
source and every numerical step under error control.

## Features

- Point-mass trajectories (`openballistics::trajectory`): drag, gravity and
  wind in three dimensions, at any elevation. Results at the distances along
  the line of sight you ask for, landed on exactly rather than interpolated:
  horizontal range, height, height above the line of sight, windage,
  velocity, airspeed, Mach number, time of flight and kinetic energy.
- Shot geometry: inclined line of sight (uphill or downhill, integrated in
  the earth frame with no inclined-fire approximation), cant, sight height
  and lateral sight offset, and bore elevation and windage angles relative
  to the line of sight.
- Zeroing: the bore elevation and windage that hit a point at a given
  distance (with an optional offset), and the inverse, the near and far
  ranges where a given bore angle crosses the line of sight.
- Wind: constant, from compass or clock directions, piecewise constant in
  range (segment boundaries landed on exactly), linear in height between
  given heights, or any custom model through a trait. Vertical wind is
  supported.
- Lead on a target crossing the line of sight at constant speed.
- Muzzle velocity from propellant temperature, from a user-supplied linear
  sensitivity or table.
- Ballistic coefficients that are constant or change with speed (velocity
  bands), and conversion of a ballistic coefficient between drag references.
- Adaptive fourth-order Runge–Kutta integration with step-doubling error
  control (default), or a fixed step.
- Drag models (`openballistics::drag`): tabulated drag coefficient versus
  Mach curves with validated input, shape-preserving cubic or linear
  interpolation, and no silent extrapolation; a constant drag coefficient;
  and a trait for custom models.
- Atmospheres (`openballistics::atmosphere`): the U.S. Standard Atmosphere,
  1976 (identical to the ICAO standard atmosphere to 32 km); a site
  atmosphere from measured station pressure, temperature and humidity (or
  dew point), with moist-air density from the CIPM-2007 equation, or from a
  density altitude; the Army Standard Metro atmosphere anchored at a firing
  site; a uniform atmosphere for idealised problems; and a trait for custom
  models. Density and speed of sound vary
  with altitude along the path.
- Unit-safe quantities (`openballistics::units`): every value carries its
  unit, is stored in SI, and converts exactly to the customary units used in
  shooting (inches, yards, feet per second, grains, MOA, milliradians, inches
  of mercury and others).
- `no_std` support (with `alloc`) and optional `serde` serialization.

## Installation

The crate is not yet published to crates.io. Add it from the repository:

```toml
[dependencies]
openballistics = { git = "https://github.com/apollo-orbit-dev/openballistics" }
```

Features: `std` (default) and `serde`.

## Quick start

```rust
use openballistics::atmosphere::ArmyStandardMetro;
use openballistics::drag::DragTable;
use openballistics::trajectory::{BallisticCoefficient, Projectile, Shot};
use openballistics::units::{Angle, ArealDensity, Length, Mass, Velocity};

fn main() -> Result<(), openballistics::Error> {
    // A .45 pistol bullet: drag coefficient 0.205 up to Mach 0.85,
    // ballistic coefficient 0.161 lb/in², 230 grains.
    let drag = DragTable::new(&[(0.0, 0.205), (0.85, 0.205)])?;
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.161))?;
    let projectile = Projectile::new(drag, bc).with_mass(Mass::from_grains(230.0))?;

    let shot = Shot::new(
        projectile,
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(860.0),
    )
    .with_elevation(Angle::from_moa(12.59))
    .with_sight_height(Length::from_inches(0.56));

    let ranges: Vec<Length> = (0..=8).map(|i| Length::from_yards(25.0 * f64::from(i))).collect();
    for point in shot.trajectory(&ranges)? {
        println!(
            "{:>4.0} yd  {:>7.2} in  {:>6.1} ft/s",
            point.range.yards(),
            point.height_above_line_of_sight.inches(),
            point.velocity.feet_per_second(),
        );
    }
    Ok(())
}
```

Output:

```text
   0 yd    -0.56 in   860.0 ft/s
  25 yd     1.25 in   843.3 ft/s
  50 yd     0.00 in   827.0 ft/s
  75 yd    -4.42 in   811.0 ft/s
 100 yd   -12.14 in   795.3 ft/s
 125 yd   -23.30 in   779.9 ft/s
 150 yd   -38.03 in   764.9 ft/s
 175 yd   -56.47 in   750.1 ft/s
 200 yd   -78.78 in   735.6 ft/s
```

## Core concepts

### Units

Public functions take and return unit types such as `Length`, `Velocity` and
`Angle`, never bare numbers with an implied unit. Values are stored in SI.
Conversion factors are exact where an exact definition exists (NIST SP 811).

### Drag models and ballistic coefficients

A drag model gives the drag coefficient as a function of Mach number. A
ballistic coefficient C = m / (i d²) is referenced to a particular drag model
through the form factor i. The drag deceleration is ρ π C_D(M) Ṽ² / (8 C),
where Ṽ is the speed relative to the air (R. L. McCoy, *Modern Exterior
Ballistics*, Ch. 5 and 6). Drag tables are used at full resolution and are
never extrapolated beyond their Mach range.

### Atmosphere

The atmosphere supplies air density and speed of sound at each altitude.
`StandardAtmosphere` implements the U.S. Standard Atmosphere, 1976 from its
defining layer equations, valid from −5 km to 80 km. `SiteAtmosphere`
takes measured conditions at the firing site and computes moist-air density
with the CIPM-2007 equation (Picard et al., *Metrologia* 45, 2008), with
temperature falling at the standard 6.5 K/km above the site and pressure from
the hydrostatic equation. The CIPM-2007 equation is validated for 15–27 °C
and 600–1100 hPa; outside that range the result is an extrapolation, which
`within_formula_range` reports. Army Standard Metro follows McCoy, Ch. 8, §8.5, anchored at the firing site's
altitude, temperature and pressure; it assumes the standard 78 % relative
humidity of that atmosphere.

### Solver

The point-mass model integrates McCoy's equations (8.1)–(8.6) with time as
the independent variable. The model uses a flat earth with constant gravity;
earth curvature, gravity variation and earth rotation are not included.

### Shot geometry

Ranges in a trajectory table are distances along the line of sight, which
may be inclined. Heights above the line of sight are measured normal to it,
and windage is horizontal. The bore elevation and windage are angles from
the line of sight in the rifle's own frame, so they turn with the cant.
`Shot::zero` finds them for a given zero distance.

## Examples

See [`crates/openballistics/examples`](crates/openballistics/examples). Run
one with:

```sh
cargo run --example pistol_trajectory
```

## Accuracy and validation

- Closed-form checks: the vacuum trajectory, straight-line flight with drag
  and no gravity (with and without wind, and across ballistic-coefficient
  bands), each to 1e-10 relative or better at tight tolerance.
- Shot geometry, zeroing and lead are checked against vacuum closed forms
  (inclined line of sight, cant, sight offsets, zero angles, near and far
  zeros, lead), and inclined fire against McCoy's Example 3.5 (Ch. 3).
  Range-segmented and height-varying wind are checked against closed forms
  for straight-line flight with drag.
- Worked examples from McCoy, Ch. 8 (Figs. 8.3, 8.5, 8.6) are reproduced to
  the precision of the printed values.
- The default integrator tolerance is tested against a much tighter reference
  and shown to keep integration error more than 100 times below the effect of
  a 1 ft/s change in muzzle velocity.
- Independent review of every numerical change.

## Limitations

- Results are approximate simulations of a physical model. They must be
  verified independently before any real-world use.
- Standard drag functions (G1, G7 and others) are not yet included; supply
  your own drag table.
- Point-mass model only; no spin drift, Coriolis effect or aerodynamic jump
  yet. Gravity is constant (no variation with latitude or altitude).
- Humidity is handled by `SiteAtmosphere`; Army Standard Metro assumes its
  standard 78 % relative humidity. The speed of sound in humid air uses the
  ideal-gas mixture formulation of the standard atmospheres, which omits
  effects of a few parts in 10⁴.
- Lead assumes a target moving across the line of sight at constant speed;
  motion toward or away from the shooter is not modelled. The
  powder-temperature relation is whatever the user supplies; interior
  ballistics is not modelled.

## License

OpenBallistics is licensed under the Mozilla Public License 2.0
(see [LICENSE](LICENSE)). You may use the library in open-source or
closed-source software. If you change the library's own files and distribute
the result, those changed files must be made available under the same license.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). API documentation is built with
`cargo doc --open`.
