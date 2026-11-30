# OpenBallistics

OpenBallistics is an exterior ballistics library for small arms, written in
Rust and usable from JavaScript and TypeScript through WebAssembly. It computes point-mass, modified point-mass and (optionally) six-degree-of-freedom trajectories from a drag model, a ballistic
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
- Earth rotation (`openballistics::effects`): the Coriolis acceleration
  from the full rotation vector for a given latitude and azimuth of the
  line of sight, at any elevation, switched on per shot.
- Gravity (`openballistics::gravity`): constant by default, or WGS 84
  normal gravity evaluated at the projectile's position along the path from
  the muzzle's latitude and height above the ellipsoid, in every trajectory
  model; `normal_gravity` gives its value at any point from −1 km to 100 km
  above the ellipsoid.
- Spin and stability (`openballistics::stability`): from the projectile's
  mass, moments of inertia, twist and aerodynamic coefficient tables, the
  spin rate is integrated along the path (spin damping at the local air
  density, airspeed and Mach number), and each output point reports the
  gyroscopic and dynamic stability factors of the linearized theory. A
  function gives the full linear theory for one state, including the exact
  epicyclic frequencies and damping exponents.
- Modified point-mass trajectories (`Model::ModifiedPointMass`): the lift,
  Magnus force and yaw drag due to the yaw of repose act on the path, so
  spin drift follows from the physics rather than an empirical formula.
  Three formulas for the yaw of repose (McCoy (9.56), the default, (9.57)
  and (9.61)); each output point reports the yaw of repose and its
  vertical and horizontal components. Coefficients may depend on the yaw
  (yaw drag, the yaw term of the overturning moment, and a Magnus moment
  table in Mach number and angle of attack).
- Six-degree-of-freedom rigid-body trajectories (`Model::SixDegreesOfFreedom`,
  behind the `six-dof` Cargo feature; always available in the JavaScript
  package): the axis direction and angular momentum are integrated with the
  position and velocity under the full aerodynamic force and moment system
  of McCoy (9.8) and (9.9), from a launch with optional initial yaw and
  tip-off rates. Epicyclic yawing, nonlinear coning, spin drift and
  aerodynamic jump come out of the motion. Each output point reports the
  angle of attack and its components, the axis vector and the angular
  velocity.
- Aerodynamic jump due to the wind across the bore at the muzzle, applied
  to the launch direction when switched on.
- Lead on a target crossing the line of sight at constant speed.
- Muzzle velocity from propellant temperature, from a user-supplied linear
  sensitivity or table.
- Ballistic coefficients that are constant or change with speed (velocity
  bands), and conversion of a ballistic coefficient between drag references.
- Truing (`openballistics::truing`, experimental): fit the muzzle
  velocity, a ballistic-coefficient scale factor and drag-curve corrections
  at chosen Mach numbers to observed heights, windages, velocities and
  times of flight from one or several shots, by weighted nonlinear least
  squares (Levenberg–Marquardt) with full trajectories of the shot's own
  model. Reports standard errors, covariance and correlation matrices and
  confidence intervals (normal, or Student-t when only relative
  uncertainties are known), and refuses parameters the data cannot
  determine. Also the ballistic coefficient from two measured velocities.
- Uncertainty analysis (`openballistics::uncertainty`, experimental):
  Monte Carlo over normal or uniform uncertainties in muzzle velocity,
  ballistic coefficient, wind, temperature, pressure, humidity, aim, cant
  and range, with a caller-supplied random source (reproducible for a
  given seed); impact mean, covariance and percentiles; hit probability on
  a circular or rectangular target with Clopper–Pearson and Wilson
  intervals; sensitivities and elasticities by central differences; and a
  linearised error budget ranking each input's contribution.
- Statistical functions (`openballistics::statistics`, experimental): the
  normal and Student-t distributions and quantiles, the regularized
  incomplete beta function and its inverse, and binomial confidence
  intervals.
- Adaptive fourth-order Runge–Kutta integration with step-doubling error
  control (default), or a fixed step.
- Drag models (`openballistics::drag`): tabulated drag coefficient versus
  Mach curves with validated input, shape-preserving cubic or linear
  interpolation, and no silent extrapolation; a constant drag coefficient;
  built-in reference drag functions from public sources (the G1 standard
  drag function; the G2, G5, G6, G7 and G8 standard drag functions,
  experimental; the Ingalls drag function and Miller's small-sphere drag
  function); and a trait for custom models.
- Drag estimation from geometry (`openballistics::estimation`): the
  zero-yaw drag coefficient and its components (head, skin friction,
  rotating band, boattail, base) from a projectile's dimensions, by
  McCoy's MC DRAG method, usable directly as a drag table.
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
- A JavaScript and TypeScript package (`packages/openballistics`) built on a
  WebAssembly compilation of the library, for Node and browsers, with the
  same results as the native build.

## Installation

The crate is not yet published to crates.io. Add it from the repository:

```toml
[dependencies]
openballistics = { git = "https://github.com/apollo-orbit-dev/openballistics" }
```

Features: `std` (default) and `serde`.

### JavaScript and TypeScript

The npm package is not yet published. Build it from the repository; this
needs Rust with the `wasm32-unknown-unknown` target,
[wasm-pack](https://github.com/rustwasm/wasm-pack) and Node 22.18 or later:

```sh
rustup target add wasm32-unknown-unknown
npm ci
npm run build
```

The package is in `packages/openballistics` and is an ES module with
TypeScript type definitions.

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

### TypeScript

```ts
import { type Shot, init, trajectory, units } from "openballistics";

await init();

const shot: Shot = {
  projectile: {
    drag: { kind: "table", points: [[0, 0.205], [0.85, 0.205]] },
    ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.161) },
    mass: units.fromGrains(230),
  },
  atmosphere: { kind: "armyStandardMetro" },
  muzzleVelocity: units.fromFeetPerSecond(860),
  elevation: units.fromMoa(12.59),
  sightHeight: units.fromInches(0.56),
};

const ranges = Array.from({ length: 9 }, (_, i) => units.fromYards(25 * i));
for (const point of trajectory(shot, ranges)) {
  console.log(
    `${units.toYards(point.range).toFixed(0).padStart(4)} yd  ` +
      `${units.toInches(point.heightAboveLineOfSight).toFixed(2).padStart(7)} in  ` +
      `${units.toFeetPerSecond(point.velocity).toFixed(1).padStart(6)} ft/s`,
  );
}
```

The output is the same table as the Rust example above.

## Core concepts

### Units

Public functions take and return unit types such as `Length`, `Velocity` and
`Angle`, never bare numbers with an implied unit. Values are stored in SI.
Conversion factors are exact where an exact definition exists (NIST SP 811).

In JavaScript every number passed to or returned by the package is in SI
units (metres, seconds, kilograms, radians, kelvin, pascals). The `units`
helpers (`units.fromYards`, `units.toInches`, `units.fromMoa` and so on) use
the same factors as the Rust types.

### Drag models and ballistic coefficients

A drag model gives the drag coefficient as a function of Mach number. A
ballistic coefficient C = m / (i d²) is referenced to a particular drag model
through the form factor i. The drag deceleration is ρ π C_D(M) Ṽ² / (8 C),
where Ṽ is the speed relative to the air (R. L. McCoy, *Modern Exterior
Ballistics*, Ch. 5 and 6). Drag tables are used at full resolution and are
never extrapolated beyond their Mach range.

Eight reference drag functions are built in, evaluated from the values
their public sources give:

- `drag::G1Drag` (`{ kind: "g1" }` in JavaScript): the G1 standard drag
  function (Projectile Type 1, the Gâvre Commission's function), for the usual
  G1 ballistic coefficient in lb/in². It is evaluated from all 2947 printed
  values of Table Ia, "Log G(v)", of the US Army Ordnance Department's
  *Exterior Ballistic Tables Based on Numerical Integration*, Vol. I, War
  Department Document No. 1107 (1924), a public-domain table of log₁₀ G
  against v²/100 (v in m/s). One printed value, at argument 9000, repeats its
  neighbour's and is left out as a misprint. log₁₀ G is interpolated through
  every printed value by a shape-preserving cubic in ln(v²/100), which keeps
  the slope continuous (linear interpolation of the rounded values makes the
  slope jump at every entry, which upsets the adaptive integrator's error
  control), and converted to a drag coefficient with the speed of sound
  1120.27 ft/s and the volume's standard density 1.2034 kg/m³. The function
  agrees with the G1 column of McCoy's Table 6.1 within 0.00056 at all 21 rows
  from Mach 0.5 to 4.0 and, by quadrature, with McCoy's G1 Siacci tables. It
  is defined from v = 10 m/s to about 1813.8 m/s (Mach 0.0293 to 5.312); above
  1200 m/s (Mach 3.514) the 1924 values are the table authors' extrapolation,
  used as printed (McCoy's tables agree with them there, at Mach 4.0 and 4000
  ft/s). Above Mach 0.207 the cubic differs from linear interpolation by at
  most 6.6 × 10⁻⁵ relative, less than the rounding of the printed values (1.15
  × 10⁻⁴); at lower speeds, where linear interpolation in v²/100 loses
  accuracy, the cubic in the logarithm still reproduces the table.
- `drag::G2Drag`, `G5Drag`, `G6Drag`, `G7Drag` and `G8Drag` (`{ kind: "g2" }`,
  `"g5"`, `"g6"`, `"g7"`, `"g8"` in JavaScript), experimental: the G2, G5,
  G6, G7 and G8 standard drag functions (Projectile Types 2, 5, 6, 7 and 8),
  for ballistic coefficients referenced to them, such as the G7 ballistic
  coefficients published for many long boattail rifle bullets. The tables
  are the US Army Ballistic Research Laboratory's standard drag functions as
  distributed by JBM Ballistics (jbmballistics.com), who state that they
  obtained them from BRL. They have not been checked against the original
  BRL table files, which are not publicly available. They agree with the
  coarse summary in McCoy's Table 6.1 at its 22 Mach numbers to its printed
  three decimals. All points are used as distributed (85, 76, 79, 84 and 78
  points, C_D to four decimals, Mach 0 to 5), interpolated in Mach number
  by a shape-preserving cubic, which keeps the slope continuous. Rebuilt
  from every second point, the cubic reproduces the omitted points better
  than linear interpolation for all five tables; the two differ mainly in
  the transonic drag rise (by up to 0.0075 in C_D, about 2.6 %), and in a G7 rifle
  trajectory to 1000 m by at most 6.3 × 10⁻⁵ in speed. The functions are
  defined from Mach 0 to 5 and may change if the BRL tables become
  available.
- `drag::IngallsDrag` (`{ kind: "ingalls" }` in JavaScript): the drag of the
  standard projectile of the Ingalls ballistic tables, from the seven-zone
  Mayevski–Zaboudski retardation law R = A vⁿ of J. M. Ingalls, *Ingalls'
  Ballistic Tables*, Artillery Circular M (revised 1917), p. IV. The law is
  converted to a drag coefficient with the Army Standard Metro density
  0.075126 lb/ft³ and speed of sound 1120.27 ft/s as printed in D. G.
  Miller's UCRL-52755 (1979). The circular itself states no density, and
  Miller's report also quotes 0.075283 lb/ft³ as the Ingalls standard
  density; with that value the function would miss the Ingalls column of
  McCoy's Table 6.1 by up to 0.0016. With the Standard Metro values it
  reproduces that column to its printed three decimals at every row up to
  Mach 3.0 (the rows at Mach 3.5 and 4.0 lie beyond 3600 ft/s and are
  refused). It is defined from Mach 0 to 3600/1120.27 ≈ 3.21 and, as
  printed, jumps by up to 0.46 % at its zone boundaries. It is applied in
  Mach similarity, so at non-standard temperatures results differ from
  classical hand computations with the Ingalls tables, which corrected for
  density only.
- `drag::SmallSphereDrag` (`{ kind: "smallSphere" }`): D. G. Miller's drag
  function for spheres 0.3 to 1 in. in diameter, ten linear segments
  C_D = a + b v (*Ballistics Tables for Spheres 7.5 to 25 mm (0.3 to 1 in.)
  in Diameter*, UCRL-52755, 1979, Table 1), from Mach 1/1120.27 to about
  4.0. It is not the same function as McCoy's sphere function G_SP.

Other reference drag functions, such as RA4, are not built in. Any such
table can be supplied as a `DragTable` (`{ kind: "table" }`).

### Drag estimation from geometry

`estimation::estimate_drag` estimates C_D0 at chosen Mach numbers from a
`ProjectileGeometry`: reference diameter, total and nose length, headshape
(cone to tangent ogive), boattail or flare, meplat and rotating band, with
a laminar/turbulent or fully turbulent boundary layer. It ports the
FORTRAN program of R. L. McCoy, *"MC DRAG" – A Computer Program for
Estimating the Drag Coefficients of Projectiles*, BRL Technical Report
ARBRL-TR-02293 (1981), and reproduces that report's published outputs.
The method is an empirical correlation for zero yaw, using sea-level air
at 15 °C for the Reynolds number. The report states its 1σ error as about
3 % at supersonic speeds, up to 11 % near Mach 0.95, and about 6 % at
subsonic speeds, and its range as Mach 0.5 to 5 and diameters 4 to
400 mm; inputs outside these are refused. Its published checks end at
Mach 4 (the supersonic head-drag fit covers Mach 1 to 4), so estimates
between Mach 4 and 5 are inside the stated range but unchecked. Noses
blunter than a hemisphere (thickness ratio τ = (1 − meplat)/nose length
above 2) are refused.

Mach numbers in the band from 1 to 1 + 0.37 τ^1.85 are also refused,
because the method's head drag there could not be verified against the
report. The band widens quickly with nose bluntness:

| Nose | τ | Band upper end (Mach) |
|---|---|---|
| Long secant ogive (L_N 3.2, meplat 0.05 cal) | 0.30 | 1.039 |
| 5.56 mm BRL-1 (L_N 3.0, pointed) | 0.33 | 1.048 |
| 0.30-in match bullet (L_N 2.4, meplat 0.06) | 0.39 | 1.065 |
| Ball-type bullet (L_N 1.9, meplat 0.1) | 0.47 | 1.093 |
| Blunt cone (L_N 0.97, meplat 0.2) | 0.83 | 1.261 |
| Round-nose pistol bullet (L_N 0.6, meplat 0.3) | 1.17 | 1.492 |
| Hemisphere (L_N 0.5) | 2.00 | 2.334 |

`DragEstimate::drag_table` turns the estimate into a drag table for a
trajectory. It refuses points on both sides of the band, which would fill
the band by interpolation rather than by the method;
`drag_table_interpolating_unverified_band` accepts that explicitly. The
estimate's uncertainty carries into the trajectory.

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
the independent variable. The model uses a flat earth: gravity acts along
the vertical at the muzzle and earth curvature is not included, except in
the height at which normal gravity and the atmosphere are evaluated when
normal gravity is set. The Coriolis acceleration −2 Ω × V of the rotating
earth (McCoy (8.27)) is added when a shot is given its latitude and the
azimuth of its line of sight.

### Gravity

By default the magnitude of gravity is constant (standard gravity unless
set). `Shot::with_normal_gravity` uses instead the normal gravity of the
WGS 84 ellipsoid (NIMA TR8350.2, 3rd ed. with Amendment 1, Ch. 4), the
gravity of the rotating level ellipsoid including the centrifugal
acceleration, evaluated at the projectile's true position at every step
from the closed expressions of the report. It takes the geodetic latitude
and the height above the ellipsoid (as a GNSS receiver reports it, not the
altitude above mean sea level) of the muzzle and the azimuth of fire. The
direction of gravity stays along the vertical at the muzzle. With normal
gravity the atmosphere is evaluated at the projectile's true height: the
muzzle altitude plus its change in height above the ellipsoid, which
includes the earth's curvature (about 0.31 m at 2 km).

### Spin, stability and aerodynamic jump

A projectile may carry `SpinProperties`: mass, diameter, axial and
transverse moments of inertia, rifling twist and Mach-dependent tables of
the spin damping, overturning moment, lift force, pitch damping and Magnus
moment coefficients. The spin rate starts at 2π V₀ per twist length and
decays by the spin damping moment along the path (McCoy, Ch. 10, (10.39)).
Each trajectory point then reports the gyroscopic stability factor
S_g = P²/(4M) and the dynamic stability factor S_d = 2T/H of the linearized
theory of yawing motion (McCoy (10.85), (10.107)). In the point-mass model
these are outputs: the yaw itself does not act on the path.

### Modified point-mass model

`Shot::with_model(Model::ModifiedPointMass { yaw_of_repose })` selects the
modified point-mass model of McCoy, Ch. 9, §9.7. The projectile's axis is
taken to lie at its yaw of repose, the quasi-steady angle at which the
overturning moment balances the gyroscopic response to the turning of the
flight path, and the lift, Magnus force and yaw drag at that angle are added
to the point-mass equations (McCoy (9.59)); the spin rate is integrated as
above. Spin drift is the windage this produces. The yaw of repose comes from
McCoy's (9.56) (with the Magnus force and moment, the default), the
classical (9.57), or Bradley's closed form (9.61), solved together with the
equations of motion. The model neglects the transient yawing motion, so it
does not hold where that motion is large (for example near the summit of a
very high-angle trajectory), it needs a gyroscopically stable
projectile, and it assumes a small yaw of repose: above a limit (default
5°, settable with `Shot::with_yaw_of_repose_limit`) it returns an error. It needs `SpinProperties` with spin damping, lift force and
overturning moment tables, plus the Magnus force coefficient (and, for the
default formula, the Magnus moment).

The aerodynamic jump due to a crosswind (or vertical wind) at the muzzle is
McCoy's linear-theory result (12.93), J = −k_x² (C_Lα/C_Mα)(2π/n)(W_z/V₀)
for a crosswind; when switched on it turns the launch direction. The lag
drift of a crosswind is already part of the point-mass trajectory.

### Six-degree-of-freedom model

With the `six-dof` feature,
`Shot::with_model(Model::SixDegreesOfFreedom(SixDofLaunch::default()))`
selects the rigid-body model of McCoy, Ch. 9, §9.1–9.3. The state adds the
unit vector along the projectile's axis and its angular momentum, so the
yawing motion itself is computed: the fast and slow epicyclic modes after a
tip-off at the muzzle (`SixDofLaunch` sets the initial pitch, yaw and
transverse angular velocities in McCoy's conventions), their damping, the
settling to the yaw of repose and nonlinear coning when the Magnus moment
depends on the yaw. It needs `SpinProperties` with every coefficient of the
model: spin damping, lift force, Magnus force, pitch damping force
(`with_pitch_damping_force`; a table of zeros if it is to be neglected),
yaw drag, overturning moment and its yaw term, pitch damping moment and
Magnus moment; a table of zeros neglects a term explicitly, none is assumed
zero. A fixed integration step must resolve the fast yawing motion (at
least 50 steps per cycle, checked at the muzzle). It is a research tool: it
takes many more integration steps than the other models, and with the
earth's rotation it uses the exact rotating-frame form of the equations.

### Shot geometry

Ranges in a trajectory table are distances along the line of sight, which
may be inclined. Heights above the line of sight are measured normal to it,
and windage is horizontal. The bore elevation and windage are angles from
the line of sight in the rifle's own frame, so they turn with the cant.
`Shot::zero` finds them for a given zero distance.

### JavaScript and TypeScript API

Call `init()` once and await it; it loads the WebAssembly module (from the
package's own files in Node, by `fetch` elsewhere, or from a URL or bytes
you pass). Inputs and results are plain objects: a shot describes the
projectile, atmosphere, wind, sight geometry and integrator, and
`trajectory`, `zero`, `zeroRanges`, `lead`, `airAt`, `dragCoefficient`, `estimateDrag`,
`estimatedDragTable`, `unverifiedMachBand`,
`convertBallisticCoefficient`, `muzzleVelocityAt`, `linearStability`,
`linearStabilityFromParameters`, `aerodynamicJump`, `fitTruing`,
`ballisticCoefficientFromVelocities`, `monteCarlo`, `sensitivities`,
`errorBudget` and `nominalImpact` mirror the Rust functions. `monteCarlo`
takes a numeric seed for its ChaCha20 generator. Errors are thrown as `OpenBallisticsError` subclasses
(`InvalidInputError`, `OutOfRangeError`, `ConvergenceError`,
`TrajectoryError`) with a stable `kind` and the error's fields in `details`.
Unknown or misspelled fields in an input object are rejected.

## Examples

See [`crates/openballistics/examples`](crates/openballistics/examples). Run
one with:

```sh
cargo run --example pistol_trajectory
cargo run --example truing
cargo run --example hit_probability
cargo run --example drag_estimate
```

TypeScript examples are in [`examples/typescript`](examples/typescript),
after building the package:

```sh
node examples/typescript/quick-start.ts
npm run check-bundle --workspace openballistics-examples
```

The second command bundles `browser.ts` for the browser with esbuild,
emitting the WebAssembly file as an asset, and checks that the bundle runs;
serve `examples/typescript` and open `browser.html` to run it in a browser.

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
- Normal gravity is checked against the printed constants of the WGS 84
  report (equatorial and polar gravity, the derived ellipsoid constants),
  its Somigliana formula on the ellipsoid, its Taylor series near the
  surface and its exact route through the spherical components; along a
  trajectory, against a first-order perturbation solution in a vacuum.
- Earth rotation is checked against the exact vacuum solution in the
  rotating frame and against McCoy's flat-fire Coriolis results (Ch. 8,
  §8.8), with the difference from the flat-fire approximation derived and
  checked. Spin decay is checked against the closed form for constant
  coefficients (McCoy (10.78)); the stability factors and epicyclic modes
  reproduce McCoy's §10.11 example and Tables 10.2 and 10.3, and the
  aerodynamic jump his crosswind example (Ch. 12).
- The modified point-mass model reproduces the spin drift of McCoy's
  Example 9.1 (Ch. 9) for three twist rates to within 0.2 in at 1000 yd,
  and the size and direction of the yaw of repose he reports. It reduces
  exactly to the point-mass model when the lift and Magnus force vanish and
  no yaw-drag table is given,
  mirrors for a left-hand twist, and its three yaw-of-repose formulas agree
  where theory says they must.
- The six-degree-of-freedom model conserves angular momentum, spin and
  rotational energy in a vacuum and follows the closed-form torque-free
  precession and the vacuum parabola to 1e-9; it reduces to the point-mass
  model when the attitude exerts no force; it agrees with the modified
  point-mass model's spin drift within 0.15 in at 1000 yd; and it reproduces
  McCoy's Example 9.1 with a tip-off (first maximum yaw, coning amplitude and
  rate at three ranges, stability factor and the 1000 yd zero) to the
  printed precision, and an independent implementation of the same
  equations to a few hundredths of a degree and inch.
- The default integrator tolerance is tested against a much tighter reference
  and shown to keep integration error more than 100 times below the effect of
  a 1 ft/s change in muzzle velocity.
- Truing recovers known parameters from noise-free synthetic data to
  1e-8 relative, and over 400 seeded noisy datasets its 95 % confidence
  intervals cover the truth at a rate inside the exact binomial 99.9 %
  acceptance band. Monte Carlo moments and hit probabilities match exact
  values from independent quadrature (vacuum and straight-line cases)
  within their statistical error; the statistical functions are checked
  against closed forms and numerical integration.
- The drag estimator reproduces every printed column of the three sample
  outputs of ARBRL-TR-02293 (Figs. 26–28) to the printed three decimals,
  except two points of one example that fall in the excluded band above
  Mach 1.
- The G1, Ingalls and small-sphere drag functions are integrated (by
  quadrature in the tests) into the Siacci space, time, inclination and
  altitude functions and compared with McCoy's G1 tables, the published
  Ingalls Table I and Miller Table M; the G1 and Ingalls functions also
  reproduce McCoy's Table 6.1. The G2, G5, G6, G7 and G8 tables agree with
  McCoy's Table 6.1 to its printed three decimals.
- The WebAssembly build, called through the JavaScript package, is checked
  against the native build on a set of scenarios covering every input kind;
  results agree to 1e-12 relative.
- Independent review of every numerical change.

## Limitations

- Results are approximate simulations of a physical model. They must be
  verified independently before any real-world use.
- The built-in G2, G5, G6, G7 and G8 tables come from a secondary
  distribution and have not been checked against the original BRL files.
  Other standard drag functions (such as RA4) are not built in; supply your
  own drag table. The built-in drag functions are defined only over the Mach
  ranges of their sources.
- The modified point-mass model keeps only the yaw of repose, not the
  transient yawing motion, and neglects the pitch-damping force and moment;
  the six-degree-of-freedom model (optional feature) includes both, but
  needs a complete set of aerodynamic coefficients and is much slower. It
  models a rigid, symmetric projectile without canted fins or rocket
  motor, and does not accept velocity-banded ballistic coefficients.
  The earth is flat in all models: gravity acts along the vertical at the
  muzzle, whose direction differs from the true local vertical by about
  1.6 × 10⁻⁴ rad per kilometre of horizontal distance; above the
  ellipsoid normal gravity is also inclined to the geodetic normal by
  about 8 × 10⁻⁷ rad per kilometre of height at mid-latitudes, which is not
  modelled either. With constant gravity the atmosphere is evaluated at the
  height above the muzzle's horizontal plane, without the earth's
  curvature; with normal gravity it is evaluated at the true height, but
  the geoid is taken parallel to the ellipsoid over the trajectory, so the
  altitude of the air is off by the change in geoid undulation between the
  muzzle and the projectile, which is not modelled (it can be bounded from a
  geoid model for the site). The wind
  is evaluated at the height above the muzzle's horizontal plane. Normal
  gravity is that of the WGS 84 ellipsoid, without the anomalies of the
  real earth's field.
- Stability factors and the aerodynamic jump come from the linearized
  theory of yawing motion: small yaw and coefficients taken at their
  small-yaw values. The aerodynamic jump needs a gyroscopically stable
  projectile and returns an error otherwise. Canted fins are not modelled.
- Humidity is handled by `SiteAtmosphere`; Army Standard Metro assumes its
  standard 78 % relative humidity. The speed of sound in humid air uses the
  ideal-gas mixture formulation of the standard atmospheres, which omits
  effects of a few parts in 10⁴.
- Truing and uncertainty analysis use linearised (first-order) confidence
  intervals and error budgets; they are accurate when the uncertainties
  are small enough that the impact is nearly linear in the inputs. Monte
  Carlo hit-probability intervals express sampling error only. A sampled
  input outside its valid range ends the analysis with an error; values
  are never clamped.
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
`cargo doc --open`; the TypeScript package documents every export in its
type definitions.
