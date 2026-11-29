# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- JavaScript and TypeScript package `openballistics` (in
  `packages/openballistics`) over a WebAssembly build of the library:
  `init`, `trajectory`, `zero`, `zeroRanges`, `lead`, `airAt`,
  `dragCoefficient`, `convertBallisticCoefficient`, `muzzleVelocityAt`,
  `units` conversion helpers, `VERSION`, and typed error classes.
- WebAssembly bindings crate `openballistics-wasm` (not published).
- Example program `export_reference` and TypeScript examples for Node and
  a browser bundle.

## [0.1.0] - 2026-11-29

### Added

- `units` module: length, velocity, mass, time, angle (including MOA,
  milliradians and NATO mils), temperature, pressure, density, acceleration
  and areal density types that store SI values and convert exactly to
  customary units.
- `drag` module: the `DragModel` trait, `ConstantDrag`, and `DragTable` for
  tabulated C_D-versus-Mach curves with shape-preserving monotone cubic
  (default) or linear interpolation. Tables are validated and never
  extrapolated.
- `Error` type for fallible operations.
- `atmosphere` module: the `Atmosphere` trait, `StandardAtmosphere` (U.S.
  Standard Atmosphere, 1976), `ArmyStandardMetro` (site anchored) and
  `UniformAtmosphere`.
- `SiteAtmosphere`: site conditions (station pressure, temperature,
  relative humidity or dew point, CO₂ fraction) with CIPM-2007 moist-air
  density, a standard temperature lapse and hydrostatic pressure above the
  site; construction from a density altitude.
- `trajectory` module: point-mass trajectories with drag, gravity and
  constant wind; adaptive or fixed-step fourth-order Runge–Kutta; exact
  output at requested ranges; ballistic coefficients with velocity bands;
  ballistic coefficient conversion between drag references.
- `Energy` unit type.
- Example program `pistol_trajectory`.
- Shot geometry: line-of-sight angle (inclined fire), cant, lateral sight
  offset and bore windage angle (`Shot::with_line_of_sight_angle`,
  `with_cant`, `with_lateral_sight_offset`, `with_windage`). Elevation and
  sight height are measured from the line of sight and turn with the cant.
- `TrajectoryPoint::horizontal_range`; `range` is the distance along the
  line of sight (equal to the horizontal range for a level line of sight).
- Zeroing: `Shot::zero` (bore elevation and windage that hit a point,
  `ZeroOffset`, `ZeroSolution`) and `Shot::zero_ranges` (where the path
  crosses the line of sight).
- Wind models: the `WindModel` trait (wind, its rate of change along the
  path, and its discontinuities in range), `RangeSegmentedWind` (crossed in
  either direction),
  `HeightProfileWind`, `WindRate`, and `Wind::from_compass` and
  `Wind::from_clock`. `Shot::with_wind` accepts any wind model.
- Moving-target lead: `Shot::lead` and `Lead`.
- `MuzzleVelocity` (muzzle velocity from propellant temperature, linear or
  tabulated) and the `TemperatureSensitivity` unit type.
- Error variants `ZeroNotConverged`, `LeadNotConverged`,
  `WindHeightOutOfRange` and `TemperatureOutOfRange`.
