# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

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
