# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.7.0] - 2026-11-29

### Added

- `drag::G1Drag` (JavaScript `{ kind: "g1" }`): the G1 standard drag
  function, evaluated from all 2947 printed values of Table Ia of War
  Department Document No. 1107, *Exterior Ballistic Tables Based on
  Numerical Integration* (1924), with log G interpolated through every
  printed value by a shape-preserving cubic in ln(v²/100). Defined from 10
  to about 1813.8 m/s (Mach 0.0293 to 5.312); a Mach number outside is
  `Error::MachOutOfRange`. Above 1200 m/s (Mach 3.514) the 1924 values are
  the table authors' extrapolation, used as printed. Agrees with the G1
  column of McCoy's Table 6.1 within 0.00056 from Mach 0.5 to 4.0.
- `drag::G2Drag`, `G5Drag`, `G6Drag`, `G7Drag` and `G8Drag` (JavaScript
  `{ kind: "g2" }`, `"g5"`, `"g6"`, `"g7"`, `"g8"`), experimental: the G2,
  G5, G6, G7 and G8 standard drag functions. The tables are the BRL
  standard drag functions as distributed by JBM Ballistics
  (jbmballistics.com), who state that they obtained them from BRL; they
  have not been checked against the original BRL table files, which are not
  publicly available, and agree with McCoy's Table 6.1 at its 22 Mach
  numbers to its printed three decimals. All points are used as distributed,
  interpolated in Mach number by a shape-preserving cubic. Defined from
  Mach 0 to 5; a Mach number outside is `Error::MachOutOfRange`.

## [0.6.1] - 2026-11-29

### Changed

- With normal gravity (`Shot::with_normal_gravity`, JavaScript
  `normalGravity`) the atmosphere is evaluated at the projectile's true
  height, the muzzle altitude plus its change in height above the WGS 84
  ellipsoid from the muzzle, instead of the muzzle altitude plus its height
  above the muzzle's horizontal plane. The difference is the earth's
  curvature, about x²/2R (0.08 m at 1 km, 0.31 m at 2 km), so the air is
  slightly thinner downrange. Example: a .308 in, 168 grain bullet with a
  linearly interpolated drag table (McCoy's Appendix A zero-yaw curve) at
  2600 ft/s and 14.95 mil elevation, from a muzzle at 45° latitude, 1000 m
  above the ellipsoid and 1000 m above sea level, fired toward azimuth 30°
  in the standard atmosphere: the remaining velocity rises by 2.9e-4 m/s
  (9.2e-7 relative) at 1000 m and by 1.4e-3 m/s (6.3e-6 relative) at
  2000 m, and the height of the path by 0.015 mm and 0.36 mm. Shots with
  constant gravity are unchanged. The wind is still evaluated at the height
  above the muzzle's horizontal plane. The geoid is taken parallel to the
  ellipsoid over the trajectory; the change in geoid undulation between the
  muzzle and the projectile is not modelled.

## [0.6.0] - 2026-11-29

### Added

- `Error::WindBoundarySliding` (JavaScript kind `WindBoundarySliding`, a
  `TrajectoryError` with `horizontalRange` and `time`): returned when the
  projectile has exactly zero horizontal speed on a wind discontinuity and
  the wind on each side pushes it toward the other, so that it would slide
  along the discontinuity, a motion a piecewise wind does not define. It is
  also returned when the projectile reaches a discontinuity at a horizontal
  speed that the wind beyond stops within about 1e-13 m while the wind
  behind pushes it back, instead of following that oscillation with ever
  shorter steps.
- `trajectory::MIN_WIND_DISCONTINUITY_SPACING` (1e-9 m), the closest
  spacing of wind discontinuities the solver resolves reliably.

### Changed

- `RangeSegmentedWind::new` (and the JavaScript `rangeSegmented` wind)
  refuses segment starts less than 1e-9 m apart with `InvalidParameter`.
- A wind model whose `next_discontinuity` is not strictly greater than its
  argument (or `previous_discontinuity` not strictly less) now makes the
  trajectory return `InvalidParameter` instead of looping without end.

### Fixed

- Range-segmented and other discontinuous winds: a step that starts with
  exactly zero horizontal speed (a bore vertical in horizontal range, or a
  turning point) now finds the wind boundary its horizontal motion reaches,
  taking the direction from the horizontal acceleration, or from the step's
  own displacement when that is zero too. Such a step previously used the
  wind of the interval it started in beyond the boundary. On a boundary,
  the interval to continue in is chosen from the winds on both sides.
- A sign change of the horizontal speed within a step is no longer missed
  when the speed at the start of the step is so small that its product with
  the speed at the end underflows to zero, which could leave a projectile
  oscillating about a wind boundary in the wrong interval or end the
  computation with `TooManySteps`. Ordinary trajectories are unchanged.
- A projectile oscillating about a wind discontinuity: the point where its
  horizontal speed reverses is now set to exactly zero speed, and a
  discontinuity is landed on to within 1e-13 of the distance still to go
  rather than 1e-13 m, so oscillations with sub-nanometre excursions are no
  longer pumped up by landing errors until they cross a neighbouring
  discontinuity. Other results with wind discontinuities may change by
  amounts of the order of the integration and event tolerances (about
  1e-12 relative), because the tighter landing changes the adaptive step
  sequence.

## [0.5.0] - 2026-11-29

### Added

- `drag::IngallsDrag`: the Ingalls (Mayevski–Zaboudski) drag function,
  evaluated from the seven-zone retardation law of Ingalls' Ballistic
  Tables (Artillery Circular M, 1917) with the Army Standard Metro density
  0.075126 lb/ft³ and speed of sound 1120.27 ft/s, for Mach 0 to
  3600/1120.27.
- `drag::SmallSphereDrag`: D. G. Miller's drag function for spheres 0.3 to
  1 in. in diameter (UCRL-52755, 1979, Table 1), for Mach 1/1120.27 to
  4481.1/1120.27.
- The JavaScript package accepts the drag models `{ kind: "ingalls" }` and
  `{ kind: "smallSphere" }`.

### Changed

- The message of `Error::MachOutOfRange` now refers to the drag model's
  range rather than a drag table's, since analytic models report it too.

## [0.4.0] - 2026-11-29

### Added

- `gravity` module: `normal_gravity` (the WGS 84 normal gravity at a
  geodetic latitude and ellipsoidal height, from the closed expressions of
  NIMA TR8350.2) and `NormalGravity`, set with `Shot::with_normal_gravity`,
  which evaluates the magnitude of gravity at the projectile's position in
  every trajectory model. `Error::GravityHeightOutOfRange` for heights
  outside −1 km to 100 km. The JavaScript package adds `normalGravity`, the
  shot field `normalGravity` and the error kind `GravityHeightOutOfRange`.
- `estimation` module: `estimate_drag` estimates the zero-yaw drag
  coefficient and its components from a `ProjectileGeometry`, by McCoy's
  MC DRAG method (BRL Technical Report ARBRL-TR-02293), returning a
  `DragEstimate` with `DragComponents`, `DragEstimateWarning`s and
  `drag_table` for use in a trajectory; `REPORT_MACH_NUMBERS`,
  `MAX_THICKNESS_RATIO`, `MIN_REYNOLDS_NUMBER`;
  `Error::DragEstimateMachUnverified` for Mach numbers in the band from 1
  to 1 + 0.37 τ^1.85 where the method's head drag could not be verified,
  and `Error::DragTableSpansUnverifiedBand` when a table would interpolate
  across that band (`drag_table_interpolating_unverified_band` does so
  explicitly). The JavaScript package adds `estimateDrag`,
  `estimatedDragTable`, `unverifiedMachBand`, `REPORT_MACH_NUMBERS` and the
  error kinds `DragEstimateMachUnverified` and
  `DragTableSpansUnverifiedBand`.

## [0.3.0] - 2026-11-29

### Added

- `truing` module (experimental): `Truing` fits the muzzle velocity, a
  ballistic-coefficient scale factor and drag corrections at Mach knots to
  `Observation`s (height, windage, velocity, time of flight) of one or more
  `Configuration`s by Levenberg–Marquardt least squares, returning a
  `TruingResult` with typed `ParameterEstimate`s (estimate, standard error,
  confidence interval) and the correlation matrix; `ObservationUncertainty::RelativeOnly`
  estimates the uncertainty scale and uses Student-t intervals;
  `ballistic_coefficient_from_velocities` fits two measured velocities.
- `uncertainty` module (experimental): `UncertaintyAnalysis` with
  `monte_carlo` (impacts, mean, covariance, percentiles, hit probability
  with Clopper–Pearson and Wilson intervals), `sensitivities`,
  `error_budget` and `nominal_impact` (sensitivities as the impact change
  per standard deviation with elasticities, variances as `Area`), over
  `UncertainInputs` with normal
  or uniform `Distribution`s, for circular or rectangular `Target`s. Random
  numbers come from any caller-supplied `RandomSource` (any
  `FnMut() -> u64`); no generator is bundled.
- `statistics` module (experimental): normal and Student-t distribution
  functions and quantiles, the regularized incomplete beta function and
  its quantile, Clopper–Pearson and Wilson intervals, uniform and normal
  deviates.
- `drag::CorrectedDrag`, a drag model times a correction factor linear in
  Mach number between knots; `DragModel` for references to drag models.
- `BallisticCoefficient::scaled` and `bands`; `Shot::muzzle_velocity` and
  `Shot::cant`.
- `units::Area` (square metres, square centimetres, square inches).
- Errors `SpecialFunctionNotConverged`, `ParametersNotIdentifiable`,
  `FitNotConverged` and `DragCorrectionOutOfRange`.
- In the JavaScript package: `fitTruing`,
  `ballisticCoefficientFromVelocities`, `monteCarlo` (seeded ChaCha20),
  `sensitivities`, `errorBudget` and `nominalImpact`, and the new error
  kinds.
- Examples `truing` and `hit_probability`.

## [0.2.0] - 2026-11-29

### Added

- Six-degree-of-freedom rigid-body model behind the new Cargo feature
  `six-dof`: `trajectory::Model::SixDegreesOfFreedom` and
  `trajectory::SixDofLaunch` (initial pitch, yaw and transverse angular
  velocities); `TrajectoryPoint::angle_of_attack`,
  `angle_of_attack_vertical`, `angle_of_attack_horizontal`, `axis`,
  `angular_velocity` and `axis_length_error`;
  `AdaptiveTolerances::with_axis` and `with_angular_momentum`, with their
  getters.
- `SpinProperties::with_pitch_damping_force` and `pitch_damping_force`
  (the coefficient sum C_Nq + C_Nα̇).
- In the JavaScript package (which always includes the
  six-degree-of-freedom model): the `sixDegreesOfFreedom` model kind, the
  `pitchDampingForce` spin property, the `axisTolerance` and
  `angularMomentumTolerance` integrator settings, and the `angleOfAttack`,
  `angleOfAttackVertical`, `angleOfAttackHorizontal`, `axis`,
  `angularVelocity` and `axisLengthError` results.
- Modified point-mass model: `trajectory::Model` (`PointMass`, the
  default, and `ModifiedPointMass`), `trajectory::YawOfRepose`
  (`LieskeReiter`, the default, `Classical` and `Bradley`) and
  `Shot::with_model`, `Shot::with_yaw_of_repose_limit` (default 5°);
  `TrajectoryPoint::yaw_of_repose`,
  `yaw_of_repose_vertical` and `yaw_of_repose_horizontal`. Spin drift is
  the windage of the modified point-mass solution. With the earth's
  rotation, the yaw-of-repose balance uses the inertial rate of turn of the
  flight path and the inertial spin (an earlier unreleased form doubled the
  earth-rotation coupling, about 0.04 in at 1000 yd for a .308 bullet
  fired east on the equator).
- `SpinProperties::with_magnus_force`, `with_yaw_drag`,
  `with_overturning_moment_yaw_term` and
  `with_yaw_dependent_magnus_moment`, with their getters;
  `stability::YawCoefficientTable` (a coefficient versus Mach number and
  total angle of attack); `AerodynamicCoefficients::magnus_force`.
- Error variants `YawOutOfRange`, `YawOfReposeNotConverged` and
  `YawOfReposeTooLarge`.
- In the JavaScript package: the `model` shot field, the `magnusForce`,
  `yawDrag`, `overturningMomentYawTerm` and `yawDependentMagnusMoment`
  spin properties, the optional `magnusForce` coefficient, the
  `yawOfRepose`, `yawOfReposeVertical` and `yawOfReposeHorizontal`
  results, the `yawOfReposeLimit` shot field, and the `YawOutOfRange`,
  `YawOfReposeNotConverged` and `YawOfReposeTooLarge` error kinds.

- JavaScript and TypeScript package `openballistics` (in
  `packages/openballistics`) over a WebAssembly build of the library:
  `init`, `trajectory`, `zero`, `zeroRanges`, `lead`, `airAt`,
  `dragCoefficient`, `convertBallisticCoefficient`, `muzzleVelocityAt`,
  `units` conversion helpers, `VERSION`, and typed error classes.
- WebAssembly bindings crate `openballistics-wasm` (not published).
- Example program `export_reference` and TypeScript examples for Node and
  a browser bundle.
- Earth rotation: `effects::EarthRotation` (latitude and azimuth of the
  line of sight)
  and `Shot::with_earth_rotation`, adding the Coriolis acceleration with the
  full rotation vector (ω from WGS 84).
- Spin and stability: the `stability` module with `CoefficientTable`,
  `Twist`, `SpinProperties`, `AerodynamicCoefficients`,
  `StabilityParameters`, `LinearStability` (gyroscopic and dynamic
  stability factors, exact and first-order epicyclic modes, dynamic
  stability criterion), `EpicyclicMode` and `linear_stability`;
  `Projectile::with_spin`; `TrajectoryPoint::spin_rate`,
  `gyroscopic_stability` and `dynamic_stability`, with the spin rate
  integrated along the path.
- Aerodynamic jump due to the wind at the muzzle:
  `effects::aerodynamic_jump`, `MuzzleConditions`, `AerodynamicJump` and
  `Shot::with_aerodynamic_jump`.
- `MuzzleConditions`, `AerodynamicCoefficients`, `StabilityParameters`,
  `AerodynamicJump` and `EpicyclicMode` are `#[non_exhaustive]`; build the
  inputs with `MuzzleConditions::new` or `Default` and their `with_*`
  methods.
- The reported stability factors are absent (`None`) at points where a
  coefficient table used only for them does not cover the Mach number
  (tables are never extrapolated), where C_Mα is zero (S_g) or where the
  damping term H is zero (S_d). The spin damping table must cover the
  whole flight.
- `MomentOfInertia` and `AngularVelocity` unit types.
- Error variants `InvalidCoefficientTable`, `MissingProjectileData` and
  `GyroscopicallyUnstable`.
- In the JavaScript package: `earthRotation`, `aerodynamicJump` and
  `projectile.spin` shot fields, `spinRate`, `gyroscopicStability` and
  `dynamicStability` results, `linearStability`,
  `linearStabilityFromParameters` and `aerodynamicJump` functions, and unit
  helpers for moments of inertia and revolutions per minute.

### Changed

- Zeroing and lead now stop when the miss is within max(1e-9 m, 1e-9 × distance) (about 1e-9 rad) instead of a fixed 1e-9 m, so they converge at the default integrator's resolution at long range. Zero-range search is unchanged.

- Breaking: `Integrator::AdaptiveRungeKutta4` now holds an
  `AdaptiveTolerances` value (`Integrator::AdaptiveRungeKutta4(tolerances)`)
  instead of named fields. Build it with `AdaptiveTolerances::default()`
  and `with_relative`, `with_position`, `with_velocity` and `with_spin`
  (the new absolute tolerance for the spin rate, default 1e-9 rad/s); read
  it with `relative`, `position`, `velocity` and `spin`. The struct is
  `#[non_exhaustive]`, so later tolerances can be added without breaking
  callers. The defaults are unchanged, and results without spin properties
  are unchanged. With the `serde` feature, the serialized form of the
  adaptive integrator changes accordingly (a nested tolerances object);
  missing tolerance fields take their default values.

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
