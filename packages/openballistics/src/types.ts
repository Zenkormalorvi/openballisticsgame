// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Input and result objects. Every number is in SI units: metres, seconds,
// kilograms, radians, kelvin, pascals, m/s, kg/m³ and kg/m². Use the
// `units` helpers to convert from customary units.

/** A `[x, y]` pair. */
export type Pair = readonly [number, number];

/** How a drag table interpolates between its points. */
export type Interpolation =
  /**
   * Piecewise cubic Hermite with shape-preserving slopes (the default):
   * continuous slope, no overshoot.
   */
  | "monotoneCubic"
  /** Straight lines between points. */
  | "linear";

/**
 * A drag model: the zero-yaw drag coefficient as a function of Mach number.
 *
 * - `table`: a C_D-versus-Mach table of `[mach, dragCoefficient]` points
 *   with Mach numbers finite, non-negative and strictly increasing (at
 *   least two points). The table is never extrapolated: a Mach number
 *   outside it is an {@link OutOfRangeError}.
 * - `constant`: the same drag coefficient at every Mach number.
 */
export type DragModel =
  | {
      readonly kind: "table";
      /** `[mach, dragCoefficient]` points. */
      readonly points: readonly Pair[];
      /** Interpolation method; default `"monotoneCubic"`. */
      readonly interpolation?: Interpolation;
    }
  | {
      readonly kind: "constant";
      /** The drag coefficient (dimensionless, finite and non-negative). */
      readonly dragCoefficient: number;
    };

/**
 * A ballistic coefficient C = m / (i d²) referenced to the drag model, in
 * kg/m² (use `units.fromPoundsPerSquareInch` for published lb/in² values).
 * Give exactly one of `value` or `bands`.
 */
export type BallisticCoefficient =
  | {
      /** A single value used at every speed, kg/m². */
      readonly value: number;
      readonly bands?: undefined;
    }
  | {
      readonly value?: undefined;
      /**
       * `[lowerSpeed (m/s), value (kg/m²)]` bands. The first lower speed
       * must be zero and the speeds strictly increasing; each band applies
       * from its lower speed (relative to the air) up to the next band's.
       */
      readonly bands: readonly Pair[];
    };

/**
 * A projectile for the point-mass model: a drag model and either a
 * ballistic coefficient (with an optional mass, used only for energy), or
 * a mass, reference diameter and form factor from which the ballistic
 * coefficient m / (i d²) is computed.
 */
export type Projectile =
  | {
      readonly drag: DragModel;
      readonly ballisticCoefficient: BallisticCoefficient;
      /** Mass, kg. Optional; when given, results include kinetic energy. */
      readonly mass?: number;
      readonly diameter?: undefined;
      readonly formFactor?: undefined;
    }
  | {
      readonly drag: DragModel;
      readonly ballisticCoefficient?: undefined;
      /** Mass, kg. */
      readonly mass: number;
      /** Reference diameter, m. */
      readonly diameter: number;
      /**
       * Form factor relative to the drag model (1 when the drag model is
       * the projectile's own drag curve).
       */
      readonly formFactor: number;
    };

/**
 * An atmosphere model: air density, speed of sound and temperature as
 * functions of altitude. They are evaluated at every step along the path.
 *
 * - `standard`: the U.S. Standard Atmosphere, 1976 (identical to the ICAO
 *   standard atmosphere up to 32 km), valid from −5 km to 80 km.
 * - `site`: measured station conditions at the firing site, with moist-air
 *   density from the CIPM-2007 equation, the standard 6.5 K/km lapse above
 *   the site and hydrostatic pressure. Give exactly one of
 *   `relativeHumidity` or `dewPoint`. Set the shot's `muzzleAltitude` to
 *   the site altitude.
 * - `siteFromDensityAltitude`: a dry site atmosphere whose density equals
 *   the standard density at `densityAltitude`.
 * - `armyStandardMetro`: the Army Standard Metro atmosphere (78 % relative
 *   humidity). With no site fields it is the sea-level standard; with
 *   `temperature` and `pressure` (and optionally `altitude`, default 0) it
 *   is anchored at that site.
 * - `uniform`: the same air at every altitude (an idealised model; density
 *   0 is a vacuum).
 */
export type Atmosphere =
  | { readonly kind: "standard" }
  | {
      readonly kind: "site";
      /** Site altitude above mean sea level, m. */
      readonly altitude: number;
      /** Station (absolute) pressure, Pa. */
      readonly pressure: number;
      /** Air temperature, K. */
      readonly temperature: number;
      /** Relative humidity as a fraction from 0 to 1. */
      readonly relativeHumidity?: number;
      /** Dew-point temperature, K. */
      readonly dewPoint?: number;
      /** Mole fraction of carbon dioxide; default 0.0004. */
      readonly carbonDioxideFraction?: number;
    }
  | {
      readonly kind: "siteFromDensityAltitude";
      /** Site altitude above mean sea level, m. */
      readonly altitude: number;
      /** Density altitude, m. */
      readonly densityAltitude: number;
      /** Air temperature, K. */
      readonly temperature: number;
    }
  | {
      readonly kind: "armyStandardMetro";
      /** Site altitude above mean sea level, m. */
      readonly altitude?: number;
      /** Site air temperature, K. */
      readonly temperature?: number;
      /** Site station pressure, Pa. */
      readonly pressure?: number;
    }
  | {
      readonly kind: "uniform";
      /** Density, kg/m³. */
      readonly density: number;
      /** Speed of sound, m/s. */
      readonly speedOfSound: number;
      /** Temperature, K. */
      readonly temperature: number;
    };

/**
 * A wind that is the same everywhere.
 *
 * - `constant`: components in m/s; omitted components are zero.
 *   `downrange` is positive for a tailwind, `vertical` upward and
 *   `crossrange` to the right looking downrange.
 * - `compass`: a horizontal wind of `speed` (m/s) blowing from
 *   `fromDirection` for a shot toward `shotAzimuth` (radians clockwise from
 *   north).
 * - `clock`: a horizontal wind of `speed` (m/s) blowing from a clock
 *   position: 12 is from the target (a headwind), 3 from the right, 6 from
 *   behind, 9 from the left. Fractional hours are allowed.
 */
export type UniformWind =
  | {
      readonly kind: "constant";
      readonly downrange?: number;
      readonly vertical?: number;
      readonly crossrange?: number;
    }
  | {
      readonly kind: "compass";
      readonly speed: number;
      readonly fromDirection: number;
      readonly shotAzimuth: number;
    }
  | { readonly kind: "clock"; readonly speed: number; readonly hours: number };

/**
 * A wind model: a {@link UniformWind}, or
 *
 * - `rangeSegmented`: `[start (m), wind]` segments of horizontal range from
 *   the muzzle, the first starting at 0; each applies up to the next.
 * - `heightProfile`: `[height above the muzzle (m), wind]` points (at least
 *   two, strictly increasing), linear in height between them. A height
 *   outside the profile is an {@link OutOfRangeError}.
 */
export type Wind =
  | UniformWind
  | {
      readonly kind: "rangeSegmented";
      readonly segments: readonly (readonly [number, UniformWind])[];
    }
  | {
      readonly kind: "heightProfile";
      readonly points: readonly (readonly [number, UniformWind])[];
    };

/**
 * The integration method: classical fourth-order Runge–Kutta.
 *
 * - `adaptive` (the default): step-doubling error control. Omitted
 *   tolerances keep the library defaults (relative 1e-10, position 1e-9 m,
 *   velocity 1e-9 m/s).
 * - `fixed`: a fixed time step in seconds, with no error control.
 */
export type Integrator =
  | {
      readonly kind: "adaptive";
      /** Relative tolerance (dimensionless). */
      readonly relativeTolerance?: number;
      /** Absolute tolerance for position components, m. */
      readonly positionTolerance?: number;
      /** Absolute tolerance for velocity components, m/s. */
      readonly velocityTolerance?: number;
    }
  | {
      readonly kind: "fixed";
      /** Time step, s. */
      readonly step: number;
    };

/**
 * A shot: a projectile fired at a muzzle velocity into an atmosphere, with
 * a sight and bore geometry. Omitted fields take the defaults shown.
 */
export interface Shot {
  readonly projectile: Projectile;
  readonly atmosphere: Atmosphere;
  /** Muzzle velocity, m/s. */
  readonly muzzleVelocity: number;
  /**
   * Bore elevation relative to the line of sight in the rifle's frame,
   * rad, strictly between −π/2 and π/2. Default 0.
   */
  readonly elevation?: number;
  /** Bore windage angle relative to the line of sight, rad (positive right). Default 0. */
  readonly windage?: number;
  /** Height of the sight above the bore axis at the muzzle, m. Default 0. */
  readonly sightHeight?: number;
  /** Lateral offset of the sight from the bore, m (positive right). Default 0. */
  readonly lateralSightOffset?: number;
  /** Angle of the line of sight above the horizontal, rad (positive uphill). Default 0. */
  readonly lineOfSightAngle?: number;
  /** Rotation of the rifle about the line of sight, rad (positive: top to the right). Default 0. */
  readonly cant?: number;
  /** Altitude of the muzzle above mean sea level, m. Default 0. */
  readonly muzzleAltitude?: number;
  /** Magnitude of gravity, m/s² (constant along the path). Default 9.80665. */
  readonly gravity?: number;
  /** The wind. Default: no wind. */
  readonly wind?: Wind;
  /** The integration method. Default: adaptive. */
  readonly integrator?: Integrator;
  /** Maximum number of integration steps. Default 10,000,000. */
  readonly maxSteps?: number;
}

/** One row of a trajectory table. */
export interface TrajectoryPoint {
  /** Distance along the line of sight, m. */
  readonly range: number;
  /** Horizontal distance from the muzzle along the azimuth of fire, m. */
  readonly horizontalRange: number;
  /** Time of flight, s. */
  readonly time: number;
  /** Height above the muzzle, m. */
  readonly height: number;
  /** Height above the line of sight, normal to it, m (positive up). */
  readonly heightAboveLineOfSight: number;
  /** Horizontal deflection from the line of sight, m (positive right). */
  readonly windage: number;
  /** Speed relative to the ground, m/s. */
  readonly velocity: number;
  /** Speed relative to the air, m/s. */
  readonly airspeed: number;
  /** Mach number. */
  readonly mach: number;
  /** Kinetic energy, J; present only when the projectile mass is known. */
  readonly energy?: number;
}

/** The desired point of impact relative to the line of sight, m. */
export interface ZeroOffset {
  /** Height above the line of sight, m. Default 0. */
  readonly height?: number;
  /** Horizontal offset to the right, m. Default 0. */
  readonly windage?: number;
}

/** The bore angles found by {@link zero}, relative to the line of sight. */
export interface ZeroSolution {
  /** Bore elevation, rad. */
  readonly elevation: number;
  /** Bore windage angle, rad. */
  readonly windage: number;
}

/** The lead on a moving target found by {@link lead}. */
export interface Lead {
  /** Windage angle of the bore that hits the moving target, rad. */
  readonly windage: number;
  /** Lead angle (relative to the windage that hits the target at rest), rad. */
  readonly angle: number;
  /** Linear lead: the target's motion during the time of flight, m. */
  readonly distance: number;
  /** Time of flight to the target distance, s. */
  readonly timeOfFlight: number;
}

/** The state of the air at one altitude. */
export interface Air {
  /** Density, kg/m³. */
  readonly density: number;
  /** Speed of sound, m/s. */
  readonly speedOfSound: number;
  /** Temperature, K. */
  readonly temperature: number;
}

/**
 * A user-supplied relation between propellant temperature and muzzle
 * velocity (an empirical relation; interior ballistics is not modelled).
 *
 * - `linear`: V(T) = referenceVelocity + sensitivity × (T −
 *   referenceTemperature), with velocities in m/s, temperatures in K and
 *   the sensitivity in (m/s)/K.
 * - `table`: `[temperature (K), velocity (m/s)]` points, interpolated
 *   linearly and never extrapolated.
 */
export type MuzzleVelocityRelation =
  | {
      readonly kind: "linear";
      readonly referenceVelocity: number;
      readonly referenceTemperature: number;
      readonly sensitivity: number;
    }
  | { readonly kind: "table"; readonly points: readonly Pair[] };
