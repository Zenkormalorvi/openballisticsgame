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
 * - `g1`: the G1 standard drag function (Projectile Type 1, the Gâvre
 *   function), for the usual G1 ballistic coefficient. Evaluated from all
 *   2947 printed values of Table Ia, "Log G(v)", of the US Army Ordnance
 *   Department's *Exterior Ballistic Tables Based on Numerical Integration*,
 *   Vol. I, War Department Document No. 1107 (1924), with log G interpolated
 *   by a shape-preserving cubic in ln(v²/100) (continuous slope), the speed
 *   of sound 1120.27 ft/s and the standard density 1.2034 kg/m³. Agrees with
 *   the G1 column of McCoy's Table 6.1 within 0.00056 from Mach 0.5 to 4.0.
 *   Defined from Mach 10/341.458… ≈ 0.0293 to ≈ 5.312 (v from 10 to about
 *   1813.8 m/s); above 1200 m/s (Mach 3.514) the 1924 values are the table
 *   authors' extrapolation, used as printed. Above Mach 0.207 it differs from
 *   linear interpolation by at most 6.6e-5 relative, within the rounding of
 *   the printed values.
 * - `g2`, `g5`, `g6`, `g7`, `g8` (experimental): the G2, G5, G6, G7 and G8
 *   standard drag functions (Projectile Types 2, 5, 6, 7 and 8), for
 *   ballistic coefficients referenced to them. The tables are the BRL
 *   standard drag functions as distributed by JBM Ballistics
 *   (jbmballistics.com), who state that they obtained them from BRL; they
 *   have not been checked against the original BRL table files, which are
 *   not publicly available. They agree with McCoy's Table 6.1 at its 22
 *   Mach numbers to its printed three decimals. All points are used as
 *   distributed (85, 76, 79, 84 and 78 points, C_D to four decimals),
 *   interpolated in Mach number by a shape-preserving cubic (continuous
 *   slope). Defined from Mach 0 to 5. May change if the BRL tables become
 *   available.
 * - `ingalls`: the Ingalls drag function, the drag of the standard
 *   projectile of the Ingalls ballistic tables (J. M. Ingalls, *Ingalls'
 *   Ballistic Tables*, Artillery Circular M, revised 1917, p. IV), from its
 *   seven-zone retardation law R = A vⁿ with the Army Standard Metro density
 *   0.075126 lb/ft³ and speed of sound 1120.27 ft/s printed by D. G. Miller
 *   (UCRL-52755). The circular states no density; Miller also quotes
 *   0.075283 lb/ft³ as the Ingalls standard density, which would miss
 *   McCoy's Table 6.1 by up to 0.0016, whereas the Standard Metro values
 *   reproduce it to three decimals up to Mach 3.0. Applied in Mach
 *   similarity. Defined from Mach 0 to 3600/1120.27 ≈ 3.2135;
 *   discontinuous by up to 0.46 % at the zone boundaries, as printed.
 * - `smallSphere`: D. G. Miller's drag function for spheres 0.3 to
 *   1 in. in diameter (UCRL-52755, 1979, Table 1), ten linear segments
 *   C_D = a + b v. Defined from Mach 1/1120.27 to 4481.1/1120.27 ≈ 4.0.
 *   Not the same function as McCoy's G_SP.
 *
 * Outside a model's Mach range the drag coefficient is an
 * {@link OutOfRangeError}.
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
    }
  | { readonly kind: "g1" }
  | { readonly kind: "g2" }
  | { readonly kind: "g5" }
  | { readonly kind: "g6" }
  | { readonly kind: "g7" }
  | { readonly kind: "g8" }
  | { readonly kind: "ingalls" }
  | { readonly kind: "smallSphere" };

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
 * A tabulated aerodynamic coefficient versus Mach number: `[mach,
 * coefficient]` points with Mach numbers finite, non-negative and strictly
 * increasing (at least two points). Values may have either sign. The table
 * is never extrapolated: a Mach number outside it is an
 * {@link OutOfRangeError}.
 */
export interface CoefficientTable {
  /** `[mach, coefficient]` points. */
  readonly points: readonly Pair[];
  /** Interpolation method; default `"monotoneCubic"`. */
  readonly interpolation?: Interpolation;
}

/**
 * A coefficient tabulated against Mach number and total angle of attack
 * α_t, such as the Magnus moment coefficient C_Mpα(M, α_t²) of McCoy Ch. 9,
 * Appendix A. One row per Mach number (finite, non-negative, strictly
 * increasing, at least two rows); each row has `[α_t (rad), coefficient]`
 * points, at least two, the first at α_t = 0, strictly increasing and at
 * most π/2. Linear in α_t² within a row and linear in Mach between rows;
 * never extrapolated (an {@link OutOfRangeError}).
 */
export interface YawCoefficientTable {
  readonly rows: readonly {
    /** Mach number. */
    readonly mach: number;
    /** `[totalAngleOfAttack (rad), coefficient]` points. */
    readonly points: readonly Pair[];
  }[];
}

/** A rifling twist: barrel length per turn and direction. */
export interface Twist {
  /** Length of barrel per turn, m. */
  readonly length: number;
  /** `"right"` (clockwise seen from behind) or `"left"`. */
  readonly direction: "right" | "left";
}

/**
 * The physical properties and aerodynamic coefficients of a spinning
 * projectile, for the spin rate and stability factors reported along the
 * path and for the aerodynamic jump (R. L. McCoy, *Modern Exterior
 * Ballistics*, Ch. 10 and 12). Coefficients follow the aeroballistic
 * convention: `overturningMoment` positive when destabilizing,
 * `pitchDamping` (C_Mq + C_Mα̇) negative when it damps.
 *
 * Each calculation needs some of the tables: spin decay `spinDamping`;
 * gyroscopic stability also `overturningMoment`; dynamic stability
 * `liftForce`, `pitchDamping` and `magnusMoment`; aerodynamic jump
 * `liftForce` and `overturningMoment`; the modified point-mass model
 * (see {@link Model}) `spinDamping`, `liftForce` and `overturningMoment`,
 * plus `magnusForce` for the `lieskeReiter` and `bradley` yaw of repose and
 * `magnusMoment` (or `yawDependentMagnusMoment`) for `lieskeReiter`. The
 * yaw dependence of drag, overturning moment and Magnus moment is optional.
 * The six-degree-of-freedom model needs `spinDamping`, `liftForce`,
 * `magnusForce`, `pitchDampingForce`, `yawDrag`, `overturningMoment`,
 * `overturningMomentYawTerm`, `pitchDamping` and `magnusMoment` (or
 * `yawDependentMagnusMoment`); a table of zeros neglects a term.
 *
 * Tables should span the flight's Mach numbers and are never
 * extrapolated. `spinDamping` enters the integrated state, so a flight
 * that leaves it fails with an {@link OutOfRangeError}; where another table
 * does not cover the Mach number, the stability factor it feeds is simply
 * absent at that point.
 */
export interface SpinProperties {
  /** Mass, kg. */
  readonly mass: number;
  /** Reference diameter, m. */
  readonly diameter: number;
  /** Axial moment of inertia I_x, kg·m². */
  readonly axialMomentOfInertia: number;
  /** Transverse moment of inertia I_y, kg·m². */
  readonly transverseMomentOfInertia: number;
  /** The rifling twist. */
  readonly twist: Twist;
  /** Spin damping moment coefficient C_lp. */
  readonly spinDamping?: CoefficientTable;
  /** Overturning moment coefficient C_Mα. */
  readonly overturningMoment?: CoefficientTable;
  /** Lift force coefficient C_Lα. */
  readonly liftForce?: CoefficientTable;
  /** Pitch damping moment coefficient sum C_Mq + C_Mα̇. */
  readonly pitchDamping?: CoefficientTable;
  /** Magnus moment coefficient C_Mpα (zero-yaw). */
  readonly magnusMoment?: CoefficientTable;
  /** Magnus force coefficient C_Npα (modified point-mass model). */
  readonly magnusForce?: CoefficientTable;
  /**
   * Yaw drag coefficient C_Dδ²: the drag coefficient at a total angle of
   * attack α_t is C_D0 + C_Dδ² sin²α_t (modified point-mass model).
   */
  readonly yawDrag?: CoefficientTable;
  /**
   * Yaw term C_Mα2 of the overturning moment: C_Mα = C_Mα0 + C_Mα2 sin²α_t
   * (modified point-mass model).
   */
  readonly overturningMomentYawTerm?: CoefficientTable;
  /**
   * Magnus moment coefficient versus Mach number and total angle of attack;
   * used by the modified point-mass model in place of `magnusMoment`.
   */
  readonly yawDependentMagnusMoment?: YawCoefficientTable;
  /**
   * Pitch damping force coefficient sum C_Nq + C_Nα̇ (six-degree-of-freedom
   * model, which requires it; a table of zeros neglects it).
   */
  readonly pitchDampingForce?: CoefficientTable;
}

/**
 * A projectile for the point-mass model: a drag model and either a
 * ballistic coefficient (with an optional mass, used only for energy), or
 * a mass, reference diameter and form factor from which the ballistic
 * coefficient m / (i d²) is computed. Optionally its spin properties.
 */
export type Projectile =
  | {
      readonly drag: DragModel;
      readonly ballisticCoefficient: BallisticCoefficient;
      /** Mass, kg. Optional; when given, results include kinetic energy. */
      readonly mass?: number;
      readonly diameter?: undefined;
      readonly formFactor?: undefined;
      /** Spin properties, for spin, stability and aerodynamic jump. */
      readonly spin?: SpinProperties;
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
      /** Spin properties, for spin, stability and aerodynamic jump. */
      readonly spin?: SpinProperties;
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
 *   the muzzle, the first starting at 0, the others each at least 1e-9 m
 *   beyond the previous; each applies up to the next.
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
 *   velocity 1e-9 m/s, spin rate 1e-9 rad/s).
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
      /** Absolute tolerance for the spin rate, rad/s. */
      readonly spinTolerance?: number;
      /**
       * Absolute tolerance for the axis vector components of the
       * six-degree-of-freedom model (dimensionless). Default 1e-10.
       */
      readonly axisTolerance?: number;
      /**
       * Absolute tolerance for the components of the angular momentum
       * divided by the transverse moment of inertia, H/I_y, of the
       * six-degree-of-freedom model, rad/s. Default 1e-9.
       */
      readonly angularMomentumTolerance?: number;
    }
  | {
      readonly kind: "fixed";
      /** Time step, s. */
      readonly step: number;
    };

/**
 * The formula for the yaw of repose of the modified point-mass model
 * (R. L. McCoy, *Modern Exterior Ballistics*, §9.7):
 *
 * - `lieskeReiter` (default): (9.56), with the Magnus force and moment,
 *   solved self-consistently with the equations of motion.
 * - `classical`: (9.57), without the Magnus force or moment.
 * - `bradley`: (9.61), the closed form with the Magnus force and without the
 *   Magnus moment.
 */
export type YawOfRepose = "lieskeReiter" | "classical" | "bradley";

/**
 * The trajectory model.
 *
 * - `pointMass` (default): drag and gravity on a point mass (McCoy Ch. 8); no
 *   spin drift.
 * - `modifiedPointMass`: adds the lift, Magnus force and yaw drag due to the
 *   yaw of repose (McCoy §9.7), so spin drift appears in `windage`. Needs
 *   `projectile.spin` with the tables listed under {@link SpinProperties}.
 *   It neglects the transient yawing motion, needs a gyroscopically
 *   stable projectile and assumes a small yaw of repose (see
 *   `yawOfReposeLimit`).
 * - `sixDegreesOfFreedom`: the rigid-body model of McCoy §9.1–9.3 (research
 *   mode): the axis direction and angular momentum are integrated with the
 *   position and velocity under the full force and moment system, so the
 *   yawing motion after launch, the yaw of repose, coning, spin drift and
 *   aerodynamic jump all follow from the motion. Needs `projectile.spin`
 *   with the tables listed under {@link SpinProperties}, a single
 *   ballistic coefficient (no bands) and `aerodynamicJump` off. Much
 *   slower than the other models.
 */
export type Model =
  | { readonly kind: "pointMass" }
  | {
      readonly kind: "modifiedPointMass";
      /** Default `"lieskeReiter"`. */
      readonly yawOfRepose?: YawOfRepose;
    }
  | {
      readonly kind: "sixDegreesOfFreedom";
      /**
       * Initial pitch of the axis above the bore, rad (vertical sense of
       * the earth frame), strictly between −π/2 and π/2. Default 0.
       */
      readonly pitch?: number;
      /**
       * Initial yaw of the axis to the right of the bore, rad (horizontal
       * sense of the earth frame), strictly between −π/2 and π/2. Default 0.
       */
      readonly yaw?: number;
      /**
       * Initial angular velocity about the upward axis perpendicular to the
       * projectile's axis, rad/s; positive turns the nose to the left
       * (McCoy's ω_y0). Default 0.
       */
      readonly angularVelocityAboutY?: number;
      /**
       * Initial angular velocity about the horizontal rightward axis, rad/s;
       * positive turns the nose up (McCoy's ω_z0). Default 0.
       */
      readonly angularVelocityAboutZ?: number;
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
  /**
   * Altitude of the muzzle above mean sea level, m. Default 0. The
   * atmosphere is evaluated at this altitude plus the height above the
   * muzzle's horizontal plane, or with `normalGravity` plus the change in
   * height above the ellipsoid, which includes the earth's curvature.
   */
  readonly muzzleAltitude?: number;
  /**
   * Magnitude of gravity, m/s², constant along the path. Default 9.80665.
   * It should be the local effective gravity (including the centrifugal
   * acceleration of the earth's rotation). Not together with
   * `normalGravity`.
   */
  readonly gravity?: number;
  /**
   * WGS 84 normal gravity evaluated at the projectile's position at every
   * step, instead of a constant magnitude. Not together with `gravity`.
   * Default: off (constant gravity).
   */
  readonly normalGravity?: NormalGravity;
  /** The wind. Default: no wind. */
  readonly wind?: Wind;
  /** The integration method. Default: adaptive. */
  readonly integrator?: Integrator;
  /** Maximum number of integration steps. Default 10,000,000. */
  readonly maxSteps?: number;
  /**
   * The rotation of the earth: adds the Coriolis acceleration −2 Ω × V with
   * the full rotation vector (McCoy (8.27)). Default: off.
   */
  readonly earthRotation?: EarthRotation;
  /**
   * Turns the launch direction by the aerodynamic jump due to the wind at
   * the muzzle (see {@link aerodynamicJump}). Needs `projectile.spin` with
   * `liftForce` and `overturningMoment`. Default false.
   */
  readonly aerodynamicJump?: boolean;
  /** The trajectory model. Default `{ kind: "pointMass" }`. */
  readonly model?: Model;
  /**
   * The largest yaw of repose the modified point-mass model accepts, rad,
   * strictly between 0 and π/2. Default 5° (0.0873 rad): the model takes
   * cos α_t as 1 and the lift and Magnus force as linear in the yaw. A larger
   * yaw of repose is an {@link OutOfRangeError} of kind `YawOfReposeTooLarge`.
   */
  readonly yawOfReposeLimit?: number;
}

/**
 * The firing point's latitude and the azimuth of the line of sight, for the rotation of
 * the earth. The earth's angular velocity is ω = 7.292115e-5 rad/s
 * (WGS 84).
 */
export interface EarthRotation {
  /** Latitude, rad (positive north, −π/2 to π/2). */
  readonly latitude: number;
  /**
   * Azimuth of the line of sight (its horizontal projection), rad
   * clockwise from true north.
   */
  readonly azimuth: number;
}

/**
 * WGS 84 normal gravity along the trajectory (NIMA TR8350.2, 3rd ed. with
 * Amendment 1, (4-5)–(4-15)): the gravity of the rotating level
 * ellipsoid, including the centrifugal acceleration of the earth's
 * rotation. Its magnitude is evaluated at the projectile's true position
 * (from the muzzle's latitude and height and the azimuth of fire); its
 * direction stays along the vertical at the muzzle (the turning of the
 * vertical with the earth's curvature, about 1.6e-4 rad per km of
 * horizontal distance, and the inclination of normal gravity to the
 * geodetic normal above the ellipsoid, about 8e-7 rad per km of height at
 * mid-latitudes, are not modelled). The atmosphere is then evaluated at
 * the projectile's true height: `muzzleAltitude` plus its change in height
 * above the ellipsoid from the muzzle, which includes the earth's
 * curvature. The geoid is taken parallel to the ellipsoid over the path,
 * so that altitude is off by the change in geoid undulation between the
 * muzzle and the projectile, which is not modelled (it can be bounded from
 * a geoid model for the site). The wind is still evaluated at the height
 * above the muzzle's horizontal plane. Every point of the
 * path must lie between −1 km and 100 km above the ellipsoid, or the
 * trajectory throws an {@link OutOfRangeError} of kind
 * `GravityHeightOutOfRange`.
 */
export interface NormalGravity {
  /** Geodetic latitude of the muzzle, rad (positive north, −π/2 to π/2). */
  readonly latitude: number;
  /**
   * Height of the muzzle above the WGS 84 ellipsoid, m (−1000 to 100000).
   * This is the height a GNSS receiver reports, not the altitude above
   * mean sea level used by the atmosphere (`muzzleAltitude`); the two
   * differ by the geoid undulation, up to about ±100 m.
   */
  readonly ellipsoidalHeight: number;
  /**
   * Azimuth of fire (the line of sight's horizontal projection), rad
   * clockwise from true north. The same convention as
   * {@link EarthRotation}.
   */
  readonly azimuth: number;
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
  /** Spin rate, rad/s; present when `projectile.spin` has `spinDamping`. */
  readonly spinRate?: number;
  /**
   * Gyroscopic stability factor S_g = P²/(4M) (McCoy (10.85)); negative for
   * a statically stable projectile (C_Mα < 0). Present when the spin rate
   * is integrated and `overturningMoment` covers this Mach number with a
   * nonzero value (not in a vacuum).
   */
  readonly gyroscopicStability?: number;
  /**
   * Dynamic stability factor S_d = 2T/H (McCoy (10.107)); present when
   * `liftForce`, `pitchDamping` and `magnusMoment` cover this Mach number
   * and H is nonzero (not in a vacuum).
   */
  readonly dynamicStability?: number;
  /**
   * Yaw of repose: the total angle of attack α_t between the axis and the
   * velocity relative to the air, rad. Present with the modified point-mass
   * model (not in a vacuum).
   */
  readonly yawOfRepose?: number;
  /**
   * Vertical component of the yaw of repose (nose above the air-relative
   * velocity positive), rad: the angle whose sine is the component of the
   * yaw vector along the upward normal to the air-relative velocity. Absent
   * when that velocity is vertical.
   */
  readonly yawOfReposeVertical?: number;
  /**
   * Horizontal component of the yaw of repose (nose to the right positive),
   * rad, defined like `yawOfReposeVertical`.
   */
  readonly yawOfReposeHorizontal?: number;
  /**
   * Total angle of attack α_t between the axis and the velocity relative to
   * the air, rad. Present with the six-degree-of-freedom model.
   */
  readonly angleOfAttack?: number;
  /**
   * Vertical component of the angle of attack (McCoy's pitch α, nose up
   * positive), rad, defined like `yawOfReposeVertical`.
   */
  readonly angleOfAttackVertical?: number;
  /**
   * Horizontal component of the angle of attack (McCoy's yaw β, nose right
   * positive), rad, defined like `yawOfReposeVertical`.
   */
  readonly angleOfAttackHorizontal?: number;
  /**
   * Unit vector along the projectile's axis (tail to nose), components
   * (downrange, up, right). Present with the six-degree-of-freedom model.
   */
  readonly axis?: readonly [number, number, number];
  /**
   * Angular velocity of the projectile relative to the earth frame,
   * components (downrange, up, right), rad/s. Present with the
   * six-degree-of-freedom model.
   */
  readonly angularVelocity?: readonly [number, number, number];
  /**
   * Largest departure |x·x − 1| of the integrated axis vector from unit
   * length up to this point (an integration accuracy check). Present with
   * the six-degree-of-freedom model.
   */
  readonly axisLengthError?: number;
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

/** Aerodynamic coefficients at one Mach number (dimensionless). */
export interface AerodynamicCoefficients {
  /** Drag force coefficient C_D. */
  readonly drag: number;
  /** Lift force coefficient C_Lα. */
  readonly liftForce: number;
  /** Overturning moment coefficient C_Mα (positive when destabilizing). */
  readonly overturningMoment: number;
  /** Pitch damping moment coefficient sum C_Mq + C_Mα̇. */
  readonly pitchDamping: number;
  /** Magnus moment coefficient C_Mpα. */
  readonly magnusMoment: number;
  /** Magnus force coefficient C_Npα (does not enter the linear theory). Default 0. */
  readonly magnusForce?: number;
}

/** The dimensionless inputs of the linear stability theory. */
export interface StabilityParameters {
  /** ρ S d / (2m) with S = π d²/4. */
  readonly densityFactor: number;
  /** m d² / I_x. */
  readonly axialInertiaFactor: number;
  /** m d² / I_y. */
  readonly transverseInertiaFactor: number;
  /** Spin ratio p d / V, rad per caliber (positive for right-hand spin). */
  readonly spinRatio: number;
  /** The coefficients. */
  readonly coefficients: AerodynamicCoefficients;
}

/** One epicyclic mode of the yawing motion, ξ ∝ e^{(λ + iφ′)s}. */
export interface EpicyclicMode {
  /** Turning rate φ′, rad per caliber of path. */
  readonly frequency: number;
  /** Damping exponent λ, per caliber (negative when the mode decays). */
  readonly damping: number;
}

/** The linearized pitching and yawing motion at one state (McCoy Ch. 10). */
export interface LinearStability {
  /** P = (I_x/I_y)(p d/V). */
  readonly spinTerm: number;
  /** M = k_y⁻² C*_Mα. */
  readonly overturningTerm: number;
  /** H = C*_Lα − C*_D − k_y⁻² (C*_Mq + C*_Mα̇). */
  readonly dampingTerm: number;
  /** T = C*_Lα + k_x⁻² C*_Mpα. */
  readonly magnusLiftTerm: number;
  /** Gyroscopic stability factor S_g = P²/(4M). */
  readonly gyroscopicStability: number;
  /** Dynamic stability factor S_d = 2T/H. */
  readonly dynamicStability: number;
  /** The fast mode: exact root of the characteristic equation. */
  readonly fastMode: EpicyclicMode;
  /** The slow mode: exact root of the characteristic equation. */
  readonly slowMode: EpicyclicMode;
  /** The book's first-order fast mode (10.102)/(10.104); absent if P² ≤ 4M. */
  readonly approximateFastMode?: EpicyclicMode;
  /** The book's first-order slow mode (10.103)/(10.105); absent if P² ≤ 4M. */
  readonly approximateSlowMode?: EpicyclicMode;
  /** McCoy's criterion: H > 0 and 4M < P² S_d (2 − S_d). */
  readonly dynamicallyStable: boolean;
}

/** The conditions at the muzzle that determine the aerodynamic jump. */
export interface MuzzleConditions {
  /** Muzzle velocity, m/s. */
  readonly muzzleVelocity: number;
  /** Mach number at the muzzle. */
  readonly mach: number;
  /** Air density, kg/m³. */
  readonly density: number;
  /** Wind across the bore toward the rifle's right, m/s. Default 0. */
  readonly crosswind?: number;
  /** Wind across the bore toward the rifle's top, m/s. Default 0. */
  readonly verticalWind?: number;
}

/** The aerodynamic jump: deflection of the line of departure, rad. */
export interface AerodynamicJump {
  /** Toward the rifle's top, rad (positive up). */
  readonly vertical: number;
  /** Toward the rifle's right, rad (positive right). */
  readonly horizontal: number;
}

/**
 * A measurement at a distance along the line of sight, with its standard
 * uncertainty in the same unit: `height` above the line of sight (m),
 * `windage` (m), `velocity` relative to the ground (m/s) or `timeOfFlight`
 * (s).
 */
export interface Observation {
  /** Distance along the line of sight, m. */
  readonly distance: number;
  /** What was measured. */
  readonly kind: "height" | "windage" | "velocity" | "timeOfFlight";
  /** The measured value. */
  readonly value: number;
  /** Its standard uncertainty (finite, positive). */
  readonly uncertainty: number;
}

/** A shot and the observations made with it. */
export interface TruingConfiguration {
  /** The shot, with its nominal muzzle velocity and ballistic coefficient. */
  readonly shot: Shot;
  /** The observations. */
  readonly observations: readonly Observation[];
}

/**
 * The settings of a fit. Select at least one parameter.
 *
 * - `muzzleVelocity`: fit the muzzle velocity of the first configuration;
 *   the others move by the same amount.
 * - `ballisticCoefficientScale`: fit a factor applied to every
 *   configuration's ballistic coefficient.
 * - `dragCorrectionKnots`: fit corrections δ at these Mach numbers (at
 *   least two, increasing, spanning the Mach numbers flown); the drag
 *   coefficient is multiplied by 1 + δ, linear between knots.
 * - `observationUncertainty`: `known` (default) takes the uncertainties as
 *   true; `relativeOnly` scales them by √(χ²/(n − p)) and uses Student-t
 *   intervals.
 * - `confidenceLevel`: of the intervals, default 0.95.
 * - `integrator`: for every trajectory of the fit; default adaptive with
 *   relative tolerance 1e-12.
 * - `maxIterations`: default 100.
 */
export interface TruingSettings {
  readonly muzzleVelocity?: boolean;
  readonly ballisticCoefficientScale?: boolean;
  readonly dragCorrectionKnots?: readonly number[];
  readonly observationUncertainty?: "known" | "relativeOnly";
  readonly confidenceLevel?: number;
  readonly integrator?: Integrator;
  readonly maxIterations?: number;
}

/** A fitted parameter. */
export type FittedParameter =
  | { readonly kind: "muzzleVelocity" }
  | { readonly kind: "ballisticCoefficientScale" }
  | { readonly kind: "dragCorrection"; readonly mach: number }
  | { readonly kind: "other" };

/** An estimate with its standard error and two-sided confidence interval. */
export interface Estimate {
  readonly value: number;
  readonly standardError: number;
  readonly lower: number;
  readonly upper: number;
}

/** The result of {@link fitTruing}. */
export interface TruingResult {
  /** The fitted parameters, in the order of `estimates`. */
  readonly parameters: readonly FittedParameter[];
  /**
   * Estimates in the order of `parameters`: m/s for the muzzle velocity,
   * dimensionless for the scale factor and drag corrections.
   */
  readonly estimates: readonly Estimate[];
  /**
   * Correlation matrix ρ of the parameters (dimensionless); the covariance
   * of parameters i and j is ρ_ij × standardError_i × standardError_j.
   */
  readonly correlation: readonly (readonly number[])[];
  /** χ² at the solution. */
  readonly chiSquared: number;
  /** n − p. */
  readonly degreesOfFreedom: number;
  /** Factor applied to the observation uncertainties (1 when known). */
  readonly uncertaintyScale: number;
  /** Confidence level of the intervals. */
  readonly confidenceLevel: number;
  /** Condition number of the column-scaled Jacobian at the solution. */
  readonly conditionNumber: number;
  /** Normalized residuals (y − f)/σ, by configuration. */
  readonly residuals: readonly (readonly number[])[];
  /** Iterations taken. */
  readonly iterations: number;
}

/** A speed measured at a distance along the line of sight. */
export interface VelocityAt {
  /** Distance along the line of sight, m. */
  readonly distance: number;
  /** Speed relative to the ground, m/s. */
  readonly velocity: number;
}

/** A normal or uniform distribution, in the input's SI unit. */
export type Distribution =
  | { readonly kind: "normal"; readonly mean: number; readonly standardDeviation: number }
  | { readonly kind: "uniform"; readonly low: number; readonly high: number };

/**
 * The uncertain inputs. For `muzzleVelocity` (m/s),
 * `ballisticCoefficientScale`, `temperature` (K), `pressure` (Pa),
 * `relativeHumidity` (0 to 1) and `range` (target distance, m) the
 * distribution is of the value itself. For `windDownrange`,
 * `windVertical`, `windCrossrange` (m/s, a uniform wind added to the
 * shot's) and `elevation`, `windage`, `cant` (rad, added to the shot's
 * angles) it is of an added amount. The atmospheric inputs need
 * `siteConditions`.
 */
export interface UncertainInputs {
  readonly muzzleVelocity?: Distribution;
  readonly ballisticCoefficientScale?: Distribution;
  readonly windDownrange?: Distribution;
  readonly windVertical?: Distribution;
  readonly windCrossrange?: Distribution;
  readonly temperature?: Distribution;
  readonly pressure?: Distribution;
  readonly relativeHumidity?: Distribution;
  readonly elevation?: Distribution;
  readonly windage?: Distribution;
  readonly cant?: Distribution;
  readonly range?: Distribution;
}

/** A target in the plane normal to the line of sight. */
export interface Target {
  /** Distance along the line of sight, m. */
  readonly distance: number;
  /** A circle of `radius` or a rectangle `width` × `height`, m. */
  readonly shape:
    | { readonly kind: "circle"; readonly radius: number }
    | { readonly kind: "rectangle"; readonly width: number; readonly height: number };
  /** Height of the centre above the line of sight, m. Default 0. */
  readonly centerHeight?: number;
  /** Windage of the centre, m. Default 0. */
  readonly centerWindage?: number;
}

/**
 * Site conditions modified by the atmospheric inputs: altitude (m),
 * station pressure (Pa), temperature (K) and exactly one of
 * `relativeHumidity` (0 to 1) or `dewPoint` (K).
 */
export interface SiteConditions {
  readonly altitude: number;
  readonly pressure: number;
  readonly temperature: number;
  readonly relativeHumidity?: number;
  readonly dewPoint?: number;
  readonly carbonDioxideFraction?: number;
}

/** An uncertainty analysis of a shot at a target. */
export interface UncertaintyAnalysis {
  readonly shot: Shot;
  readonly target: Target;
  readonly inputs?: UncertainInputs;
  /** Needed when temperature, pressure or humidity is uncertain. */
  readonly siteConditions?: SiteConditions;
  /** Confidence level of the hit-probability intervals, default 0.95. */
  readonly confidenceLevel?: number;
}

/** A point of impact in the target plane, m. */
export interface Impact {
  /** Height above the line of sight, m. */
  readonly height: number;
  /** Windage, m (positive right). */
  readonly windage: number;
}

/** The hit probability of a Monte Carlo analysis. */
export interface HitProbability {
  readonly hits: number;
  readonly samples: number;
  /** hits / samples. */
  readonly estimate: number;
  /** Clopper–Pearson exact interval (the default interval). */
  readonly clopperPearson: Pair;
  /** Wilson score interval. */
  readonly wilson: Pair;
  readonly confidenceLevel: number;
}

/** The result of {@link monteCarlo}. */
export interface MonteCarloResult {
  /** Every impact, in sampling order. */
  readonly impacts: readonly Impact[];
  readonly mean: Impact;
  /** Sample covariance of (height, windage), m² (square metres), divisor N − 1. */
  readonly covariance: readonly [Pair, Pair];
  readonly hitProbability: HitProbability;
  /** The requested quantiles of height and of windage, each separately. */
  readonly percentiles: readonly { readonly quantile: number; readonly height: number; readonly windage: number }[];
}

/** The name of an uncertain input. */
export type InputName = keyof UncertainInputs | "other";

/** The sensitivity of the impact to one input. */
export interface Sensitivity {
  readonly input: InputName;
  /** The input's mean, in its SI unit (m/s, K, Pa, rad, m or dimensionless). */
  readonly mean: number;
  /** The input's standard deviation, in the same unit. */
  readonly standardDeviation: number;
  /** (∂height/∂input) × standard deviation: height change per σ, m. */
  readonly heightPerStandardDeviation: number;
  /** (∂windage/∂input) × standard deviation: windage change per σ, m. */
  readonly windagePerStandardDeviation: number;
  /** (∂h/∂x)(x/h) for inputs that are values; absent otherwise. */
  readonly heightElasticity?: number;
  /** (∂w/∂x)(x/w) for inputs that are values; absent otherwise. */
  readonly windageElasticity?: number;
}

/** The linearised error budget, largest contribution first. */
export interface ErrorBudget {
  readonly contributions: readonly {
    readonly input: InputName;
    /** (∂h/∂x)² σ², m². */
    readonly heightVariance: number;
    /** (∂w/∂x)² σ², m². */
    readonly windageVariance: number;
    /** Sum of both, m². */
    readonly total: number;
    /** Fraction of the sum over all inputs. */
    readonly fraction: number;
  }[];
  /** Linearised variance of the height, m². */
  readonly heightVariance: number;
  /** Linearised variance of the windage, m². */
  readonly windageVariance: number;
}

/**
 * The boundary-layer assumption of the drag estimator (R. L. McCoy,
 * ARBRL-TR-02293, p. 20): `"laminarTurbulent"` (laminar on the nose,
 * turbulent behind it; advised for smooth projectiles under 20 mm) or
 * `"turbulentTurbulent"` (turbulent everywhere; advised for larger shell).
 */
export type BoundaryLayer = "laminarTurbulent" | "turbulentTurbulent";

/**
 * Projectile geometry for {@link estimateDrag}. The reference diameter is
 * in metres; every other length is in calibres (multiples of the reference
 * diameter). Omitted optional fields mean no boattail, no meplat and no
 * rotating band.
 */
export interface ProjectileGeometry {
  /** Reference diameter, m: 0.004 to 0.4 (4 to 400 mm, the method's range). */
  readonly referenceDiameter: number;
  /** Total length L_T, calibres: at least the nose length. */
  readonly totalLength: number;
  /** Nose length L_N, calibres: positive. */
  readonly noseLength: number;
  /**
   * Headshape parameter R_T/R, 0 (cone) to 1 (tangent ogive): the radius
   * of the tangent ogive of the same length divided by the actual ogive
   * radius, with R_T = L̂_N² + 1/4 calibres for the nose length L̂_N
   * extended to a point (ARBRL-TR-02293, Eq. 20).
   */
  readonly headshape: number;
  /** The boundary-layer assumption for skin friction. */
  readonly boundaryLayer: BoundaryLayer;
  /**
   * Boattail (or flare) length L_BT, calibres: positive and at most
   * `totalLength − noseLength`. Give together with `baseDiameter`. A
   * length of 0 with a base diameter of 1 means no boattail.
   */
  readonly boattailLength?: number;
  /** Base diameter d_B, calibres: positive. Give with `boattailLength`. */
  readonly baseDiameter?: number;
  /** Meplat diameter d_M, calibres: at least 0 and less than 1. */
  readonly meplatDiameter?: number;
  /** Rotating-band diameter d_RB, calibres: at least 1 (1: no band). */
  readonly bandDiameter?: number;
}

/**
 * The drag estimate at one Mach number. Coefficients are referred to the
 * area of a circle of the reference diameter; `total` is the sum of the
 * five components.
 */
export interface DragComponents {
  /** Mach number. */
  readonly mach: number;
  /** Total zero-yaw drag coefficient C_D0. */
  readonly total: number;
  /** Head (nose) pressure drag, including the meplat. */
  readonly head: number;
  /** Skin-friction drag. */
  readonly skinFriction: number;
  /** Rotating-band drag. */
  readonly rotatingBand: number;
  /** Boattail (or flare) pressure drag. */
  readonly boattail: number;
  /** Base drag. */
  readonly base: number;
  /**
   * Base pressure over free-stream static pressure. It can come out
   * negative, which is physically impossible, for a steep flare at high
   * Mach number (ARBRL-TR-02293, p. 29).
   */
  readonly basePressureRatio: number;
}

/**
 * A warning the estimator's source program prints for a geometry; the
 * estimate is still computed. `"noseTooShortOrBlunt"`: nose shorter than
 * 1 calibre or meplat wider than 0.5 calibre. `"boattailTooLongOrSteep"`:
 * boattail longer than 1.5 calibres or base narrower than 0.65 calibre.
 * `"other"`: a kind added to the library after this package.
 */
export type DragEstimateWarning = "noseTooShortOrBlunt" | "boattailTooLongOrSteep" | "other";

/** The result of {@link estimateDrag}. */
export interface DragEstimate {
  /** The estimate at each requested Mach number, in the order requested. */
  readonly components: readonly DragComponents[];
  /** Warnings for the geometry, if any. */
  readonly warnings: readonly DragEstimateWarning[];
  /**
   * The open interval of Mach numbers `[min, max]` left out (min is 1;
   * see {@link estimateDrag}).
   */
  readonly unverifiedMachBand: readonly [number, number];
}

/** Options for {@link estimatedDragTable}. */
export interface EstimatedDragTableOptions {
  /** Interpolation between the estimated points (default `"monotoneCubic"`). */
  readonly interpolation?: Interpolation;
  /**
   * Accept points on both sides of the unverified band, so that the table
   * fills the band by interpolation rather than by the method (default
   * `false`: such a table is refused). The interpolated values inside the
   * band can differ from the true drag by much more than the method's
   * stated uncertainty, because the band contains the transonic peak.
   */
  readonly interpolateUnverifiedBand?: boolean;
}
