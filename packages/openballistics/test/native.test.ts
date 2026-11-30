// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Determinism check: the WebAssembly build, called through this package,
// must reproduce the native Rust results to 1e-12 relative (or 1e-12
// absolute for values within 1e-12 of zero). The native results come from
// running the Rust example `export_reference` at test time; they are never
// stored. The scenarios below describe the same shots as that example,
// built independently with this package's input objects, so the comparison
// also checks the conversion of every input kind.

import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { beforeAll, describe, expect, it } from "vitest";
import {
  type AerodynamicCoefficients,
  type DragModel,
  type Interpolation,
  type Observation,
  type ProjectileGeometry,
  type Shot,
  type UncertaintyAnalysis,
  type SpinProperties,
  type YawOfRepose,
  VERSION,
  aerodynamicJump,
  airAt,
  ballisticCoefficientFromVelocities,
  convertBallisticCoefficient,
  dragCoefficient,
  estimateDrag,
  estimatedDragTable,
  REPORT_MACH_NUMBERS,
  errorBudget,
  fitTruing,
  init,
  lead,
  linearStability,
  linearStabilityFromParameters,
  monteCarlo,
  muzzleVelocityAt,
  nominalImpact,
  normalGravity,
  sensitivities,
  trajectory,
  units,
  zero,
  zeroRanges,
} from "../src/index.js";

const REPOSITORY_ROOT = fileURLToPath(new URL("../../../", import.meta.url));
const RELATIVE_TOLERANCE = 1e-12;
const ABSOLUTE_TOLERANCE = 1e-12;

type Json = number | string | boolean | null | Json[] | { [key: string]: Json };

let reference: { [key: string]: Json };

beforeAll(async () => {
  await init();
  const output = execFileSync(
    "cargo",
    ["run", "--quiet", "--package", "openballistics", "--features", "six-dof", "--example", "export_reference"],
    { cwd: REPOSITORY_ROOT, encoding: "utf8", maxBuffer: 64 * 1024 * 1024 },
  );
  reference = JSON.parse(output) as { [key: string]: Json };
});

interface Comparison {
  numbers: number;
}

/** Compares `actual` with `expected` recursively, collecting mismatches. */
function compare(path: string, actual: unknown, expected: Json, stats: Comparison, failures: string[]): void {
  if (typeof expected === "number") {
    if (typeof actual !== "number") {
      failures.push(`${path}: expected a number, got ${String(actual)}`);
      return;
    }
    stats.numbers++;
    if (Object.is(actual, expected)) return;
    const difference = Math.abs(actual - expected);
    const relative = difference / Math.abs(expected);
    if (!(difference <= ABSOLUTE_TOLERANCE || relative <= RELATIVE_TOLERANCE)) {
      failures.push(`${path}: ${actual} differs from native ${expected} (relative ${relative})`);
    }
    return;
  }
  if (Array.isArray(expected)) {
    if (!Array.isArray(actual) || actual.length !== expected.length) {
      failures.push(`${path}: expected an array of ${expected.length}, got ${JSON.stringify(actual)}`);
      return;
    }
    expected.forEach((e, i) => compare(`${path}[${i}]`, actual[i], e, stats, failures));
    return;
  }
  if (typeof expected === "object" && expected !== null) {
    if (typeof actual !== "object" || actual === null) {
      failures.push(`${path}: expected an object, got ${String(actual)}`);
      return;
    }
    const actualRecord = actual as Record<string, unknown>;
    const expectedKeys = Object.keys(expected).sort();
    const actualKeys = Object.keys(actualRecord).sort();
    if (JSON.stringify(expectedKeys) !== JSON.stringify(actualKeys)) {
      failures.push(`${path}: keys ${actualKeys.join(",")} differ from native ${expectedKeys.join(",")}`);
      return;
    }
    for (const key of expectedKeys) {
      compare(`${path}.${key}`, actualRecord[key], expected[key] as Json, stats, failures);
    }
    return;
  }
  if (actual !== expected) failures.push(`${path}: ${String(actual)} differs from native ${String(expected)}`);
}

// The same arbitrary drag curve as the Rust example (not a published drag
// function).
const DRAG_POINTS: readonly (readonly [number, number])[] = [
  [0.0, 0.2],
  [0.5, 0.21],
  [0.8, 0.23],
  [0.9, 0.28],
  [1.0, 0.38],
  [1.1, 0.4],
  [1.5, 0.36],
  [2.0, 0.32],
  [3.0, 0.27],
];

const table = (interpolation: Interpolation): DragModel => ({ kind: "table", points: DRAG_POINTS, interpolation });

const meters = (step: number, count: number): number[] => Array.from({ length: count + 1 }, (_, i) => step * i);
const yards = (step: number, count: number): number[] =>
  Array.from({ length: count + 1 }, (_, i) => units.fromYards(step * i));

const rifle: Shot = {
  projectile: {
    drag: table("monotoneCubic"),
    ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.25) },
    mass: units.fromGrains(150),
  },
  atmosphere: { kind: "armyStandardMetro" },
  muzzleVelocity: units.fromFeetPerSecond(2800),
  elevation: units.fromMoa(5),
  sightHeight: units.fromInches(1.5),
};

// The same arbitrary coefficient curves as the Rust example (not data for
// any real bullet).
const spin: SpinProperties = {
  mass: units.fromGrains(168),
  diameter: units.fromInches(0.308),
  axialMomentOfInertia: units.fromPoundSquareInches(0.00025),
  transverseMomentOfInertia: units.fromPoundSquareInches(0.0018),
  twist: { length: units.fromInches(11), direction: "right" },
  spinDamping: { points: [[0, -0.015], [1, -0.01], [3, -0.006]] },
  overturningMoment: {
    points: [
      [0, 3.0],
      [0.95, 3.45],
      [1.2, 3.1],
      [3, 2.5],
    ],
    interpolation: "linear",
  },
  liftForce: { points: [[0, 1.7], [1, 1.4], [3, 3.0]] },
  pitchDamping: { points: [[0, 1.0], [1.2, -3.0], [3, -8.0]] },
  magnusMoment: { points: [[0, -2.0], [3, -0.3]] },
};

// The further (equally arbitrary) data of the modified point-mass model.
const modifiedSpin: SpinProperties = {
  ...spin,
  magnusForce: { points: [[0, 0.4], [3, 0.2]] },
  yawDrag: { points: [[0, 2.9], [1.2, 6.5], [3, 4.0]] },
  overturningMomentYawTerm: { points: [[0, -4.3], [3, -4.4]] },
  yawDependentMagnusMoment: {
    rows: [
      { mach: 0, points: [[0, -2.0], [units.fromDegrees(5), 0.05], [units.fromDegrees(20), 0.05]] },
      { mach: 1.1, points: [[0, -1.3], [units.fromDegrees(4), 0.05], [units.fromDegrees(20), 0.05]] },
      { mach: 3, points: [[0, -0.3], [units.fromDegrees(2), 0.1], [units.fromDegrees(20), 0.1]] },
    ],
  },
};

const modifiedShot = (yawOfRepose: YawOfRepose): Shot => ({
  projectile: {
    drag: table("monotoneCubic"),
    mass: units.fromGrains(168),
    diameter: units.fromInches(0.308),
    formFactor: 1.05,
    spin: modifiedSpin,
  },
  atmosphere: { kind: "standard" },
  muzzleVelocity: units.fromFeetPerSecond(2650),
  wind: {
    kind: "heightProfile",
    points: [
      [-20, { kind: "constant", downrange: -1, crossrange: 2 }],
      [40, { kind: "constant", downrange: 1, vertical: 0.2, crossrange: 5 }],
    ],
  },
  earthRotation: { latitude: units.fromDegrees(47), azimuth: units.fromDegrees(250) },
  elevation: units.fromMilliradians(9),
  model: { kind: "modifiedPointMass", yawOfRepose },
});

// The same data plus an (equally arbitrary) pitch damping force, with a
// tip-off, an initial yaw and custom tolerances.
const rigidShot: Shot = {
  ...modifiedShot("lieskeReiter"),
  projectile: {
    drag: table("monotoneCubic"),
    mass: units.fromGrains(168),
    diameter: units.fromInches(0.308),
    formFactor: 1.05,
    spin: { ...modifiedSpin, pitchDampingForce: { points: [[0, 0.5], [3, -0.5]] } },
  },
  integrator: { kind: "adaptive", axisTolerance: 1e-9, angularMomentumTolerance: 1e-8 },
  model: {
    kind: "sixDegreesOfFreedom",
    pitch: units.fromMilliradians(2),
    yaw: units.fromMilliradians(-1),
    angularVelocityAboutY: 10,
    angularVelocityAboutZ: -4,
  },
};

const coefficients: AerodynamicCoefficients = {
  drag: 0.33,
  liftForce: 2.7,
  overturningMoment: 2.6,
  pitchDamping: -8.0,
  magnusMoment: -0.2,
};

const DRAG_SHELL: ProjectileGeometry = {
  referenceDiameter: 0.155,
  totalLength: 5.65,
  noseLength: 3.01,
  headshape: 0.5,
  boundaryLayer: "turbulentTurbulent",
  boattailLength: 0.58,
  baseDiameter: 0.848,
  meplatDiameter: 0.09,
  bandDiameter: 1.02,
};

const DRAG_FLARED: ProjectileGeometry = {
  referenceDiameter: 0.0127,
  totalLength: 3.25,
  noseLength: 0.967,
  headshape: 0.3,
  boundaryLayer: "laminarTurbulent",
  boattailLength: 1.18,
  baseDiameter: 1.63,
  meplatDiameter: 0.2,
};

/** Each scenario computes the value the Rust example prints under its name. */
const scenarios: Record<string, () => unknown> = {
  version: () => VERSION,

  vacuum: () =>
    trajectory(
      {
        projectile: { drag: { kind: "constant", dragCoefficient: 0.3 }, ballisticCoefficient: { value: 350 } },
        atmosphere: { kind: "uniform", density: 0, speedOfSound: 340, temperature: 288.15 },
        muzzleVelocity: 800,
        elevation: 0.01,
        sightHeight: 0.05,
      },
      meters(100, 10),
    ),

  tableMetro: () => trajectory(rifle, yards(100, 10)),

  siteWindCantInclined: () =>
    trajectory(
      {
        projectile: {
          drag: table("linear"),
          ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.3) },
          mass: units.fromGrams(11),
        },
        atmosphere: {
          kind: "site",
          altitude: 1500,
          pressure: 85000,
          temperature: units.fromCelsius(10),
          relativeHumidity: 0.5,
          carbonDioxideFraction: 0.00045,
        },
        muzzleVelocity: 850,
        muzzleAltitude: 1500,
        wind: { kind: "compass", speed: 5, fromDirection: units.fromDegrees(45), shotAzimuth: units.fromDegrees(10) },
        cant: units.fromDegrees(2),
        lineOfSightAngle: units.fromDegrees(8),
        lateralSightOffset: 0.01,
        windage: 0.0005,
        elevation: 0.004,
        sightHeight: 0.04,
      },
      meters(100, 8),
    ),

  bandedHeightProfileWind: () =>
    trajectory(
      {
        projectile: {
          drag: table("monotoneCubic"),
          ballisticCoefficient: {
            bands: [
              [0, units.fromPoundsPerSquareInch(0.22)],
              [500, units.fromPoundsPerSquareInch(0.24)],
              [700, units.fromPoundsPerSquareInch(0.25)],
            ],
          },
        },
        atmosphere: {
          kind: "site",
          altitude: 300,
          pressure: units.fromHectopascals(980),
          temperature: units.fromFahrenheit(75),
          dewPoint: units.fromFahrenheit(55),
        },
        muzzleVelocity: 820,
        muzzleAltitude: 300,
        wind: {
          kind: "heightProfile",
          points: [
            [-50, { kind: "constant", crossrange: 2 }],
            [50, { kind: "clock", speed: units.fromMilesPerHour(10), hours: 3.5 }],
          ],
        },
        elevation: units.fromMilliradians(3),
        sightHeight: 0.045,
      },
      meters(100, 10),
    ),

  densityAltitudeSegmentedWind: () =>
    trajectory(
      {
        projectile: {
          drag: table("monotoneCubic"),
          ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.28) },
        },
        atmosphere: {
          kind: "siteFromDensityAltitude",
          altitude: 1000,
          densityAltitude: units.fromFeet(5000),
          temperature: units.fromCelsius(25),
        },
        muzzleVelocity: 800,
        muzzleAltitude: 1000,
        wind: {
          kind: "rangeSegmented",
          segments: [
            [0, { kind: "clock", speed: 3, hours: 9 }],
            [250, { kind: "constant", downrange: -1, vertical: 0.5, crossrange: 4 }],
            [600, { kind: "compass", speed: 6, fromDirection: units.fromDegrees(270), shotAzimuth: units.fromDegrees(0) }],
          ],
        },
        elevation: units.fromMilliradians(4),
      },
      meters(100, 9),
    ),

  metroSiteFixedStep: () =>
    trajectory(
      {
        projectile: {
          drag: { kind: "constant", dragCoefficient: 0.25 },
          mass: units.fromGrains(230),
          diameter: units.fromInches(0.452),
          formFactor: 1.1,
        },
        atmosphere: {
          kind: "armyStandardMetro",
          altitude: units.fromFeet(4000),
          temperature: units.fromFahrenheit(40),
          pressure: units.fromInchesOfMercury(25.8),
        },
        muzzleVelocity: units.fromFeetPerSecond(860),
        muzzleAltitude: units.fromFeet(4000),
        wind: { kind: "constant", downrange: 1, vertical: -0.2, crossrange: -2 },
        integrator: { kind: "fixed", step: 1e-3 },
        gravity: 9.8,
        maxSteps: 100000,
        elevation: units.fromDegrees(0.3),
      },
      yards(25, 8),
    ),

  standardSteep: () =>
    trajectory(
      {
        projectile: {
          drag: table("monotoneCubic"),
          ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.2) },
        },
        atmosphere: { kind: "standard" },
        muzzleVelocity: 900,
        integrator: { kind: "adaptive", relativeTolerance: 1e-8, positionTolerance: 1e-6, velocityTolerance: 1e-6 },
        elevation: units.fromDegrees(30),
      },
      meters(500, 6),
    ),

  spinRotationJump: () =>
    trajectory(
      {
        projectile: {
          drag: table("monotoneCubic"),
          mass: units.fromGrains(168),
          diameter: units.fromInches(0.308),
          formFactor: 1.05,
          spin,
        },
        atmosphere: { kind: "standard" },
        muzzleVelocity: units.fromFeetPerSecond(2650),
        muzzleAltitude: 400,
        wind: { kind: "constant", downrange: -1, vertical: 0.3, crossrange: 4.5 },
        earthRotation: { latitude: units.fromDegrees(47), azimuth: units.fromDegrees(250) },
        aerodynamicJump: true,
        elevation: units.fromMilliradians(2.5),
        sightHeight: units.fromInches(1.7),
      },
      meters(100, 10),
    ),

  modifiedPointMass: () => ({
    lieskeReiter: trajectory(modifiedShot("lieskeReiter"), yards(100, 10)),
    classical: trajectory(modifiedShot("classical"), yards(100, 10)),
    bradley: trajectory(modifiedShot("bradley"), yards(100, 10)),
  }),

  sixDegreesOfFreedom: () => trajectory(rigidShot, yards(100, 8)),

  normalGravity: () => {
    const gravity = { latitude: units.fromDegrees(47), ellipsoidalHeight: 450, azimuth: units.fromDegrees(250) };
    return {
      pointMass: trajectory({ ...rifle, normalGravity: gravity }, yards(100, 10)),
      modifiedPointMass: trajectory(
        {
          projectile: modifiedShot("lieskeReiter").projectile,
          atmosphere: { kind: "standard" },
          muzzleVelocity: units.fromFeetPerSecond(2650),
          earthRotation: { latitude: units.fromDegrees(47), azimuth: units.fromDegrees(250) },
          normalGravity: gravity,
          elevation: units.fromMilliradians(9),
          model: { kind: "modifiedPointMass", yawOfRepose: "lieskeReiter" },
        },
        yards(100, 10),
      ),
      equator: normalGravity(0, 0),
      site: normalGravity(0.8, 1200),
    };
  },

  dragEstimate: () => ({
    shell: estimateDrag(DRAG_SHELL, REPORT_MACH_NUMBERS),
    flared: estimateDrag(DRAG_FLARED, [0.55, 0.93, 1.0, 1.3, 2.7, 4.6]),
    shellTable: (
      estimatedDragTable(DRAG_SHELL, REPORT_MACH_NUMBERS, {
        interpolation: "linear",
        interpolateUnverifiedBand: true,
      }) as { points: unknown }
    ).points,
    flaredSupersonicTable: (estimatedDragTable(DRAG_FLARED, [1.3, 2.7, 4.6]) as { points: unknown }).points,
  }),

  linearStability: () => ({
    state: linearStability(spin, coefficients, 1.2, 780, 17000),
    unstable: linearStabilityFromParameters({
      densityFactor: 2.1e-5,
      axialInertiaFactor: 9.2,
      transverseInertiaFactor: 1.24,
      spinRatio: 0.05,
      coefficients,
    }),
  }),

  aerodynamicJump: () =>
    aerodynamicJump(spin, { muzzleVelocity: 800, mach: 2.3, density: 1.2, crosswind: 4, verticalWind: -1.5 }),

  zero: () => zero(rifle, units.fromYards(100), { height: 0.01, windage: -0.005 }),
  zeroDefaultOffset: () => zero(rifle, 300),
  zeroRanges: () => zeroRanges({ ...rifle, elevation: units.fromMilliradians(3) }, 1000, 0),
  zeroRangesOffset: () => zeroRanges({ ...rifle, elevation: units.fromMilliradians(3) }, 600, 0.1),
  lead: () => lead(rifle, 500, 3),

  air: () => ({
    standard: airAt({ kind: "standard" }, 2000),
    site: airAt({ kind: "site", altitude: 500, pressure: 95000, temperature: 295, relativeHumidity: 0.8 }, 1200),
    metro: airAt({ kind: "armyStandardMetro" }, 300),
  }),

  convertedBallisticCoefficient: () =>
    convertBallisticCoefficient(300, table("monotoneCubic"), { kind: "constant", dragCoefficient: 0.3 }, 1.2),
  dragCoefficient: () => dragCoefficient(table("monotoneCubic"), 0.95),

  analyticDragCoefficients: () => {
    const mach = [0.0, 0.5, 0.8, 1.0, 1.0981, 1.1, 1.5, 2.4, 3.2];
    return {
      g1: [0.03, ...mach.slice(1), 4.0, 5.3].map((m) => dragCoefficient({ kind: "g1" }, m)),
      ingalls: mach.map((m) => dragCoefficient({ kind: "ingalls" }, m)),
      smallSphere: [...mach.slice(1), 4.0].map((m) => dragCoefficient({ kind: "smallSphere" }, m)),
    };
  },
  g1Trajectory: () =>
    trajectory(
      {
        projectile: { drag: { kind: "g1" }, ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.45) } },
        atmosphere: { kind: "standard" },
        muzzleVelocity: units.fromFeetPerSecond(2800),
        elevation: units.fromMoa(45),
      },
      yards(100, 15),
    ),
  standardDragCoefficients: () => {
    const mach = [0.0, 0.33, 0.7125, 0.9, 0.9625, 1.0, 1.0123, 1.45, 2.33, 4.1, 5.0];
    return {
      g2: mach.map((m) => dragCoefficient({ kind: "g2" }, m)),
      g5: mach.map((m) => dragCoefficient({ kind: "g5" }, m)),
      g6: mach.map((m) => dragCoefficient({ kind: "g6" }, m)),
      g7: mach.map((m) => dragCoefficient({ kind: "g7" }, m)),
      g8: mach.map((m) => dragCoefficient({ kind: "g8" }, m)),
    };
  },
  g7Trajectory: () =>
    trajectory(
      {
        projectile: { drag: { kind: "g7" }, ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.25) } },
        atmosphere: { kind: "standard" },
        muzzleVelocity: units.fromFeetPerSecond(2800),
        elevation: units.fromMoa(40),
      },
      yards(100, 12),
    ),
  ingallsTrajectory: () =>
    trajectory(
      {
        projectile: { drag: { kind: "ingalls" }, ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.3) } },
        atmosphere: { kind: "armyStandardMetro" },
        muzzleVelocity: units.fromFeetPerSecond(2800),
        elevation: units.fromMoa(60),
      },
      yards(100, 15),
    ),
  smallSphereTrajectory: () =>
    trajectory(
      {
        projectile: {
          drag: { kind: "smallSphere" },
          ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.107) },
        },
        atmosphere: { kind: "standard" },
        muzzleVelocity: units.fromFeetPerSecond(1500),
        elevation: units.fromMoa(30),
      },
      yards(50, 6),
    ),

  muzzleVelocity: () => ({
    linear: muzzleVelocityAt(
      {
        kind: "linear",
        referenceVelocity: units.fromFeetPerSecond(2800),
        referenceTemperature: units.fromFahrenheit(59),
        sensitivity: units.fromFeetPerSecondPerFahrenheit(1.2),
      },
      units.fromFahrenheit(90),
    ),
    table: muzzleVelocityAt(
      {
        kind: "table",
        points: [
          [units.fromCelsius(-10), 830],
          [units.fromCelsius(20), 850],
          [units.fromCelsius(40), 866],
        ],
      },
      units.fromCelsius(30),
    ),
  }),
};

// The truing and uncertainty scenarios of the Rust example: fixed
// synthetic observations, and a Monte Carlo run seeded with 42.
const truingShot: Shot = {
  projectile: { drag: table("monotoneCubic"), ballisticCoefficient: { value: 210 } },
  atmosphere: { kind: "standard" },
  muzzleVelocity: 850,
  sightHeight: 0.05,
  elevation: units.fromMilliradians(2.5),
};

const observations: readonly Observation[] = [
  { distance: 100, kind: "height", value: 0.129, uncertainty: 0.005 },
  { distance: 200, kind: "height", value: 0.145, uncertainty: 0.005 },
  { distance: 300, kind: "height", value: -0.012, uncertainty: 0.005 },
  { distance: 400, kind: "height", value: -0.386, uncertainty: 0.005 },
  { distance: 500, kind: "height", value: -0.988, uncertainty: 0.005 },
  { distance: 50, kind: "velocity", value: 815.6, uncertainty: 1 },
  { distance: 400, kind: "velocity", value: 640.1, uncertainty: 1 },
  { distance: 500, kind: "timeOfFlight", value: 0.7072, uncertainty: 0.0005 },
];

const analysis: UncertaintyAnalysis = {
  shot: { ...truingShot, wind: { kind: "constant", crossrange: 2 } },
  target: { distance: 400, shape: { kind: "rectangle", width: 0.5, height: 0.6 }, centerHeight: -0.35, centerWindage: 0.1 },
  inputs: {
    muzzleVelocity: { kind: "normal", mean: 850, standardDeviation: 4 },
    ballisticCoefficientScale: { kind: "uniform", low: 0.97, high: 1.03 },
    windDownrange: { kind: "normal", mean: 0, standardDeviation: 1 },
    windVertical: { kind: "uniform", low: -0.5, high: 0.5 },
    windCrossrange: { kind: "normal", mean: 0, standardDeviation: 1.5 },
    temperature: { kind: "normal", mean: 290, standardDeviation: 2 },
    pressure: { kind: "normal", mean: 95000, standardDeviation: 300 },
    relativeHumidity: { kind: "uniform", low: 0.3, high: 0.7 },
    elevation: { kind: "normal", mean: 0, standardDeviation: 1e-4 },
    windage: { kind: "normal", mean: 0, standardDeviation: 1e-4 },
    cant: { kind: "uniform", low: -0.02, high: 0.02 },
    range: { kind: "normal", mean: 400, standardDeviation: 2 },
  },
  siteConditions: { altitude: 600, pressure: 95000, temperature: 290, relativeHumidity: 0.5 },
  confidenceLevel: 0.9,
};

scenarios.truing = () =>
  fitTruing([{ shot: truingShot, observations }], { muzzleVelocity: true, ballisticCoefficientScale: true });
scenarios.truingDrag = () =>
  fitTruing([{ shot: truingShot, observations }], {
    muzzleVelocity: true,
    dragCorrectionKnots: [1.4, 2.0, 2.6],
    observationUncertainty: "relativeOnly",
    confidenceLevel: 0.9,
  });
scenarios.velocityPair = () =>
  ballisticCoefficientFromVelocities(truingShot, { distance: 0, velocity: 842 }, { distance: 400, velocity: 640.1 }, 1.5);
scenarios.monteCarlo = () => monteCarlo(analysis, 64, 42, [0.05, 0.5, 0.95]);
scenarios.sensitivities = () => sensitivities(analysis);
scenarios.errorBudget = () => errorBudget(analysis);
scenarios.nominalImpact = () => nominalImpact(analysis);

describe("agreement with the native build", () => {
  it("covers every scenario of the native reference", () => {
    expect(Object.keys(scenarios).sort()).toEqual(Object.keys(reference).sort());
  });

  for (const name of Object.keys(scenarios)) {
    it(`reproduces ${name} to 1e-12`, () => {
      const expected = reference[name];
      expect(expected, `native reference has no ${name}`).toBeDefined();
      const stats: Comparison = { numbers: 0 };
      const failures: string[] = [];
      compare(name, scenarios[name]?.(), expected as Json, stats, failures);
      expect(failures).toEqual([]);
      if (typeof expected !== "string") expect(stats.numbers).toBeGreaterThan(0);
    });
  }
});
