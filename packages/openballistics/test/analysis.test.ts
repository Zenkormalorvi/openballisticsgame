// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Truing and uncertainty analysis through the package: recovery of a known
// truth from noise-free synthetic observations, reproducibility of seeded
// Monte Carlo runs, a closed-form sensitivity, and the mapping of errors.
// Expected values are the synthetic truth or closed forms (vacuum: the drop
// at range R is g R²/(2V²), so dy/dV = g R²/V³).

import { beforeAll, describe, expect, it } from "vitest";
import {
  ConvergenceError,
  InvalidInputError,
  type Observation,
  OutOfRangeError,
  type Shot,
  type UncertaintyAnalysis,
  errorBudget,
  fitTruing,
  init,
  monteCarlo,
  nominalImpact,
  sensitivities,
  trajectory,
  units,
} from "../src/index.js";

beforeAll(() => init());

const relative = (actual: number, expected: number): number => Math.abs(actual - expected) / Math.abs(expected);

const shot: Shot = {
  projectile: { drag: { kind: "constant", dragCoefficient: 0.3 }, ballisticCoefficient: { value: 300 } },
  atmosphere: { kind: "standard" },
  muzzleVelocity: 800,
  sightHeight: 0.04,
  elevation: units.fromMilliradians(2),
};

describe("truing", () => {
  const truth: Shot = {
    ...shot,
    muzzleVelocity: 812,
    projectile: { drag: { kind: "constant", dragCoefficient: 0.3 }, ballisticCoefficient: { value: 300 * 0.96 } },
  };
  const ranges = [100, 200, 300, 400];
  // Computed on first use, after init().
  const observe = (): Observation[] => [
    ...trajectory(truth, ranges).map((p) => ({
      distance: p.range,
      kind: "height" as const,
      value: p.heightAboveLineOfSight,
      uncertainty: 0.005,
    })),
    { distance: 0, kind: "velocity", value: 812, uncertainty: 1 },
  ];

  it("recovers a known muzzle velocity and ballistic-coefficient scale", () => {
    const observations = observe();
    const fit = fitTruing([{ shot, observations }], { muzzleVelocity: true, ballisticCoefficientScale: true });
    expect(fit.parameters).toEqual([{ kind: "muzzleVelocity" }, { kind: "ballisticCoefficientScale" }]);
    // The truth's trajectory uses the shot's default integrator (relative
    // tolerance 1e-10), the fit a tighter one: agreement to 1e-7.
    expect(relative(fit.estimates[0]?.value ?? Number.NaN, 812)).toBeLessThan(1e-7);
    expect(relative(fit.estimates[1]?.value ?? Number.NaN, 0.96)).toBeLessThan(1e-7);
    expect(fit.degreesOfFreedom).toBe(3);
    const v = fit.estimates[0];
    expect(v && v.lower < v.value && v.value < v.upper).toBe(true);
  });

  it("refuses parameters the observations cannot determine", () => {
    const one = observe().slice(0, 1);
    let thrown: unknown;
    try {
      fitTruing([{ shot, observations: one }], { muzzleVelocity: true, ballisticCoefficientScale: true });
    } catch (e) {
      thrown = e;
    }
    expect(thrown).toBeInstanceOf(InvalidInputError);
    expect((thrown as InvalidInputError).kind).toBe("ParametersNotIdentifiable");
  });

  it("reports a fit that cannot converge in the allowed iterations", () => {
    const observations = observe();
    expect(() =>
      fitTruing([{ shot, observations }], { muzzleVelocity: true, ballisticCoefficientScale: true, maxIterations: 1 }),
    ).toThrow(ConvergenceError);
  });

  it("reports drag-correction knots that do not span the flight", () => {
    let thrown: unknown;
    try {
      fitTruing([{ shot, observations: observe() }], { muzzleVelocity: true, dragCorrectionKnots: [1.0, 1.5] });
    } catch (e) {
      thrown = e;
    }
    expect(thrown).toBeInstanceOf(OutOfRangeError);
    expect((thrown as OutOfRangeError).kind).toBe("DragCorrectionOutOfRange");
  });

  it("rejects unknown fields", () => {
    const observations = observe();
    expect(() => fitTruing([{ shot, observations }], { muzzleVelocity: true, bogus: 1 } as never)).toThrow(
      InvalidInputError,
    );
  });
});

describe("uncertainty analysis", () => {
  const vacuum: Shot = {
    projectile: { drag: { kind: "constant", dragCoefficient: 0 }, ballisticCoefficient: { value: 300 } },
    atmosphere: { kind: "standard" },
    muzzleVelocity: 800,
  };
  const analysis: UncertaintyAnalysis = {
    shot: vacuum,
    target: { distance: 300, shape: { kind: "circle", radius: 1 } },
    inputs: {
      muzzleVelocity: { kind: "normal", mean: 800, standardDeviation: 10 },
      windage: { kind: "normal", mean: 0, standardDeviation: 1e-3 },
    },
  };

  it("gives the same results for the same seed", () => {
    const a = monteCarlo(analysis, 20, 1234);
    const b = monteCarlo(analysis, 20, 1234);
    expect(a).toEqual(b);
    expect(monteCarlo(analysis, 20, 1235)).not.toEqual(a);
    expect(a.impacts).toHaveLength(20);
    expect(a.hitProbability.samples).toBe(20);
  });

  it("matches the closed-form sensitivity in a vacuum", () => {
    const g = units.STANDARD_GRAVITY;
    const [v] = sensitivities(analysis);
    expect(v?.input).toBe("muzzleVelocity");
    // 10 m/s of muzzle velocity moves the impact by 10 g R²/V³.
    expect(relative(v?.heightPerStandardDeviation ?? Number.NaN, (10 * g * 300 * 300) / 800 ** 3)).toBeLessThan(1e-6);
    expect(relative(v?.heightElasticity ?? Number.NaN, -2)).toBeLessThan(1e-6);
    const impact = nominalImpact(analysis);
    expect(relative(impact.height, (-g * 300 * 300) / (2 * 800 * 800))).toBeLessThan(1e-9);
    const budget = errorBudget(analysis);
    expect(budget.contributions).toHaveLength(2);
  });

  it("rejects an invalid seed", () => {
    expect(() => monteCarlo(analysis, 10, 1.5)).toThrow(InvalidInputError);
    expect(() => monteCarlo(analysis, 10, -1)).toThrow(InvalidInputError);
  });
});
