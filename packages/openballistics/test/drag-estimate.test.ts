// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The drag estimator through the package. Expected values are printed in
// R. L. McCoy, "MC DRAG" - A Computer Program for Estimating the Drag
// Coefficients of Projectiles, BRL Technical Report ARBRL-TR-02293 (1981),
// Fig. 28 (155 mm M549), with three decimals: each estimate must lie within
// 0.0005 of the printed value.

import { beforeAll, describe, expect, it } from "vitest";
import {
  InvalidInputError,
  OutOfRangeError,
  type ProjectileGeometry,
  REPORT_MACH_NUMBERS,
  estimateDrag,
  estimatedDragTable,
  init,
  trajectory,
  unverifiedMachBand,
} from "../src/index.js";

beforeAll(() => init());

const M549: ProjectileGeometry = {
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

// [M, CD0, CDH, CDSF, CDBND, CDBT, CDB, PB/P1], ARBRL-TR-02293, Fig. 28.
const PRINTED = [
  [0.5, 0.129, 0.0, 0.052, 0.0, 0.0, 0.077, 0.981],
  [0.95, 0.187, 0.022, 0.045, 0.01, 0.015, 0.094, 0.917],
  [1.0, 0.309, 0.045, 0.045, 0.01, 0.084, 0.126, 0.877],
  [1.1, 0.336, 0.107, 0.044, 0.009, 0.052, 0.125, 0.853],
  [2.0, 0.254, 0.075, 0.035, 0.006, 0.036, 0.102, 0.605],
  [4.0, 0.152, 0.061, 0.024, 0.005, 0.016, 0.047, 0.272],
] as const;

function thrown(f: () => unknown): unknown {
  try {
    f();
  } catch (error) {
    return error;
  }
  throw new Error("expected an error");
}

describe("estimateDrag", () => {
  it("reproduces the report's printed M549 values", () => {
    const estimate = estimateDrag(
      M549,
      PRINTED.map((row) => row[0]),
    );
    expect(estimate.warnings).toEqual([]);
    estimate.components.forEach((c, i) => {
      const row = PRINTED[i]!;
      const values = [c.total, c.head, c.skinFriction, c.rotatingBand, c.boattail, c.base, c.basePressureRatio];
      expect(c.mach).toBe(row[0]);
      values.forEach((v, j) => expect(Math.abs(v - row[j + 1]!)).toBeLessThanOrEqual(0.0005 + 1e-12));
    });
  });

  it("drives a trajectory through a supersonic drag table", () => {
    const supersonic = REPORT_MACH_NUMBERS.filter((m) => m > 1);
    const drag = estimatedDragTable(M549, supersonic);
    const table = trajectory(
      {
        projectile: { drag, mass: 43.5, diameter: 0.155, formFactor: 1 },
        atmosphere: { kind: "standard" },
        muzzleVelocity: 800,
        elevation: 0.01,
      },
      [0, 1000],
    );
    expect(table[1]!.velocity).toBeLessThan(800);
  });

  it("refuses a drag table across the unverified band unless asked", () => {
    const error = thrown(() => estimatedDragTable(M549, REPORT_MACH_NUMBERS));
    expect(error).toBeInstanceOf(OutOfRangeError);
    expect((error as OutOfRangeError).kind).toBe("DragTableSpansUnverifiedBand");
    const bridged = estimatedDragTable(M549, REPORT_MACH_NUMBERS, {
      interpolation: "linear",
      interpolateUnverifiedBand: true,
    });
    expect(bridged.kind).toBe("table");
    if (bridged.kind !== "table") throw new Error("wrong kind");
    expect(bridged.points.length).toBe(24);
    expect(bridged.interpolation).toBe("linear");
  });

  it("reports the unverified band", () => {
    const band = unverifiedMachBand(M549);
    expect(band[0]).toBe(1);
    // 1 + 0.37 τ^1.85 with τ = (1 − 0.09)/3.01.
    expect(Math.abs(band[1] - (1 + 0.37 * (0.91 / 3.01) ** 1.85))).toBeLessThan(1e-12);
    expect(estimateDrag(M549, [2]).unverifiedMachBand).toEqual(band);
  });

  it("treats a zero-length boattail with a cylinder base as none", () => {
    const { boattailLength: _l, baseDiameter: _d, ...plain } = M549;
    const none = estimateDrag({ ...M549, boattailLength: 0, baseDiameter: 1 }, [2]);
    expect(none.components).toEqual(estimateDrag(plain, [2]).components);
  });

  it("refuses noses blunter than a hemisphere", () => {
    const error = thrown(() => estimateDrag({ ...M549, noseLength: 0.45, meplatDiameter: 0 }, [2]));
    expect(error).toBeInstanceOf(InvalidInputError);
    expect((error as InvalidInputError).kind).toBe("InvalidParameter");
  });

  it("reports the source program's warnings", () => {
    const estimate = estimateDrag({ ...M549, noseLength: 0.9 }, [2]);
    expect(estimate.warnings).toEqual(["noseTooShortOrBlunt"]);
  });

  it("refuses the unverified band above Mach 1", () => {
    const error = thrown(() => estimateDrag(M549, [1.01]));
    expect(error).toBeInstanceOf(OutOfRangeError);
    expect((error as OutOfRangeError).kind).toBe("DragEstimateMachUnverified");
    const details = (error as OutOfRangeError).details;
    if (details.kind !== "DragEstimateMachUnverified") throw new Error("wrong kind");
    expect(details.mach).toBe(1.01);
    expect(details.min).toBe(1);
    // 1 + 0.37 τ^1.85 with τ = (1 − 0.09)/3.01.
    expect(Math.abs(details.max - (1 + 0.37 * (0.91 / 3.01) ** 1.85))).toBeLessThan(1e-12);
  });

  it("rejects invalid geometry and Mach numbers", () => {
    const outside = thrown(() => estimateDrag({ ...M549, referenceDiameter: 0.5 }, [2]));
    expect(outside).toBeInstanceOf(InvalidInputError);
    expect((outside as InvalidInputError).kind).toBe("InvalidParameter");
    const mach = thrown(() => estimateDrag(M549, [5.5]));
    expect((mach as InvalidInputError).kind).toBe("InvalidParameter");
    const { baseDiameter: _omitted, ...halfBoattail } = M549;
    const half = thrown(() => estimateDrag(halfBoattail, [2]));
    expect(half).toBeInstanceOf(InvalidInputError);
    expect((half as InvalidInputError).kind).toBe("InvalidInput");
  });
});
