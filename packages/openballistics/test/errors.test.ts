// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Errors from the library arrive as Error subclasses with a stable `kind`
// and the error's fields in `details`.

import { beforeAll, describe, expect, it } from "vitest";
import {
  type Atmosphere,
  ConvergenceError,
  type DragModel,
  type ErrorDetails,
  InvalidInputError,
  type Model,
  OpenBallisticsError,
  OutOfRangeError,
  type Shot,
  TrajectoryError,
  type SpinProperties,
  aerodynamicJump,
  airAt,
  dragCoefficient,
  linearStabilityFromParameters,
  init,
  lead,
  muzzleVelocityAt,
  normalGravity,
  trajectory,
} from "../src/index.js";
import { fromThrown } from "../src/errors.js";

beforeAll(() => init());

const shot: Shot = {
  projectile: { drag: { kind: "table", points: [[0, 0.2], [3, 0.3]] }, ballisticCoefficient: { value: 300 } },
  atmosphere: { kind: "standard" },
  muzzleVelocity: 800,
};

function thrownBy(f: () => unknown): OpenBallisticsError {
  try {
    f();
  } catch (error) {
    expect(error).toBeInstanceOf(OpenBallisticsError);
    expect(error).toBeInstanceOf(Error);
    return error as OpenBallisticsError;
  }
  throw new Error("expected an error");
}

function expectKind<K extends ErrorDetails["kind"]>(
  error: OpenBallisticsError,
  category: typeof OpenBallisticsError,
  kind: K,
): Extract<ErrorDetails, { kind: K }> {
  expect(error).toBeInstanceOf(category);
  expect(error.name).toBe(category.name);
  expect(error.kind).toBe(kind);
  expect(error.details.kind).toBe(kind);
  expect(error.message.length).toBeGreaterThan(0);
  return error.details as Extract<ErrorDetails, { kind: K }>;
}

describe("invalid input", () => {
  it("rejects an unknown field", () => {
    const error = thrownBy(() => trajectory({ ...shot, elevaton: 0.01 } as unknown as Shot, [100]));
    expectKind(error, InvalidInputError, "InvalidInput");
    expect(error.message).toMatch(/unknown field `elevaton`/);
  });

  it("rejects an unknown field inside a tagged object", () => {
    const error = thrownBy(() => airAt({ kind: "standard", altitude: 0 } as unknown as Atmosphere, 0));
    expectKind(error, InvalidInputError, "InvalidInput");
  });

  it("rejects a missing field", () => {
    const error = thrownBy(() => trajectory({ muzzleVelocity: 800 } as unknown as Shot, [100]));
    expectKind(error, InvalidInputError, "InvalidInput");
    expect(error.message).toMatch(/missing field `projectile`/);
  });

  it("rejects an unknown kind", () => {
    const error = thrownBy(() => airAt({ kind: "tropical" } as unknown as Atmosphere, 0));
    expectKind(error, InvalidInputError, "InvalidInput");
  });

  it("rejects a malformed table row", () => {
    const drag = { kind: "table", points: [[0, 0.2, 1], [3, 0.3]] } as unknown as DragModel;
    expectKind(thrownBy(() => dragCoefficient(drag, 1)), InvalidInputError, "InvalidInput");
  });

  it("rejects an inconsistent combination of fields", () => {
    const projectile = { drag: shot.projectile.drag, ballisticCoefficient: { value: 300 }, diameter: 0.008 };
    const error = thrownBy(() => trajectory({ ...shot, projectile } as unknown as Shot, [100]));
    expectKind(error, InvalidInputError, "InvalidInput");
  });

  it("rejects a non-integer step limit", () => {
    expectKind(thrownBy(() => trajectory({ ...shot, maxSteps: 1.5 }, [100])), InvalidInputError, "InvalidInput");
  });

  it("reports an invalid parameter with its name and valid range", () => {
    const error = thrownBy(() => trajectory({ ...shot, projectile: { ...shot.projectile, mass: -1 } } as Shot, [100]));
    const details = expectKind(error, InvalidInputError, "InvalidParameter");
    expect(details.parameter).toBe("mass");
    expect(details.value).toBe(-1);
    expect(details.expected).toMatch(/positive/);
  });

  it("reports a non-finite value", () => {
    const details = expectKind(
      thrownBy(() => trajectory({ ...shot, muzzleVelocity: Number.NaN }, [100])),
      InvalidInputError,
      "InvalidParameter",
    );
    expect(details.value).toBeNaN();
  });

  it("reports an invalid drag table with its row", () => {
    const drag: DragModel = { kind: "table", points: [[1, 0.2], [0.5, 0.3]] };
    const details = expectKind(thrownBy(() => dragCoefficient(drag, 0.7)), InvalidInputError, "InvalidDragTable");
    expect(details.row).toBe(1);
  });
});

describe("out of range", () => {
  it("reports a Mach number outside the drag table", () => {
    const projectile: Shot["projectile"] = {
      drag: { kind: "table", points: [[0, 0.2], [0.85, 0.2]] },
      ballisticCoefficient: { value: 300 },
    };
    const details = expectKind(
      thrownBy(() => trajectory({ ...shot, projectile }, [100])),
      OutOfRangeError,
      "MachOutOfRange",
    );
    expect(details.mach).toBeGreaterThan(0.85);
    expect(details.min).toBe(0);
    expect(details.max).toBe(0.85);
  });

  it("reports a Mach number outside an analytic drag function", () => {
    // The Ingalls law ends at 3600 ft/s and Miller's sphere law at
    // 4481.1 ft/s (Mach 3600/1120.27 and 4481.1/1120.27).
    let details = expectKind(
      thrownBy(() => dragCoefficient({ kind: "ingalls" }, 3.5)),
      OutOfRangeError,
      "MachOutOfRange",
    );
    expect(details.min).toBe(0);
    expect(details.max).toBe(3600 / 1120.27);
    details = expectKind(
      thrownBy(() => dragCoefficient({ kind: "smallSphere" }, 0)),
      OutOfRangeError,
      "MachOutOfRange",
    );
    expect(details.min).toBe(1 / 1120.27);
    expect(details.max).toBe(4481.1 / 1120.27);
    // The G1 table runs from v²/100 = 1 to 32900 (v in m/s), with Mach
    // number v / (1120.27 ft/s × 0.3048 m/ft).
    for (const mach of [0, 5.4]) {
      details = expectKind(thrownBy(() => dragCoefficient({ kind: "g1" }, mach)), OutOfRangeError, "MachOutOfRange");
      expect(details.min).toBe(10 / (1120.27 * 0.3048));
      expect(details.max).toBe(Math.sqrt(3_290_000) / (1120.27 * 0.3048));
    }
    // The G2, G5, G6, G7 and G8 tables run from Mach 0 to 5.
    for (const kind of ["g2", "g5", "g6", "g7", "g8"] as const) {
      for (const mach of [-0.01, 5.01]) {
        details = expectKind(thrownBy(() => dragCoefficient({ kind }, mach)), OutOfRangeError, "MachOutOfRange");
        expect(details.mach).toBe(mach);
        expect(details.min).toBe(0);
        expect(details.max).toBe(5);
      }
    }
  });

  it("reports an altitude outside the atmosphere", () => {
    const details = expectKind(thrownBy(() => airAt({ kind: "standard" }, 100_000)), OutOfRangeError, "AltitudeOutOfRange");
    expect(details.altitude).toBe(100_000);
    expect(details.max).toBe(80_000);
  });

  it("reports a height outside the normal gravity model", () => {
    const details = expectKind(thrownBy(() => normalGravity(0.5, 100_001)), OutOfRangeError, "GravityHeightOutOfRange");
    expect(details.height).toBe(100_001);
    expect(details.min).toBe(-1000);
    expect(details.max).toBe(100_000);
    const climbing = expectKind(
      thrownBy(() =>
        trajectory(
          {
            ...shot,
            atmosphere: { kind: "uniform", density: 0, speedOfSound: 340, temperature: 288.15 },
            muzzleVelocity: 300,
            elevation: 1.4,
            normalGravity: { latitude: 0.5, ellipsoidalHeight: 99_990, azimuth: 0 },
          },
          [100],
        ),
      ),
      OutOfRangeError,
      "GravityHeightOutOfRange",
    );
    expect(climbing.height).toBeGreaterThan(100_000);
  });

  it("rejects constant and normal gravity together", () => {
    const error = thrownBy(() =>
      trajectory({ ...shot, gravity: 9.8, normalGravity: { latitude: 0, ellipsoidalHeight: 0, azimuth: 0 } }, [100]),
    );
    expectKind(error, InvalidInputError, "InvalidInput");
  });

  it("reports an invalid latitude for normal gravity", () => {
    const details = expectKind(thrownBy(() => normalGravity(2, 0)), InvalidInputError, "InvalidParameter");
    expect(details.parameter).toBe("latitude");
  });

  it("reports a height outside the wind profile", () => {
    const wind: Shot["wind"] = {
      kind: "heightProfile",
      points: [
        [-1, { kind: "constant" }],
        [1, { kind: "constant", crossrange: 1 }],
      ],
    };
    const details = expectKind(
      thrownBy(() => trajectory({ ...shot, wind }, [1500])),
      OutOfRangeError,
      "WindHeightOutOfRange",
    );
    expect(details.min).toBe(-1);
    expect(details.max).toBe(1);
  });

  it("reports a temperature outside the muzzle velocity table", () => {
    const details = expectKind(
      thrownBy(() => muzzleVelocityAt({ kind: "table", points: [[280, 800], [300, 820]] }, 310)),
      OutOfRangeError,
      "TemperatureOutOfRange",
    );
    expect(details.temperature).toBe(310);
  });
});

describe("trajectory and convergence", () => {
  it("reports a projectile that stops moving downrange", () => {
    // A steep shot into a strong headwind is carried back toward the shooter.
    const details = expectKind(
      thrownBy(() => trajectory({ ...shot, elevation: 1.2, wind: { kind: "constant", downrange: -60 } }, [20_000])),
      TrajectoryError,
      "NotMovingDownrange",
    );
    expect(details.range).toBeGreaterThan(0);
    expect(details.range).toBeLessThan(20_000);
  });

  it("maps a projectile sliding along a wind discontinuity", () => {
    // Practically unreachable through the bound wind models: it needs the
    // projectile to reach a range-segment start (at least 1e-9 m from the
    // muzzle) at a horizontal speed that the wind beyond stops within about
    // 1e-13 m, so the mapping is checked on the thrown object.
    const thrown = fromThrown({
      name: "OpenBallisticsError",
      kind: "WindBoundarySliding",
      message: "sliding",
      horizontalRange: 12.5,
      time: 0.25,
    });
    expect(thrown).toBeInstanceOf(OpenBallisticsError);
    const details = expectKind(thrown as OpenBallisticsError, TrajectoryError, "WindBoundarySliding");
    expect(details.horizontalRange).toBe(12.5);
    expect(details.time).toBe(0.25);
  });

  it("reports the step limit", () => {
    const details = expectKind(
      thrownBy(() => trajectory({ ...shot, maxSteps: 10 }, [1000])),
      ConvergenceError,
      "TooManySteps",
    );
    expect(details.limit).toBe(10);
  });

  it("rejects lead for a canted rifle", () => {
    const details = expectKind(thrownBy(() => lead({ ...shot, cant: 0.1 }, 300, 2)), InvalidInputError, "InvalidParameter");
    expect(details.parameter).toBe("cant");
  });
});

describe("spin and stability", () => {
  const spin: SpinProperties = {
    mass: 0.0109,
    diameter: 0.0078232,
    axialMomentOfInertia: 7.2e-8,
    transverseMomentOfInertia: 5.4e-7,
    twist: { length: 0.3048, direction: "right" },
    liftForce: { points: [[0, 1.7], [3, 2.8]] },
    overturningMoment: { points: [[0, 3.0], [3, 2.6]] },
  };
  const conditions = { muzzleVelocity: 800, mach: 2.3, density: 1.2, crosswind: 4 };

  it("reports missing coefficient tables", () => {
    const { liftForce: _liftForce, ...noLift } = spin;
    const details = expectKind(
      thrownBy(() => aerodynamicJump(noLift, conditions)),
      InvalidInputError,
      "MissingProjectileData",
    );
    expect(details.data).toContain("lift");
  });

  it("reports an invalid coefficient table", () => {
    const details = expectKind(
      thrownBy(() => aerodynamicJump({ ...spin, liftForce: { points: [[0, 1.7]] } }, conditions)),
      InvalidInputError,
      "InvalidCoefficientTable",
    );
    expect(details.row).toBe(0);
  });

  it("reports a gyroscopically unstable projectile", () => {
    const details = expectKind(
      thrownBy(() => aerodynamicJump({ ...spin, twist: { length: 1.5, direction: "right" } }, conditions)),
      OutOfRangeError,
      "GyroscopicallyUnstable",
    );
    expect(details.stabilityFactor).toBeLessThan(1);
  });

  it("rejects an unknown twist direction", () => {
    const twist = { length: 0.3, direction: "clockwise" } as unknown as SpinProperties["twist"];
    expectKind(thrownBy(() => aerodynamicJump({ ...spin, twist }, conditions)), InvalidInputError, "InvalidInput");
  });

  it("rejects a zero overturning moment", () => {
    const details = expectKind(
      thrownBy(() =>
        linearStabilityFromParameters({
          densityFactor: 2e-5,
          axialInertiaFactor: 9,
          transverseInertiaFactor: 1.2,
          spinRatio: 0.16,
          coefficients: { drag: 0.3, liftForce: 2.7, overturningMoment: 0, pitchDamping: -8, magnusMoment: 0 },
        }),
      ),
      InvalidInputError,
      "InvalidParameter",
    );
    expect(details.parameter).toBe("overturning moment coefficient");
  });
});

describe("modified point-mass model", () => {
  const spin: SpinProperties = {
    mass: 0.0109,
    diameter: 0.0078232,
    axialMomentOfInertia: 7.2e-8,
    transverseMomentOfInertia: 5.4e-7,
    twist: { length: 0.3048, direction: "right" },
    spinDamping: { points: [[0, -0.015], [3, -0.007]] },
    liftForce: { points: [[0, 1.7], [3, 2.8]] },
    overturningMoment: { points: [[0, 3.0], [3, 2.6]] },
    magnusMoment: { points: [[0, -2.6], [3, -0.3]] },
  };
  const modified: Shot = {
    projectile: { drag: { kind: "table", points: [[0, 0.2], [3, 0.3]] }, mass: 0.0109, diameter: 0.0078232, formFactor: 1, spin },
    atmosphere: { kind: "standard" },
    muzzleVelocity: 800,
    model: { kind: "modifiedPointMass" },
  };

  it("reports a missing Magnus force table", () => {
    const details = expectKind(thrownBy(() => trajectory(modified, [100])), InvalidInputError, "MissingProjectileData");
    expect(details.data).toContain("Magnus force");
  });

  it("computes spin drift to the right for a right-hand twist", () => {
    const [point] = trajectory({ ...modified, model: { kind: "modifiedPointMass", yawOfRepose: "classical" } }, [500]);
    expect(point?.windage).toBeGreaterThan(0);
    expect(point?.yawOfRepose).toBeGreaterThan(0);
    expect(point?.yawOfReposeHorizontal).toBeGreaterThan(0);
  });

  it("reports a yaw beyond a yaw-dependent table", () => {
    const narrow: SpinProperties = {
      ...spin,
      magnusForce: { points: [[0, 0], [3, 0]] },
      yawDependentMagnusMoment: {
        rows: [
          { mach: 0, points: [[0, -2.6], [1e-7, -2.6]] },
          { mach: 3, points: [[0, -0.3], [1e-7, -0.3]] },
        ],
      },
    };
    const details = expectKind(
      thrownBy(() => trajectory({ ...modified, projectile: { ...modified.projectile, spin: narrow } }, [100])),
      OutOfRangeError,
      "YawOutOfRange",
    );
    expect(details.max).toBe(1e-7);
    expect(details.yaw).toBeGreaterThan(1e-7);
  });

  it("reports a yaw of repose above the limit", () => {
    const withForce: SpinProperties = { ...spin, magnusForce: { points: [[0, 0], [3, 0]] } };
    const details = expectKind(
      thrownBy(() =>
        trajectory({ ...modified, projectile: { ...modified.projectile, spin: withForce }, yawOfReposeLimit: 1e-9 }, [100]),
      ),
      OutOfRangeError,
      "YawOfReposeTooLarge",
    );
    expect(details.max).toBeCloseTo(1e-9, 20);
    expect(details.yaw).toBeGreaterThan(1e-9);
  });

  it("rejects an unknown yaw-of-repose formula", () => {
    const model = { kind: "modifiedPointMass", yawOfRepose: "empirical" } as unknown as Model;
    expectKind(thrownBy(() => trajectory({ ...modified, model }, [100])), InvalidInputError, "InvalidInput");
  });
});
