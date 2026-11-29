// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The trajectory in a vacuum against its closed form. With no drag and
// constant gravity g, a projectile fired at speed v and elevation θ above a
// level line of sight through the muzzle reaches horizontal range x at
// t = x / (v cos θ), with height y = x tan θ − g x² / (2 v² cos² θ) and
// speed √((v cos θ)² + (v sin θ − g t)²).

import { beforeAll, describe, expect, it } from "vitest";
import { type Shot, init, trajectory, units } from "../src/index.js";

beforeAll(() => init());

const relative = (actual: number, expected: number): number => Math.abs(actual - expected) / Math.abs(expected);

describe("vacuum trajectory", () => {
  const v = 800;
  const theta = 0.05;
  const g = units.STANDARD_GRAVITY;
  const shot: Shot = {
    projectile: { drag: { kind: "constant", dragCoefficient: 0.3 }, ballisticCoefficient: { value: 400 } },
    atmosphere: { kind: "uniform", density: 0, speedOfSound: 340, temperature: 288.15 },
    muzzleVelocity: v,
    elevation: theta,
  };

  it("matches the closed form to 1e-9 relative", () => {
    const ranges = [100, 250, 500, 1000, 2000, 3000];
    const table = trajectory(shot, ranges);
    expect(table).toHaveLength(ranges.length);
    table.forEach((p, i) => {
      const x = ranges[i] ?? Number.NaN;
      const vx = v * Math.cos(theta);
      const t = x / vx;
      const vy = v * Math.sin(theta) - g * t;
      const y = x * Math.tan(theta) - (g * x * x) / (2 * vx * vx);
      expect(relative(p.range, x)).toBeLessThan(1e-12);
      expect(relative(p.horizontalRange, x)).toBeLessThan(1e-12);
      expect(relative(p.time, t)).toBeLessThan(1e-9);
      expect(relative(p.height, y)).toBeLessThan(1e-9);
      expect(relative(p.heightAboveLineOfSight, y)).toBeLessThan(1e-9);
      expect(relative(p.velocity, Math.hypot(vx, vy))).toBeLessThan(1e-9);
      expect(p.windage).toBe(0);
      expect(p.energy).toBeUndefined();
    });
  });

  it("reports the muzzle at range zero", () => {
    const [muzzle] = trajectory(shot, [0]);
    expect(muzzle?.time).toBe(0);
    expect(muzzle?.velocity).toBe(v);
  });

  it("reports kinetic energy ½ m v² when the mass is known", () => {
    const mass = 0.01;
    const [p] = trajectory({ ...shot, projectile: { ...shot.projectile, mass } }, [0]);
    expect(relative(p?.energy ?? Number.NaN, 0.5 * mass * v * v)).toBeLessThan(1e-15);
  });
});
