// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// A trajectory table for a .45 pistol bullet with a constant drag
// coefficient of 0.205 below Mach 0.85 and a ballistic coefficient of
// 0.161 lb/in² (inputs from R. L. McCoy, Modern Exterior Ballistics,
// Example 8.2), fired at 860 ft/s with the sight 0.56 in above the bore and
// 12.59 MOA of elevation, in the Army Standard Metro atmosphere.
//
// Run with `node quick-start.ts` (Node 22.18 or later).

import { type Shot, init, trajectory, units } from "openballistics";

await init();

const shot: Shot = {
  projectile: {
    drag: { kind: "table", points: [[0, 0.205], [0.85, 0.205]] },
    ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.161) },
    mass: units.fromGrains(230),
  },
  atmosphere: { kind: "armyStandardMetro" },
  muzzleVelocity: units.fromFeetPerSecond(860),
  elevation: units.fromMoa(12.59),
  sightHeight: units.fromInches(0.56),
};

const ranges = Array.from({ length: 9 }, (_, i) => units.fromYards(25 * i));
for (const point of trajectory(shot, ranges)) {
  console.log(
    `${units.toYards(point.range).toFixed(0).padStart(4)} yd  ` +
      `${units.toInches(point.heightAboveLineOfSight).toFixed(2).padStart(7)} in  ` +
      `${units.toFeetPerSecond(point.velocity).toFixed(1).padStart(6)} ft/s`,
  );
}
