// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The quick start for a browser bundle. The WebAssembly file is imported
// as an asset so that the bundler emits it and supplies its URL; with
// esbuild that is the `file` loader for `.wasm`:
//
//   esbuild browser.ts --bundle --format=esm --platform=browser \
//     --loader:.wasm=file --outdir=dist
//
// Then serve this directory and open browser.html.

import { type Shot, init, trajectory, units } from "openballistics";
import wasmUrl from "openballistics/openballistics_wasm_bg.wasm";

await init({ wasm: wasmUrl });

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
const lines = trajectory(shot, ranges).map(
  (point) =>
    `${units.toYards(point.range).toFixed(0).padStart(4)} yd  ` +
    `${units.toInches(point.heightAboveLineOfSight).toFixed(2).padStart(7)} in  ` +
    `${units.toFeetPerSecond(point.velocity).toFixed(1).padStart(6)} ft/s`,
);

const output = globalThis.document?.getElementById("output");
if (output) {
  output.textContent = lines.join("\n");
} else {
  for (const line of lines) console.log(line);
}
