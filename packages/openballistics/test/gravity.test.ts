// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// WGS 84 normal gravity against the printed values of NIMA TR8350.2,
// 3rd ed. with Amendment 1, Table 3.4 (γ_e = 9.7803253359 m/s² on the
// equator) and its Somigliana formula (4-1) with the printed γ_e,
// k = 0.00193185265241 (Table 3.4) and e² = 6.69437999014e-3 (Table 3.3).
// Somigliana's formula is exact on the ellipsoid; the printed constants
// differ from those of the closed form by their rounding: γ_e by 4.0e-13
// relative, k by 4.8e-14, e² by 1.3e-16, together under 4.5e-13 relative
// in γ, so 1e-12 is allowed.

import { beforeAll, describe, expect, it } from "vitest";
import { init, normalGravity } from "../src/index.js";

beforeAll(() => init());

const GAMMA_E = 9.7803253359;
const K = 0.00193185265241;
const E2 = 6.69437999014e-3;

describe("normal gravity", () => {
  it("reproduces the printed equatorial gravity", () => {
    expect(Math.abs(normalGravity(0, 0) - GAMMA_E)).toBeLessThanOrEqual(5e-11);
  });

  it("equals Somigliana's formula on the ellipsoid", () => {
    for (const degrees of [-60, 15, 45, 75]) {
      const s2 = Math.sin((degrees * Math.PI) / 180) ** 2;
      const expected = (GAMMA_E * (1 + K * s2)) / Math.sqrt(1 - E2 * s2);
      const actual = normalGravity((degrees * Math.PI) / 180, 0);
      expect(Math.abs(actual - expected) / expected).toBeLessThanOrEqual(1e-12);
    }
  });

  it("decreases with height", () => {
    expect(normalGravity(0.7, 1000)).toBeLessThan(normalGravity(0.7, 0));
  });
});
