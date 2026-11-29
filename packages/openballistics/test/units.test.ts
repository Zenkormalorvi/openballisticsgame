// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The unit helpers against the definitions of the units (NIST SP 811,
// Appendix B.8; BIPM SI Brochure, 9th edition, Table 8): the same
// identities as the Rust library's unit tests.

import { describe, expect, it } from "vitest";
import { units } from "../src/index.js";

const rel = (a: number, b: number): number => Math.abs((a - b) / b);

describe("units", () => {
  it("length definitions", () => {
    // 1 yd = 3 ft = 36 in; 1 mi = 1760 yd.
    expect(rel(units.toFeet(units.fromYards(1)), 3)).toBeLessThan(1e-15);
    expect(rel(units.toInches(units.fromYards(1)), 36)).toBeLessThan(1e-15);
    expect(rel(units.toYards(units.fromMiles(1)), 1760)).toBeLessThan(1e-15);
    expect(rel(units.toMillimeters(units.fromInches(1)), 25.4)).toBeLessThan(1e-15);
    expect(rel(units.fromKilometers(1), 1000)).toBe(0);
    expect(rel(units.fromCentimeters(254), units.fromInches(100))).toBeLessThan(1e-15);
  });

  it("mass definitions", () => {
    // 7000 grains = 1 lb = 453.592 37 g.
    expect(rel(units.toPounds(units.fromGrains(7000)), 1)).toBeLessThan(1e-15);
    expect(rel(units.toGrams(units.fromPounds(1)), 453.59237)).toBeLessThan(1e-15);
  });

  it("velocity definitions", () => {
    // 1 mph = 5280 ft / 3600 s.
    expect(rel(units.toFeetPerSecond(units.fromMilesPerHour(1)), 5280 / 3600)).toBeLessThan(1e-15);
    expect(rel(units.fromKilometersPerHour(36), 10)).toBeLessThan(1e-15);
  });

  it("temperature definitions", () => {
    expect(rel(units.toCelsius(units.fromFahrenheit(32)) + 1, 1)).toBeLessThan(1e-12);
    expect(rel(units.toCelsius(units.fromFahrenheit(212)), 100)).toBeLessThan(1e-13);
    expect(rel(units.toFahrenheit(units.fromCelsius(15)), 59)).toBeLessThan(1e-13);
    expect(rel(units.toFahrenheit(units.fromRankine(518.67)), 59)).toBeLessThan(1e-13);
  });

  it("angle definitions", () => {
    expect(rel(units.toMoa(units.fromDegrees(1)), 60)).toBeLessThan(1e-14);
    expect(rel(units.toNatoMils(units.fromDegrees(360)), 6400)).toBeLessThan(1e-14);
    expect(rel(units.toMilliradians(1), 1000)).toBeLessThan(1e-15);
  });

  it("pressure definitions", () => {
    // SP 811: psi = 6.894 757 E+03 Pa (rounded); 1 inHg = 25.4 mmHg.
    expect(rel(units.fromPsi(1), 6894.757)).toBeLessThan(1e-7);
    expect(rel(units.toMillimetersOfMercury(units.fromInchesOfMercury(1)), 25.4)).toBeLessThan(2e-7);
    expect(rel(units.fromHectopascals(1013.25), 101325)).toBeLessThan(1e-15);
    expect(rel(units.fromKilopascals(101.325), 101325)).toBeLessThan(1e-15);
  });

  it("density, areal density, energy and sensitivity definitions", () => {
    // SP 811: lb/ft³ = 1.601 846 E+01 kg/m³ (rounded).
    expect(rel(units.fromPoundsPerCubicFoot(1), 16.01846)).toBeLessThan(1e-6);
    // 1 lb/in² = 0.453 592 37 / 0.000 645 16 kg/m².
    expect(rel(units.fromPoundsPerSquareInch(1), 0.45359237 / 0.00064516)).toBeLessThan(1e-15);
    // SP 811: ft·lbf = 1.355 818 E+00 J (rounded).
    expect(rel(units.fromFootPounds(1), 1.355818)).toBeLessThan(1e-6);
    // 1 (ft/s)/°F = 0.3048 × 1.8 (m/s)/K = 0.548 64 (m/s)/K.
    expect(rel(units.fromFeetPerSecondPerFahrenheit(1), 0.54864)).toBeLessThan(1e-15);
    expect(rel(units.toFeetPerSecondSquared(units.STANDARD_GRAVITY), 9.80665 / 0.3048)).toBeLessThan(1e-15);
  });

  it("moment of inertia and angular velocity definitions", () => {
    // 1 lb·in² = 0.453 592 37 kg × (0.0254 m)²; 1 lb·ft² = 144 lb·in²;
    // 1 rev/min = 2π/60 rad/s.
    expect(rel(units.fromPoundSquareInches(1), 0.45359237 * 0.0254 * 0.0254)).toBeLessThan(1e-15);
    expect(rel(units.toPoundSquareInches(units.fromPoundSquareFeet(1)), 144)).toBeLessThan(1e-14);
    expect(rel(units.fromRevolutionsPerMinute(60), 2 * Math.PI)).toBeLessThan(1e-15);
    expect(rel(units.toRevolutionsPerSecond(2 * Math.PI), 1)).toBeLessThan(1e-15);
  });

  it("round trips", () => {
    const x = 123.456789;
    const pairs: [(v: number) => number, (v: number) => number][] = [
      [units.fromYards, units.toYards],
      [units.fromFeetPerSecond, units.toFeetPerSecond],
      [units.fromGrains, units.toGrains],
      [units.fromMoa, units.toMoa],
      [units.fromMilliradians, units.toMilliradians],
      [units.fromInchesOfMercury, units.toInchesOfMercury],
      [units.fromPoundsPerSquareInch, units.toPoundsPerSquareInch],
      [units.fromMilliseconds, units.toMilliseconds],
      [units.fromPoundSquareInches, units.toPoundSquareInches],
      [units.fromRevolutionsPerMinute, units.toRevolutionsPerMinute],
    ];
    for (const [from, to] of pairs) expect(rel(to(from(x)), x)).toBeLessThan(1e-15);
    expect(rel(units.toFahrenheit(units.fromFahrenheit(x)), x)).toBeLessThan(1e-14);
  });
});
