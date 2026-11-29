// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Unit conversions to and from the SI units used by every function in this
// package. `fromX` converts a value in unit X to SI; `toX` converts an SI
// value to unit X. The factors and the order of operations are the same as
// in the Rust library's `units` module, so conversions give identical
// results in both.
//
// Factors are exact where an exact definition exists (NIST Special
// Publication 811, 2008 edition, Appendix B.8): inch, foot, yard, mile,
// grain, pound, mile per hour and the Fahrenheit and Rankine relations. The
// conventional inch and millimetre of mercury are SP 811's rounded factors
// (relative rounding below 2e-7). Degree and minute of arc are π/180 rad
// and π/10 800 rad (BIPM, The International System of Units, 9th edition,
// Table 8).

/** Metres in one international inch (exact). */
const METERS_PER_INCH = 0.0254;
/** Metres in one international foot (exact). */
const METERS_PER_FOOT = 0.3048;
/** Metres in one international yard (exact). */
const METERS_PER_YARD = 0.9144;
/** Metres in one international mile (exact). */
const METERS_PER_MILE = 1609.344;
/** Kilograms in one avoirdupois pound (exact). */
const KILOGRAMS_PER_POUND = 0.45359237;
/** Kilograms in one grain (exact). */
const KILOGRAMS_PER_GRAIN = 6.479891e-5;
/** Metres per second in one mile per hour (exact). */
const METERS_PER_SECOND_PER_MPH = 0.44704;
/** Pascals in one conventional inch of mercury (SP 811, rounded). */
const PASCALS_PER_INCH_OF_MERCURY = 3386.389;
/** Pascals in one conventional millimetre of mercury (SP 811, rounded). */
const PASCALS_PER_MILLIMETER_OF_MERCURY = 133.3224;
/** Kelvin at 0 °C (exact). */
const KELVIN_AT_ZERO_CELSIUS = 273.15;
/** Rankine at 0 °F (exact). */
const RANKINE_AT_ZERO_FAHRENHEIT = 459.67;
/** Rankine degrees per kelvin (exact). */
const RANKINE_PER_KELVIN = 1.8;

/** Standard acceleration of gravity g_n, 9.806 65 m/s² (exact by definition). */
export const STANDARD_GRAVITY = 9.80665;

const PASCALS_PER_PSI = (KILOGRAMS_PER_POUND * STANDARD_GRAVITY) / (METERS_PER_INCH * METERS_PER_INCH);
const DENSITY_PER_POUND_PER_CUBIC_FOOT =
  KILOGRAMS_PER_POUND / (METERS_PER_FOOT * METERS_PER_FOOT * METERS_PER_FOOT);
const AREAL_DENSITY_PER_POUND_PER_SQUARE_INCH = KILOGRAMS_PER_POUND / (METERS_PER_INCH * METERS_PER_INCH);
const JOULES_PER_FOOT_POUND = METERS_PER_FOOT * KILOGRAMS_PER_POUND * STANDARD_GRAVITY;

// Length (metres).

/** Kilometres to metres. */
export const fromKilometers = (value: number): number => value * 1000;
/** Metres to kilometres. */
export const toKilometers = (meters: number): number => meters / 1000;
/** Centimetres to metres. */
export const fromCentimeters = (value: number): number => value / 100;
/** Metres to centimetres. */
export const toCentimeters = (meters: number): number => meters * 100;
/** Millimetres to metres. */
export const fromMillimeters = (value: number): number => value / 1000;
/** Metres to millimetres. */
export const toMillimeters = (meters: number): number => meters * 1000;
/** Inches to metres (1 in = 0.0254 m exactly). */
export const fromInches = (value: number): number => value * METERS_PER_INCH;
/** Metres to inches. */
export const toInches = (meters: number): number => meters / METERS_PER_INCH;
/** Feet to metres (1 ft = 0.3048 m exactly). */
export const fromFeet = (value: number): number => value * METERS_PER_FOOT;
/** Metres to feet. */
export const toFeet = (meters: number): number => meters / METERS_PER_FOOT;
/** Yards to metres (1 yd = 0.9144 m exactly). */
export const fromYards = (value: number): number => value * METERS_PER_YARD;
/** Metres to yards. */
export const toYards = (meters: number): number => meters / METERS_PER_YARD;
/** Miles to metres (1 mi = 1609.344 m exactly). */
export const fromMiles = (value: number): number => value * METERS_PER_MILE;
/** Metres to miles. */
export const toMiles = (meters: number): number => meters / METERS_PER_MILE;

// Velocity (metres per second).

/** Feet per second to m/s (exact). */
export const fromFeetPerSecond = (value: number): number => value * METERS_PER_FOOT;
/** m/s to feet per second. */
export const toFeetPerSecond = (metersPerSecond: number): number => metersPerSecond / METERS_PER_FOOT;
/** Kilometres per hour to m/s. */
export const fromKilometersPerHour = (value: number): number => value / 3.6;
/** m/s to kilometres per hour. */
export const toKilometersPerHour = (metersPerSecond: number): number => metersPerSecond * 3.6;
/** Miles per hour to m/s (1 mph = 0.44704 m/s exactly). */
export const fromMilesPerHour = (value: number): number => value * METERS_PER_SECOND_PER_MPH;
/** m/s to miles per hour. */
export const toMilesPerHour = (metersPerSecond: number): number => metersPerSecond / METERS_PER_SECOND_PER_MPH;

// Mass (kilograms).

/** Grams to kilograms. */
export const fromGrams = (value: number): number => value / 1000;
/** Kilograms to grams. */
export const toGrams = (kilograms: number): number => kilograms * 1000;
/** Grains to kilograms (1 gr = 64.798 91 mg exactly). */
export const fromGrains = (value: number): number => value * KILOGRAMS_PER_GRAIN;
/** Kilograms to grains. */
export const toGrains = (kilograms: number): number => kilograms / KILOGRAMS_PER_GRAIN;
/** Pounds to kilograms (1 lb = 0.453 592 37 kg exactly). */
export const fromPounds = (value: number): number => value * KILOGRAMS_PER_POUND;
/** Kilograms to pounds. */
export const toPounds = (kilograms: number): number => kilograms / KILOGRAMS_PER_POUND;

// Time (seconds).

/** Milliseconds to seconds. */
export const fromMilliseconds = (value: number): number => value / 1000;
/** Seconds to milliseconds. */
export const toMilliseconds = (seconds: number): number => seconds * 1000;

// Angle (radians).

/** Degrees to radians (π/180 rad each). */
export const fromDegrees = (value: number): number => value * (Math.PI / 180);
/** Radians to degrees. */
export const toDegrees = (radians: number): number => radians * (180 / Math.PI);
/** Minutes of arc (MOA) to radians (π/10 800 rad each). */
export const fromMoa = (value: number): number => value * (Math.PI / 10800);
/** Radians to minutes of arc (MOA). */
export const toMoa = (radians: number): number => radians * (10800 / Math.PI);
/** Milliradians to radians. */
export const fromMilliradians = (value: number): number => value / 1000;
/** Radians to milliradians. */
export const toMilliradians = (radians: number): number => radians * 1000;
/** NATO mils (6400 per full circle) to radians. */
export const fromNatoMils = (value: number): number => value * ((2 * Math.PI) / 6400);
/** Radians to NATO mils. */
export const toNatoMils = (radians: number): number => radians * (6400 / (2 * Math.PI));

// Temperature (kelvin). These convert temperatures, not differences.

/** Degrees Celsius to kelvin. */
export const fromCelsius = (value: number): number => value + KELVIN_AT_ZERO_CELSIUS;
/** Kelvin to degrees Celsius. */
export const toCelsius = (kelvin: number): number => kelvin - KELVIN_AT_ZERO_CELSIUS;
/** Degrees Fahrenheit to kelvin (exact). */
export const fromFahrenheit = (value: number): number => (value + RANKINE_AT_ZERO_FAHRENHEIT) / RANKINE_PER_KELVIN;
/** Kelvin to degrees Fahrenheit. */
export const toFahrenheit = (kelvin: number): number => kelvin * RANKINE_PER_KELVIN - RANKINE_AT_ZERO_FAHRENHEIT;
/** Degrees Rankine to kelvin (exact). */
export const fromRankine = (value: number): number => value / RANKINE_PER_KELVIN;
/** Kelvin to degrees Rankine. */
export const toRankine = (kelvin: number): number => kelvin * RANKINE_PER_KELVIN;

// Pressure (pascals).

/** Hectopascals (millibars) to pascals. */
export const fromHectopascals = (value: number): number => value * 100;
/** Pascals to hectopascals. */
export const toHectopascals = (pascals: number): number => pascals / 100;
/** Kilopascals to pascals. */
export const fromKilopascals = (value: number): number => value * 1000;
/** Pascals to kilopascals. */
export const toKilopascals = (pascals: number): number => pascals / 1000;
/** Conventional inches of mercury to pascals (3386.389 Pa each; SP 811, rounded). */
export const fromInchesOfMercury = (value: number): number => value * PASCALS_PER_INCH_OF_MERCURY;
/** Pascals to conventional inches of mercury. */
export const toInchesOfMercury = (pascals: number): number => pascals / PASCALS_PER_INCH_OF_MERCURY;
/** Conventional millimetres of mercury to pascals (133.3224 Pa each; SP 811, rounded). */
export const fromMillimetersOfMercury = (value: number): number => value * PASCALS_PER_MILLIMETER_OF_MERCURY;
/** Pascals to conventional millimetres of mercury. */
export const toMillimetersOfMercury = (pascals: number): number => pascals / PASCALS_PER_MILLIMETER_OF_MERCURY;
/** Pounds-force per square inch to pascals (exact). */
export const fromPsi = (value: number): number => value * PASCALS_PER_PSI;
/** Pascals to pounds-force per square inch. */
export const toPsi = (pascals: number): number => pascals / PASCALS_PER_PSI;

// Density (kg/m³).

/** Pounds per cubic foot to kg/m³ (exact). */
export const fromPoundsPerCubicFoot = (value: number): number => value * DENSITY_PER_POUND_PER_CUBIC_FOOT;
/** kg/m³ to pounds per cubic foot. */
export const toPoundsPerCubicFoot = (kilogramsPerCubicMeter: number): number =>
  kilogramsPerCubicMeter / DENSITY_PER_POUND_PER_CUBIC_FOOT;

// Acceleration (m/s²).

/** Feet per second squared to m/s² (exact). */
export const fromFeetPerSecondSquared = (value: number): number => value * METERS_PER_FOOT;
/** m/s² to feet per second squared. */
export const toFeetPerSecondSquared = (metersPerSecondSquared: number): number =>
  metersPerSecondSquared / METERS_PER_FOOT;

// Areal density, such as ballistic coefficients (kg/m²).

/** Pounds (mass) per square inch to kg/m² (exact); published ballistic coefficients use lb/in². */
export const fromPoundsPerSquareInch = (value: number): number => value * AREAL_DENSITY_PER_POUND_PER_SQUARE_INCH;
/** kg/m² to pounds (mass) per square inch. */
export const toPoundsPerSquareInch = (kilogramsPerSquareMeter: number): number =>
  kilogramsPerSquareMeter / AREAL_DENSITY_PER_POUND_PER_SQUARE_INCH;

// Energy (joules).

/** Foot-pounds (foot pound-force) to joules (exact). */
export const fromFootPounds = (value: number): number => value * JOULES_PER_FOOT_POUND;
/** Joules to foot-pounds. */
export const toFootPounds = (joules: number): number => joules / JOULES_PER_FOOT_POUND;

// Temperature sensitivity ((m/s)/K).

/** Feet per second per degree Fahrenheit to (m/s)/K (exact). */
export const fromFeetPerSecondPerFahrenheit = (value: number): number => value * METERS_PER_FOOT * RANKINE_PER_KELVIN;
/** (m/s)/K to feet per second per degree Fahrenheit. */
export const toFeetPerSecondPerFahrenheit = (metersPerSecondPerKelvin: number): number =>
  metersPerSecondPerKelvin / (METERS_PER_FOOT * RANKINE_PER_KELVIN);

// Moment of inertia (kg·m²).

/** Pound (mass) square inches to kg·m² (exact). */
export const fromPoundSquareInches = (value: number): number =>
  value * (KILOGRAMS_PER_POUND * METERS_PER_INCH * METERS_PER_INCH);
/** kg·m² to pound (mass) square inches. */
export const toPoundSquareInches = (kilogramSquareMeters: number): number =>
  kilogramSquareMeters / (KILOGRAMS_PER_POUND * METERS_PER_INCH * METERS_PER_INCH);
/** Pound (mass) square feet to kg·m² (exact). */
export const fromPoundSquareFeet = (value: number): number =>
  value * (KILOGRAMS_PER_POUND * METERS_PER_FOOT * METERS_PER_FOOT);
/** kg·m² to pound (mass) square feet. */
export const toPoundSquareFeet = (kilogramSquareMeters: number): number =>
  kilogramSquareMeters / (KILOGRAMS_PER_POUND * METERS_PER_FOOT * METERS_PER_FOOT);

// Angular velocity (rad/s).

/** Revolutions per minute to rad/s (2π/60 each, exact by definition). */
export const fromRevolutionsPerMinute = (value: number): number => value * ((2 * Math.PI) / 60);
/** rad/s to revolutions per minute. */
export const toRevolutionsPerMinute = (radiansPerSecond: number): number => radiansPerSecond / ((2 * Math.PI) / 60);
/** Revolutions per second to rad/s (2π each, exact by definition). */
export const fromRevolutionsPerSecond = (value: number): number => value * (2 * Math.PI);
/** rad/s to revolutions per second. */
export const toRevolutionsPerSecond = (radiansPerSecond: number): number => radiansPerSecond / (2 * Math.PI);
