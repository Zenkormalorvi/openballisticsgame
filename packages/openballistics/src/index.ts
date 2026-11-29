// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

/**
 * OpenBallistics: an exterior ballistics solver for small arms, compiled
 * to WebAssembly from the Rust library of the same name.
 *
 * Call {@link init} once before any other function. Every number passed
 * in or returned is in SI units (metres, seconds, kilograms, radians,
 * kelvin, pascals); the {@link units} helpers convert customary units.
 *
 * Results are approximate simulations of a physical model. Verify them
 * independently before any real-world use.
 *
 * @packageDocumentation
 */

import wasmInit, * as wasm from "../wasm/openballistics_wasm.js";
import { OpenBallisticsError, fromThrown } from "./errors.js";
import type {
  AerodynamicCoefficients,
  AerodynamicJump,
  Air,
  Atmosphere,
  DragEstimate,
  DragModel,
  EstimatedDragTableOptions,
  ErrorBudget,
  Impact,
  Lead,
  MonteCarloResult,
  Sensitivity,
  TruingConfiguration,
  TruingResult,
  TruingSettings,
  UncertaintyAnalysis,
  VelocityAt,
  LinearStability,
  MuzzleConditions,
  MuzzleVelocityRelation,
  ProjectileGeometry,
  Shot,
  SpinProperties,
  StabilityParameters,
  TrajectoryPoint,
  ZeroOffset,
  ZeroSolution,
} from "./types.js";

export * as units from "./units.js";
export { VERSION } from "./version.js";
export {
  ConvergenceError,
  InvalidInputError,
  OpenBallisticsError,
  OutOfRangeError,
  TrajectoryError,
} from "./errors.js";
export type { ErrorDetails, ErrorKind } from "./errors.js";
export type * from "./types.js";

/**
 * Where to load the WebAssembly module from: a URL or path string, a
 * `URL`, a `Request` or `Response` (or a promise of one), the module's
 * bytes, or a compiled `WebAssembly.Module`.
 */
export type WasmSource =
  | string
  | URL
  | Request
  | Response
  | Promise<Response>
  | ArrayBuffer
  | ArrayBufferView
  | WebAssembly.Module;

/** Options for {@link init}. */
export interface InitOptions {
  /**
   * The WebAssembly module. By default it is read from the package's own
   * `wasm` directory: with `fs` in Node, with `fetch` elsewhere. Bundlers
   * that do not copy assets referenced by `new URL(…, import.meta.url)`
   * need the URL of the emitted `openballistics_wasm_bg.wasm` file here
   * (it is exported as `openballistics/openballistics_wasm_bg.wasm`).
   */
  readonly wasm?: WasmSource;
}

let ready = false;
let loading: Promise<void> | undefined;

function isNode(): boolean {
  const p = (globalThis as { process?: { versions?: { node?: string } } }).process;
  return typeof p?.versions?.node === "string";
}

async function load(source: WasmSource | undefined): Promise<void> {
  let input: WasmSource | undefined = source;
  if (input === undefined) {
    const url = new URL("../wasm/openballistics_wasm_bg.wasm", import.meta.url);
    if (isNode() && url.protocol === "file:") {
      // A computed specifier keeps browser bundlers from resolving it.
      const specifier = "node:fs/promises";
      const fs = (await import(specifier)) as { readFile(path: URL): Promise<Uint8Array> };
      input = await fs.readFile(url);
    } else {
      input = url;
    }
  }
  await wasmInit({ module_or_path: input });
}

/**
 * Loads and instantiates the WebAssembly module. Call it once, and await
 * it, before calling any other function. Calling it again returns the same
 * promise; after a failure it may be called again to retry.
 *
 * @throws The loading error if the module cannot be fetched or compiled.
 */
export function init(options: InitOptions = {}): Promise<void> {
  if (loading === undefined) {
    loading = load(options.wasm).then(
      () => {
        ready = true;
      },
      (error: unknown) => {
        loading = undefined;
        throw error;
      },
    );
  }
  return loading;
}

/** Whether {@link init} has completed. */
export function isInitialized(): boolean {
  return ready;
}

function call<T>(f: () => unknown): T {
  if (!ready) {
    throw new OpenBallisticsError(
      { kind: "NotInitialized" },
      "openballistics is not initialized: await init() before calling other functions",
    );
  }
  try {
    return f() as T;
  } catch (thrown) {
    throw fromThrown(thrown);
  }
}

/**
 * Computes the trajectory of a shot and reports it at the given distances
 * along the line of sight.
 *
 * The equations of motion are the point-mass model of R. L. McCoy,
 * *Modern Exterior Ballistics*, Ch. 8, §8.2 (drag, gravity and wind in
 * three dimensions, at any elevation), integrated with fourth-order
 * Runge–Kutta. Each requested range is landed on exactly, not
 * interpolated. The model uses a flat earth with constant gravity by
 * default, or WGS 84 normal gravity at the projectile's position with
 * `normalGravity`; the Coriolis acceleration of the rotating earth, the spin rate and stability
 * factors, and the aerodynamic jump are added when the shot asks for them.
 *
 * @param shot - The shot.
 * @param ranges - Distances along the line of sight, m: finite,
 *   non-negative and strictly increasing. 0 reports the muzzle.
 * @returns One {@link TrajectoryPoint} per range.
 * @throws {@link InvalidInputError} for invalid input,
 *   {@link OutOfRangeError} if a model is evaluated outside its range,
 *   {@link TrajectoryError} if the projectile stops moving downrange,
 *   {@link ConvergenceError} if the integration cannot complete.
 */
export function trajectory(shot: Shot, ranges: readonly number[]): TrajectoryPoint[] {
  return call(() => wasm.trajectory(shot, ranges));
}

/**
 * Finds the bore elevation and windage angles (relative to the line of
 * sight) that put the projectile at `offset` from the line of sight at
 * `distance` along it, in the shot's own conditions. The shot's own
 * `elevation` and `windage` are ignored. Newton iteration on the miss,
 * converged to 1e-9 m.
 *
 * @param shot - The shot.
 * @param distance - Zero distance along the line of sight, m.
 * @param offset - Desired point of impact relative to the line of sight, m;
 *   default the point on the line of sight.
 * @returns The bore angles, rad.
 * @throws {@link ConvergenceError} if the iteration does not converge, and
 *   any error of {@link trajectory}.
 */
export function zero(shot: Shot, distance: number, offset: ZeroOffset = {}): ZeroSolution {
  return call(() => wasm.zero(shot, distance, offset));
}

/**
 * Finds the distances along the line of sight in (0, `maxRange`] at which
 * the path, with the shot's own bore angles, crosses the line
 * `heightOffset` above the line of sight: typically the near and far zero.
 * Crossings closer together than `maxRange`/1000 can be missed.
 *
 * @param shot - The shot.
 * @param maxRange - Largest distance searched, m.
 * @param heightOffset - Height of the line crossed above the line of
 *   sight, m; default 0.
 * @returns The crossing distances, m, nearest first (possibly empty).
 * @throws {@link ConvergenceError} if a refinement does not converge, and
 *   any error of {@link trajectory}.
 */
export function zeroRanges(shot: Shot, maxRange: number, heightOffset = 0): number[] {
  return call(() => wasm.zeroRanges(shot, maxRange, heightOffset));
}

/**
 * Finds the lead on a target crossing the line of sight at constant
 * speed, with the shot's elevation held fixed. The rifle must not be
 * canted; motion along the line of sight is not modelled.
 *
 * @param shot - The shot.
 * @param distance - Target distance along the line of sight, m.
 * @param targetVelocity - Target speed across the line of sight, m/s
 *   (positive to the right).
 * @returns The lead.
 * @throws {@link ConvergenceError} if the iteration does not converge, and
 *   any error of {@link trajectory}.
 */
export function lead(shot: Shot, distance: number, targetVelocity: number): Lead {
  return call(() => wasm.lead(shot, distance, targetVelocity));
}

/**
 * Converts a ballistic coefficient from one drag reference to another at a
 * Mach number: C_to = C_from · C_D,to(M) / C_D,from(M), from equal
 * deceleration (McCoy, Ch. 6, (6.5)). Exact at that Mach number only.
 *
 * @param value - Ballistic coefficient referenced to `from`, kg/m².
 * @param from - The drag model `value` is referenced to.
 * @param to - The drag model to convert to.
 * @param mach - The Mach number at which the decelerations are equal.
 * @returns The ballistic coefficient referenced to `to`, kg/m².
 * @throws {@link OutOfRangeError} if either model is not defined at `mach`,
 *   {@link InvalidInputError} for invalid input.
 */
export function convertBallisticCoefficient(value: number, from: DragModel, to: DragModel, mach: number): number {
  return call(() => wasm.convertBallisticCoefficient(value, from, to, mach));
}

/**
 * The drag coefficient of a drag model at a Mach number.
 *
 * @param drag - The drag model.
 * @param mach - Mach number.
 * @returns The drag coefficient (dimensionless).
 * @throws {@link OutOfRangeError} outside a table's Mach range,
 *   {@link InvalidInputError} for an invalid model.
 */
export function dragCoefficient(drag: DragModel, mach: number): number {
  return call(() => wasm.dragCoefficient(drag, mach));
}

/**
 * The air at an altitude in an atmosphere model.
 *
 * @param atmosphere - The atmosphere model.
 * @param altitude - Altitude above mean sea level, m.
 * @returns Density, speed of sound and temperature.
 * @throws {@link OutOfRangeError} outside the model's altitude range,
 *   {@link InvalidInputError} for an invalid model.
 */
export function airAt(atmosphere: Atmosphere, altitude: number): Air {
  return call(() => wasm.airAt(atmosphere, altitude));
}

/**
 * The magnitude of WGS 84 normal gravity at a point (NIMA TR8350.2, 3rd ed.
 * with Amendment 1, (4-5)–(4-15)), including the centrifugal acceleration
 * of the earth's rotation.
 *
 * @param latitude - Geodetic latitude, rad (−π/2 to π/2).
 * @param ellipsoidalHeight - Height above the WGS 84 ellipsoid, m (−1000
 *   to 100000); not the altitude above mean sea level.
 * @returns Normal gravity, m/s².
 * @throws {@link OutOfRangeError} (kind `GravityHeightOutOfRange`) outside
 *   the valid heights, {@link InvalidInputError} for a non-finite input
 *   or a latitude beyond ±π/2.
 */
export function normalGravity(latitude: number, ellipsoidalHeight: number): number {
  return call(() => wasm.normalGravity(latitude, ellipsoidalHeight));
}

/**
 * The 24 Mach numbers at which the drag estimator's source program
 * evaluates the drag coefficient (R. L. McCoy, ARBRL-TR-02293, listing
 * `DATA` statement), in increasing order. For a blunt nose some may fall
 * in the unverified band just above Mach 1 (see {@link estimateDrag}) and
 * must be left out.
 */
export const REPORT_MACH_NUMBERS: readonly number[] = Object.freeze([
  0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.925, 0.95, 0.975, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 2.0, 2.2,
  2.5, 3.0, 3.5, 4.0,
]);

/**
 * Estimates the zero-yaw drag coefficient and its components (head,
 * skin friction, rotating band, boattail, base) from projectile geometry,
 * by R. L. McCoy's MC DRAG method (BRL Technical Report ARBRL-TR-02293,
 * 1981). Each Mach number is evaluated independently.
 *
 * The method is an empirical correlation. Its stated 1σ uncertainty is
 * about 3 % at supersonic speeds, up to 11 % near Mach 0.95, and about 6 %
 * at subsonic speeds; it is stated valid for Mach 0.5 to 5 and reference
 * diameters 4 to 400 mm, though its published checks end at Mach 4 (the
 * supersonic head-drag fit covers Mach 1 to 4). It assumes zero yaw,
 * sea-level air at 15 °C for the Reynolds number, and γ = 1.4. Noses
 * blunter than a hemisphere (thickness ratio
 * τ = (1 − meplatDiameter)/noseLength above 2) are refused.
 *
 * Mach numbers in the open band from 1 to 1 + 0.37·τ^1.85, where the
 * method's head drag could not be verified against its published outputs,
 * are refused (see {@link unverifiedMachBand}). The band's upper end is
 * about 1.04 for a long secant-ogive nose (τ 0.30), 1.05 for τ 0.33, 1.07
 * for a 0.30-in match bullet (τ 0.39), 1.09 for τ 0.47, 1.26 for τ 0.83,
 * 1.49 for a round-nose pistol bullet (τ 1.17) and 2.33 for a hemisphere.
 *
 * To fly the estimate, use {@link estimatedDragTable}.
 *
 * @param geometry - The projectile geometry.
 * @param machNumbers - Mach numbers, 0.5 to 5, outside the unverified band.
 * @returns The estimate at each Mach number, any warnings, and the band.
 * @throws {@link InvalidInputError} for invalid geometry or Mach numbers,
 *   {@link OutOfRangeError} (kind `DragEstimateMachUnverified`) for a Mach
 *   number in the unverified band.
 */
export function estimateDrag(geometry: ProjectileGeometry, machNumbers: readonly number[]): DragEstimate {
  return call(() => wasm.estimateDrag(geometry, machNumbers));
}

/**
 * The open interval of Mach numbers `[min, max]`, from 1 to
 * 1 + 0.37·τ^1.85, that {@link estimateDrag} refuses for this geometry.
 *
 * @param geometry - The projectile geometry.
 * @returns `[1, upper end]`.
 * @throws {@link InvalidInputError} for invalid geometry.
 */
export function unverifiedMachBand(geometry: ProjectileGeometry): [number, number] {
  return call(() => wasm.unverifiedMachBand(geometry));
}

/**
 * A drag table of the estimated total drag coefficients at the given Mach
 * numbers (in increasing order), ready to use as a projectile's `drag`.
 * By default the points must all lie on one side of the unverified band
 * (at or below Mach 1, or at or above its upper end): a table spanning it
 * would fill it by interpolation rather than by the method and is refused.
 * Set `interpolateUnverifiedBand` to accept that.
 *
 * @param geometry - The projectile geometry.
 * @param machNumbers - Mach numbers, 0.5 to 5, increasing, outside the band.
 * @param options - Interpolation and whether to bridge the band.
 * @returns A `table` drag model.
 * @throws {@link OutOfRangeError} (kind `DragTableSpansUnverifiedBand`) if
 *   the points span the band and bridging was not asked for; the errors of
 *   {@link estimateDrag}; {@link InvalidInputError} (kind
 *   `InvalidDragTable`) for fewer than two or unordered points.
 */
export function estimatedDragTable(
  geometry: ProjectileGeometry,
  machNumbers: readonly number[],
  options?: EstimatedDragTableOptions,
): DragModel {
  return call(() => wasm.estimatedDragTable(geometry, machNumbers, options));
}

/**
 * The muzzle velocity at a propellant temperature, from a user-supplied
 * relation.
 *
 * @param relation - The relation.
 * @param temperature - Propellant temperature, K.
 * @returns Muzzle velocity, m/s.
 * @throws {@link OutOfRangeError} outside a table's temperatures,
 *   {@link InvalidInputError} for invalid input.
 */
export function muzzleVelocityAt(relation: MuzzleVelocityRelation, temperature: number): number {
  return call(() => wasm.muzzleVelocityAt(relation, temperature));
}

/**
 * The linearized pitching and yawing motion (R. L. McCoy, *Modern Exterior
 * Ballistics*, Ch. 10) of a projectile in a given state: gyroscopic and
 * dynamic stability factors S_g = P²/(4M) (10.85) and S_d = 2T/H (10.107),
 * and the epicyclic modes, exact (10.96)/(10.97) and in the book's
 * first-order form (10.102)–(10.105). A result of the linear theory:
 * small yaw and coefficients constant near the state.
 *
 * @param spin - The projectile's spin properties (the coefficient tables
 *   are not used here).
 * @param coefficients - The aerodynamic coefficients at the current Mach
 *   number.
 * @param density - Air density, kg/m³.
 * @param airspeed - Speed relative to the air, m/s.
 * @param spinRate - Spin rate, rad/s (positive for right-hand spin).
 * @returns The stability quantities.
 * @throws {@link InvalidInputError} for invalid input or a zero
 *   overturning moment or damping term.
 */
export function linearStability(
  spin: SpinProperties,
  coefficients: AerodynamicCoefficients,
  density: number,
  airspeed: number,
  spinRate: number,
): LinearStability {
  return call(() => wasm.linearStability(spin, coefficients, density, airspeed, spinRate));
}

/**
 * {@link linearStability} for dimensionless inputs, such as the rounded
 * values printed in a worked example.
 *
 * @param parameters - ρSd/2m, m d²/I_x, m d²/I_y, p d/V and the coefficients.
 * @returns The stability quantities.
 * @throws {@link InvalidInputError} for invalid input.
 */
export function linearStabilityFromParameters(parameters: StabilityParameters): LinearStability {
  return call(() => wasm.linearStabilityFromParameters(parameters));
}

/**
 * The aerodynamic jump due to the wind across the bore at the muzzle,
 * from the linear theory of McCoy, Ch. 12, §12.9:
 * J_A = i k_x² (C_Lα/C_Mα)(2π/n) ξ₀ with ξ₀ = (W_up + i W_z)/V₀ ((12.93),
 * (12.98)); for a right-hand twist a wind from the left throws the bullet
 * down. The lag drift of the crosswind is part of the trajectory itself.
 *
 * @param spin - Spin properties with `liftForce` and `overturningMoment`.
 * @param conditions - Muzzle velocity, Mach number, density and wind.
 * @returns The jump angles, rad.
 * @throws {@link InvalidInputError} if data are missing or invalid,
 *   {@link OutOfRangeError} if the Mach number is outside a table or the
 *   projectile is gyroscopically unstable at the muzzle.
 */
export function aerodynamicJump(spin: SpinProperties, conditions: MuzzleConditions): AerodynamicJump {
  return call(() => wasm.aerodynamicJump(spin, conditions));
}

/**
 * Trues a shot: fits the muzzle velocity, a ballistic-coefficient scale
 * factor and drag corrections at Mach knots to observed heights, windages,
 * velocities and times of flight, by weighted nonlinear least squares
 * (Levenberg–Marquardt) with full trajectories of each shot's own model.
 * Reports standard errors, the correlation matrix and confidence
 * intervals (linearised). Experimental.
 *
 * @param configurations - The shots and their observations; the parameters
 *   are shared.
 * @param settings - Which parameters to fit and how.
 * @returns The fit.
 * @throws {@link InvalidInputError} for invalid input or when the
 *   observations cannot determine the parameters (kind
 *   `ParametersNotIdentifiable`: too few observations, a parameter with no
 *   effect, or parameters the data cannot tell apart),
 *   {@link ConvergenceError} if the fit does not converge, and any error of
 *   {@link trajectory}.
 */
export function fitTruing(
  configurations: readonly TruingConfiguration[],
  settings: TruingSettings,
): TruingResult {
  return call(() => wasm.fitTruing(configurations, settings));
}

/**
 * Fits the muzzle velocity and the ballistic-coefficient scale factor to
 * two speeds measured on one flight (`near.distance` may be 0: the muzzle).
 * The fit is exact; the intervals come from `uncertainty`. Experimental.
 *
 * @param shot - The shot (drag model, nominal ballistic coefficient,
 *   conditions).
 * @param near - The nearer measurement.
 * @param far - The farther measurement.
 * @param uncertainty - Standard uncertainty of each speed, m/s.
 * @returns The fit; multiply the shot's ballistic coefficient by the
 *   scale factor's estimate.
 * @throws As {@link fitTruing}.
 */
export function ballisticCoefficientFromVelocities(
  shot: Shot,
  near: VelocityAt,
  far: VelocityAt,
  uncertainty: number,
): TruingResult {
  return call(() => wasm.ballisticCoefficientFromVelocities(shot, near, far, uncertainty));
}

/**
 * Monte Carlo analysis: `samples` full trajectories with the uncertain
 * inputs drawn from their distributions, giving the impacts in the target
 * plane, their mean, covariance and percentiles, and the hit probability
 * with Clopper–Pearson and Wilson intervals. Random numbers come from the
 * ChaCha20 generator seeded with `seed`, so a seed always gives the same
 * results (and the same as the Rust library with that generator).
 * Experimental.
 *
 * @param analysis - The shot, target and uncertain inputs.
 * @param samples - Number of samples (at least 2).
 * @param seed - An integer from 0 to 2^53 − 1.
 * @param percentiles - Quantiles to report, each from 0 to 1.
 * @returns The result.
 * @throws {@link InvalidInputError} for invalid input, and any error of
 *   {@link trajectory} for a sample.
 */
export function monteCarlo(
  analysis: UncertaintyAnalysis,
  samples: number,
  seed: number,
  percentiles: readonly number[] = [],
): MonteCarloResult {
  return call(() => wasm.monteCarlo(analysis, samples, seed, percentiles));
}

/**
 * The derivatives of the impact height and windage with respect to each
 * uncertain input, at the inputs' means, by central differences with a
 * step of 1e-3 standard deviations, reported as the change of the impact
 * per standard deviation (m), with elasticities. Experimental.
 *
 * @param analysis - The shot, target and uncertain inputs.
 * @returns One sensitivity per uncertain input.
 * @throws As {@link monteCarlo}.
 */
export function sensitivities(analysis: UncertaintyAnalysis): Sensitivity[] {
  return call(() => wasm.sensitivities(analysis));
}

/**
 * The linearised error budget: each input's contribution (∂y/∂x)² σ² to
 * the variance of the impact height and windage, largest first.
 * Experimental.
 *
 * @param analysis - The shot, target and uncertain inputs.
 * @returns The budget.
 * @throws As {@link monteCarlo}.
 */
export function errorBudget(analysis: UncertaintyAnalysis): ErrorBudget {
  return call(() => wasm.errorBudget(analysis));
}

/**
 * The impact with every uncertain input at its mean. Experimental.
 *
 * @param analysis - The shot, target and uncertain inputs.
 * @returns The impact, m.
 * @throws As {@link monteCarlo}.
 */
export function nominalImpact(analysis: UncertaintyAnalysis): Impact {
  return call(() => wasm.nominalImpact(analysis));
}

/**
 * The version of the Rust library compiled into the WebAssembly module.
 * It equals {@link VERSION}.
 */
export function libraryVersion(): string {
  return call(() => wasm.version());
}
