// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

/**
 * The details of an error, by kind. Numeric fields are in SI units (m, s,
 * K, m/s); `min` and `max` bound the valid range of the requested value.
 *
 * - `NotInitialized`: a function was called before {@link init} finished.
 * - `InvalidInput`: an input object has a missing, unknown or mistyped
 *   field, or an inconsistent combination of fields.
 * - `InvalidParameter`: a value is outside its valid range.
 * - `InvalidDragTable`, `InvalidCoefficientTable`: a drag or coefficient
 *   table failed validation.
 * - `MissingProjectileData`: a calculation needs projectile data (such as
 *   a coefficient table) that were not given.
 * - `GyroscopicallyUnstable`: the linear theory (or the yaw of repose)
 *   does not apply because the projectile is gyroscopically unstable.
 * - `YawOutOfRange`: a yaw-dependent coefficient table was evaluated beyond
 *   its angles (`yaw`, `max` in rad).
 * - `YawOfReposeTooLarge`: the yaw of repose exceeds the shot's
 *   `yawOfReposeLimit` (`yaw`, `max` in rad).
 * - `YawOfReposeNotConverged`: the yaw of repose of the modified point-mass
 *   model did not converge (`relativeChange`: the last relative change).
 * - `DragCorrectionOutOfRange`: a fit's drag-correction knots do not span
 *   the Mach numbers flown (`mach`, knots `min` to `max`).
 * - `MachOutOfRange`, `AltitudeOutOfRange`, `WindHeightOutOfRange`,
 *   `TemperatureOutOfRange`: a model was evaluated outside its range.
 * - `DragEstimateMachUnverified`: the drag estimator was asked for a Mach
 *   number in the band just above Mach 1 (`min` to `max`, open) where its
 *   head drag could not be verified, so it is not estimated there.
 * - `DragTableSpansUnverifiedBand`: a drag table was asked for from
 *   estimated points on both sides of that band (`min` to `max`).
 * - `GravityHeightOutOfRange`: normal gravity was evaluated at a height
 *   above the WGS 84 ellipsoid (`height`, m) outside `min` to `max`.
 * - `NotMovingDownrange`: the projectile stopped moving along the line of
 *   sight before the last requested range.
 * - `BandBoundaryReversal`: ballistic-coefficient bands trap the airspeed
 *   on a band bound.
 * - `WindBoundarySliding`: the projectile is held on a wind discontinuity
 *   (at `horizontalRange`, m): it has no horizontal speed there, or one the
 *   wind beyond stops within about 1e-13 m, and the wind on each side moves
 *   it back toward the other, so it would slide along the discontinuity.
 * - `NonFiniteState`: the projectile state became NaN or infinite.
 * - `StepSizeTooSmall`, `TooManySteps`, `EventNotConverged`: the
 *   integration could not complete.
 * - `ZeroNotConverged`, `LeadNotConverged`: an iteration did not converge.
 * - `ParametersNotIdentifiable`: a fit's observations cannot determine
 *   the fitted parameter `index` (named `parameter`); see `reason`.
 * - `FitNotConverged`: a fit did not converge (`iterations`, `chiSquared`).
 * - `SpecialFunctionNotConverged`: a statistical function or matrix
 *   decomposition did not converge (`function`).
 * - `Other`: an error kind added to the library after this package's
 *   mapping; see the message.
 */
export type ErrorDetails =
  | { readonly kind: "NotInitialized" }
  | { readonly kind: "InvalidInput" }
  | {
      readonly kind: "InvalidParameter";
      readonly parameter: string;
      readonly value: number;
      readonly expected: string;
    }
  | { readonly kind: "InvalidDragTable"; readonly reason: string; readonly row: number }
  | { readonly kind: "MachOutOfRange"; readonly mach: number; readonly min: number; readonly max: number }
  | { readonly kind: "DragTableSpansUnverifiedBand"; readonly min: number; readonly max: number }
  | {
      readonly kind: "DragEstimateMachUnverified";
      readonly mach: number;
      readonly min: number;
      readonly max: number;
    }
  | {
      readonly kind: "DragCorrectionOutOfRange";
      readonly mach: number;
      readonly min: number;
      readonly max: number;
    }
  | {
      readonly kind: "AltitudeOutOfRange";
      readonly altitude: number;
      readonly min: number;
      readonly max: number;
    }
  | {
      readonly kind: "GravityHeightOutOfRange";
      readonly height: number;
      readonly min: number;
      readonly max: number;
    }
  | {
      readonly kind: "WindHeightOutOfRange";
      readonly height: number;
      readonly min: number;
      readonly max: number;
    }
  | {
      readonly kind: "TemperatureOutOfRange";
      readonly temperature: number;
      readonly min: number;
      readonly max: number;
    }
  | { readonly kind: "NotMovingDownrange"; readonly range: number }
  | { readonly kind: "BandBoundaryReversal"; readonly bound: number; readonly time: number }
  | { readonly kind: "WindBoundarySliding"; readonly horizontalRange: number; readonly time: number }
  | { readonly kind: "NonFiniteState"; readonly time: number }
  | { readonly kind: "StepSizeTooSmall"; readonly time: number }
  | { readonly kind: "TooManySteps"; readonly limit: number }
  | { readonly kind: "EventNotConverged"; readonly time: number }
  | { readonly kind: "ZeroNotConverged"; readonly residual: number }
  | { readonly kind: "LeadNotConverged"; readonly residual: number }
  | { readonly kind: "InvalidCoefficientTable"; readonly reason: string; readonly row: number }
  | { readonly kind: "MissingProjectileData"; readonly data: string }
  | { readonly kind: "GyroscopicallyUnstable"; readonly stabilityFactor: number }
  | { readonly kind: "YawOutOfRange"; readonly yaw: number; readonly min: number; readonly max: number }
  | { readonly kind: "YawOfReposeNotConverged"; readonly relativeChange: number }
  | { readonly kind: "YawOfReposeTooLarge"; readonly yaw: number; readonly max: number }
  | { readonly kind: "SpecialFunctionNotConverged"; readonly function: string }
  | {
      readonly kind: "ParametersNotIdentifiable";
      readonly parameter: string;
      readonly index: number;
      readonly reason: string;
    }
  | { readonly kind: "FitNotConverged"; readonly iterations: number; readonly chiSquared: number }
  | { readonly kind: "Other" };

/** The kind of an error: a stable name. */
export type ErrorKind = ErrorDetails["kind"];

/**
 * The base class of every error thrown by this package. `kind` names the
 * error and `details` carries its fields.
 */
export class OpenBallisticsError extends Error {
  /** The kind of error. */
  readonly kind: ErrorKind;
  /** The error's fields, discriminated by `kind`. */
  readonly details: ErrorDetails;

  /** Creates an error from its details and message. */
  constructor(details: ErrorDetails, message: string) {
    super(message);
    this.name = new.target.name;
    this.kind = details.kind;
    this.details = details;
  }
}

/**
 * An input object or value is invalid (kinds `InvalidInput`,
 * `InvalidParameter`, `InvalidDragTable`, `InvalidCoefficientTable`,
 * `MissingProjectileData`), or a fit's observations cannot determine its
 * parameters (`ParametersNotIdentifiable`).
 */
export class InvalidInputError extends OpenBallisticsError {}

/**
 * A model was evaluated outside its valid range (kinds `MachOutOfRange`,
 * `DragCorrectionOutOfRange`, `DragEstimateMachUnverified`,
 * `DragTableSpansUnverifiedBand`,
 * `AltitudeOutOfRange`, `GravityHeightOutOfRange`, `WindHeightOutOfRange`,
 * `TemperatureOutOfRange`,
 * `YawOutOfRange`, `YawOfReposeTooLarge`, `GyroscopicallyUnstable`).
 */
export class OutOfRangeError extends OpenBallisticsError {}

/**
 * A numerical method did not complete or converge (kinds
 * `StepSizeTooSmall`, `TooManySteps`, `EventNotConverged`,
 * `ZeroNotConverged`, `LeadNotConverged`, `YawOfReposeNotConverged`,
 * `FitNotConverged`, `SpecialFunctionNotConverged`).
 */
export class ConvergenceError extends OpenBallisticsError {}

/**
 * The trajectory cannot be continued (kinds `NotMovingDownrange`,
 * `BandBoundaryReversal`, `WindBoundarySliding`, `NonFiniteState`).
 */
export class TrajectoryError extends OpenBallisticsError {}

const CATEGORY: { readonly [K in ErrorKind]: typeof OpenBallisticsError } = {
  NotInitialized: OpenBallisticsError,
  InvalidInput: InvalidInputError,
  InvalidParameter: InvalidInputError,
  InvalidDragTable: InvalidInputError,
  MachOutOfRange: OutOfRangeError,
  DragCorrectionOutOfRange: OutOfRangeError,
  DragEstimateMachUnverified: OutOfRangeError,
  DragTableSpansUnverifiedBand: OutOfRangeError,
  AltitudeOutOfRange: OutOfRangeError,
  GravityHeightOutOfRange: OutOfRangeError,
  WindHeightOutOfRange: OutOfRangeError,
  TemperatureOutOfRange: OutOfRangeError,
  NotMovingDownrange: TrajectoryError,
  BandBoundaryReversal: TrajectoryError,
  WindBoundarySliding: TrajectoryError,
  NonFiniteState: TrajectoryError,
  StepSizeTooSmall: ConvergenceError,
  TooManySteps: ConvergenceError,
  EventNotConverged: ConvergenceError,
  ZeroNotConverged: ConvergenceError,
  LeadNotConverged: ConvergenceError,
  InvalidCoefficientTable: InvalidInputError,
  MissingProjectileData: InvalidInputError,
  GyroscopicallyUnstable: OutOfRangeError,
  YawOutOfRange: OutOfRangeError,
  YawOfReposeNotConverged: ConvergenceError,
  YawOfReposeTooLarge: OutOfRangeError,
  SpecialFunctionNotConverged: ConvergenceError,
  ParametersNotIdentifiable: InvalidInputError,
  FitNotConverged: ConvergenceError,
  Other: OpenBallisticsError,
};

function isKind(kind: unknown): kind is ErrorKind {
  return typeof kind === "string" && Object.prototype.hasOwnProperty.call(CATEGORY, kind);
}

/**
 * Converts a value thrown by the WebAssembly module (a plain object with
 * `kind`, `message` and fields) to an {@link OpenBallisticsError}. Other
 * values (such as a JavaScript `RangeError`) are returned unchanged.
 * @internal
 */
export function fromThrown(thrown: unknown): unknown {
  if (typeof thrown !== "object" || thrown === null) return thrown;
  const record = thrown as { readonly kind?: unknown; readonly message?: unknown };
  if (!isKind(record.kind) || typeof record.message !== "string") return thrown;
  const { name: _name, message, ...fields } = thrown as Record<string, unknown>;
  const Category = CATEGORY[record.kind];
  return new Category(fields as ErrorDetails, message as string);
}
