/**
 * Ephetron: a high-precision ephemeris library, compiled to WebAssembly.
 *
 * Planetary positions, time scales, ayanamsas, house cusps and rise/set
 * times from NASA JPL ephemerides. The same Rust core as the Python package
 * and the Rust crate, with the same names (camelCased) and units: angles
 * in radians, distances in au, speeds per day.
 *
 * In browsers, `await init()` before anything else. Kernels are passed as
 * bytes; the library does no network or file access.
 *
 * @packageDocumentation
 */

import { core } from "./core.js";

export { init, type InitInput } from "./core.js";
export { DeltaTRangeError, EopRangeError, HouseError, KernelError, TimeError, UtcRangeError } from "./errors.js";
export type { Numbers, Out } from "./array.js";
export {
  Calendar,
  DeltaTTable,
  EopTable,
  GREGORIAN_REFORM_JDN,
  Scale,
  Time,
  TimeScales,
  calendarFromJd,
  jdFromCalendar,
  normalizeJd,
  tdbMinusTt,
  type CalendarDateTime,
  type CalendarName,
  type CalendarOptions,
  type DeltaT,
  type DeltaTModelName,
  type DeltaTRegimeName,
  type FromCalendarOptions,
  type ModelReport,
  type ScaleName,
  type TdbOptions,
  type TimeOptions,
  type TimeScalesOptions,
  type UtcPolicyName,
} from "./time.js";
export { nutation, type NutationModelName } from "./earth.js";
export { SpkKernel, subsetKernel, type KernelBytes, type KernelSource, type SpkSegment, type SubsetOptions } from "./kernels.js";
export {
  Corrections,
  Ephemeris,
  HIPPARCOS_EPOCH_JD,
  LinearAyanamsa,
  PrecessingAyanamsa,
  QuadraticAyanamsa,
  Star,
  StarAyanamsa,
  type AyanamsaName,
  type AyanamsaSpec,
  type AyanamsaValue,
  type BodyName,
  type CenterName,
  type CorrectionsName,
  type EphemerisOptions,
  type EphemerisReport,
  type FrameName,
  type HorizontalOptions,
  type HousesOptions,
  type LunarPointName,
  type Place,
  type PlanetCenterName,
  type Position,
  type PositionOptions,
  type RiseTransitSetOptions,
  type StarData,
} from "./ephemeris.js";
export { houses, type HouseSystemName, type Houses } from "./houses.js";
export { Refraction, STANDARD_REFRACTION, refraction, type Horizontal, type LimbName, type RiseTransitSet } from "./riseset.js";

/** The library version (the same for the Rust crate, the Python package and this package). */
export function version(): string {
  return core().version();
}
