// House cusps, Ascendant, Midheaven and Vertex.
//
// Angles are radians; longitudes are ecliptic longitudes of date in
// [0, 2π). Placidus and Koch are undefined where a point they need never
// rises or never sets (beyond about ±66° latitude, depending on the time);
// they throw HouseError there instead of returning a value.

import { flatten, type Numbers, type Out } from "./array.js";
import { core } from "./core.js";
import { call } from "./errors.js";

/** A house system. */
export type HouseSystemName = "placidus" | "koch" | "porphyry" | "regiomontanus" | "campanus" | "equal" | "whole-sign";

/**
 * House cusps and angles, radians. For a single time, `cusps` has 12
 * elements (index 0 is house 1); for `n` times it has `12 n`, the cusps of
 * time `i` at `[12 i, 12 i + 12)`.
 */
export interface Houses<F extends number | Float64Array = number | Float64Array> {
  /** Cusps of houses 1 to 12 (index 0 is house 1). */
  readonly cusps: Float64Array;
  readonly ascendant: F;
  readonly midheaven: F;
  /** Sidereal time of the meridian. */
  readonly armc: F;
  readonly vertex: F;
}

/** Builds Houses from the 16 concatenated outputs of the core. */
export function housesResult(out: Float64Array, n: number, scalar: boolean): Houses {
  const cusps = new Float64Array(12 * n);
  for (let i = 0; i < n; i++) {
    for (let k = 0; k < 12; k++) cusps[12 * i + k] = out[k * n + i] as number;
  }
  const at = (k: number) => (scalar ? (out[k] as number) : out.subarray(k * n, (k + 1) * n));
  return Object.freeze({ cusps, ascendant: at(12), midheaven: at(13), armc: at(14), vertex: at(15) });
}

/**
 * Houses from the sidereal time of the meridian, the geographic latitude
 * and the obliquity of the ecliptic (radians; numbers or equal-length
 * arrays).
 *
 * @throws {HouseError} where the system is undefined.
 */
export function houses<J extends Numbers>(
  armc: J,
  latitude: Numbers,
  obliquity: Numbers,
  { system }: { system: HouseSystemName },
): Houses<Out<J>> {
  const { scalar, n, arrays } = flatten(armc, latitude, obliquity);
  const [a, b, c] = arrays as [Float64Array, Float64Array, Float64Array];
  return housesResult(call(() => core().housesFromArmc(a, b, c, system)), n, scalar) as Houses<Out<J>>;
}
