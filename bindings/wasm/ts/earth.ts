// Nutation.

import { flatten, part, type Numbers, type Out } from "./array.js";
import { core } from "./core.js";
import { call } from "./errors.js";

/** `"iau2000a"` (with the IAU 2006 adjustments) or `"iau2000b"` (abridged). */
export type NutationModelName = "iau2000a" | "iau2000b";

/**
 * Nutation in longitude and obliquity, `[Δψ, Δε]` in radians, at the TT
 * Julian date `jd1 + jd2`.
 */
export function nutation<J extends Numbers>(
  jd1: J,
  jd2: Numbers = 0,
  { model = "iau2000a" }: { model?: NutationModelName } = {},
): [Out<J>, Out<J>] {
  const { scalar, n, arrays } = flatten(jd1, jd2);
  const [a, b] = arrays as [Float64Array, Float64Array];
  const out = call(() => core().nutation(a, b, model));
  return [part(out, 0, n, scalar), part(out, 1, n, scalar)] as [Out<J>, Out<J>];
}
