// Topocentric horizontal coordinates, rising, setting and transits, and
// refraction. Observers are given by geodetic latitude, east longitude
// (radians) and height above the WGS 84 ellipsoid (metres). Polar motion is
// neglected (at most about 0.3″ in the zenith).

import { flatten, part, type Numbers, type Out } from "./array.js";
import { core } from "./core.js";
import { call } from "./errors.js";
import type { Time } from "./time.js";

/** Which point of the disc an event refers to. */
export type LimbName = "center" | "upper" | "lower";

/** Bennett (1982) refraction for air pressure (hPa) and temperature (°C) at the observer. */
export class Refraction {
  readonly pressureHpa: number;
  readonly temperatureC: number;

  constructor({ pressureHpa = 1010.0, temperatureC = 10.0 }: { pressureHpa?: number; temperatureC?: number } = {}) {
    this.pressureHpa = pressureHpa;
    this.temperatureC = temperatureC;
    Object.freeze(this);
  }
}

/** Bennett refraction at 1010 hPa and 10 °C: about 34.5′ at the horizon. */
export const STANDARD_REFRACTION = new Refraction();

/** Topocentric horizontal coordinates (no refraction). */
export interface Horizontal<F extends number | Float64Array = number | Float64Array> {
  /** From north through east, radians in [0, 2π). */
  readonly azimuth: F;
  /** Above the plane perpendicular to the geodetic zenith, radians. */
  readonly altitude: F;
  /** From the observer, au. */
  readonly distance: F;
}

/**
 * The events of one day; times are in the time scale of the start, or
 * `null` if the event does not happen in the day.
 */
export interface RiseTransitSet {
  readonly rise: Time<number> | null;
  /** Upper meridian transit. */
  readonly transit: Time<number> | null;
  readonly set: Time<number> | null;
  readonly lowerTransit: Time<number> | null;
  /** The point stayed above the horizon all day (circumpolar). */
  readonly alwaysAbove: boolean;
  /** The point stayed below the horizon all day. */
  readonly alwaysBelow: boolean;
}

/**
 * Bennett refraction, apparent minus true altitude (radians), at an
 * apparent altitude (radians, at least −2°).
 */
export function refraction<J extends Numbers>(apparentAltitude: J, model: Refraction = STANDARD_REFRACTION): Out<J> {
  const { scalar, n, arrays } = flatten(apparentAltitude);
  const [h] = arrays as [Float64Array];
  return part(call(() => core().refraction(h, model.pressureHpa, model.temperatureC)), 0, n, scalar) as Out<J>;
}
