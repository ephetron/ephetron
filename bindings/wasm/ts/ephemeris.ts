// Positions of the Sun, Moon and planets, and apparent places of stars.
//
// An Ephemeris reads JPL SPK kernels (passed as bytes) and computes
// geocentric, topocentric, heliocentric and barycentric positions with
// explicit corrections and frames. Angles are
// radians; distances are au; speeds are per day.
//
// The apparent place is computed in documented steps: iterated light-time,
// gravitational deflection of light by the Sun, relativistic stellar
// aberration, then frame bias, IAU 2006 precession and (for the true frames)
// the nutation model of the TimeScales.

import { flatten, part, parts, type Numbers, type Out } from "./array.js";
import { core } from "./core.js";
import type { CoreEphemeris } from "./core/ephetron_wasm.js";
import { nutation } from "./earth.js";
import { call } from "./errors.js";
import { housesResult, type Houses, type HouseSystemName } from "./houses.js";
import { kernelOf, type KernelSource } from "./kernels.js";
import { STANDARD_REFRACTION, type Horizontal, type LimbName, type Refraction, type RiseTransitSet } from "./riseset.js";
import { fromNormalized, Time, timeArrays, TimeScales, type ModelReport } from "./time.js";

/** A body. */
export type BodyName = "sun" | "moon" | "mercury" | "venus" | "mars" | "jupiter" | "saturn" | "uranus" | "neptune" | "pluto";
/** A frame: ICRF, an equator or ecliptic of date with the mean or true equinox, or the mean equator or ecliptic of J2000.0. */
export type FrameName =
  | "icrf"
  | "mean-equator-of-date"
  | "true-equator-of-date"
  | "mean-ecliptic-of-date"
  | "true-ecliptic-of-date"
  | "mean-equator-j2000"
  | "mean-ecliptic-j2000";
/** Where a position is seen from. */
export type CenterName = "geocentric" | "topocentric" | "heliocentric" | "barycentric";
/** `"apparent"` (all corrections), `"astrometric"` (light-time only) or `"geometric"` (none). */
export type CorrectionsName = "apparent" | "astrometric" | "geometric";
/** Which point represents Mars to Pluto. */
export type PlanetCenterName = "barycenter" | "body";
/** A point of the Moon's orbit. */
export type LunarPointName = "mean-node" | "true-node" | "mean-apogee" | "osculating-apogee";
/** A built-in ayanamsa. */
export type AyanamsaName = "lahiri" | "krishnamurti" | "new-kp" | "raman" | "fagan-bradley" | "yukteshwar" | "true-chitra";

/** Julian date (TT) of the Hipparcos catalogue epoch, J1991.25. */
export const HIPPARCOS_EPOCH_JD = 2448349.0625;

/** The corrections applied to a geocentric position. */
export class Corrections {
  /** Take the body where it was when the light left it. */
  readonly lightTime: boolean;
  /** Gravitational deflection of light by the Sun. */
  readonly deflection: boolean;
  /** Stellar aberration from the Earth's barycentric velocity. */
  readonly aberration: boolean;

  constructor({ lightTime = true, deflection = true, aberration = true }: { lightTime?: boolean; deflection?: boolean; aberration?: boolean } = {}) {
    this.lightTime = lightTime;
    this.deflection = deflection;
    this.aberration = aberration;
    Object.freeze(this);
  }

  /** `"apparent"` (all three), `"astrometric"` (light-time only) or `"geometric"` (none). */
  static named(name: CorrectionsName | Corrections): Corrections {
    if (name instanceof Corrections) return name;
    switch (name) {
      case "apparent":
        return new Corrections();
      case "astrometric":
        return new Corrections({ deflection: false, aberration: false });
      case "geometric":
        return new Corrections({ lightTime: false, deflection: false, aberration: false });
      default:
        throw new RangeError(`unknown corrections ${JSON.stringify(name)}`);
    }
  }
}

/**
 * A position in spherical coordinates with its rates of change: numbers,
 * or arrays of the length of the times. In equatorial frames `longitude`
 * is the right ascension and `latitude` the declination.
 */
export interface Position<F extends number | Float64Array = number | Float64Array> {
  /** Longitude or right ascension, radians in [0, 2π). */
  readonly longitude: F;
  /** Latitude or declination, radians. */
  readonly latitude: F;
  /** Distance, au (light-time corrected positions: the distance the light travelled). */
  readonly distance: F;
  /** Radians per day. */
  readonly longitudeSpeed: F;
  /** Radians per day. */
  readonly latitudeSpeed: F;
  /** Au per day. */
  readonly distanceSpeed: F;
}

function position(out: Float64Array, n: number, scalar: boolean): Position {
  const [longitude, latitude, distance, longitudeSpeed, latitudeSpeed, distanceSpeed] = parts(out, 6, n, scalar);
  return Object.freeze({ longitude, latitude, distance, longitudeSpeed, latitudeSpeed, distanceSpeed }) as Position;
}

/** A star's ICRS catalogue data; see {@link Star}. */
export interface StarData {
  name: string;
  /** Right ascension, radians. */
  ra: number;
  /** Declination, radians. */
  dec: number;
  /** Proper motion in right ascension times cos δ, radians per Julian year. */
  pmRaCosDec?: number;
  /** Proper motion in declination, radians per Julian year. */
  pmDec?: number;
  /** Parallax, arcseconds. */
  parallax?: number;
  /** Radial velocity, km/s (positive receding). */
  radialVelocity?: number;
  /** Catalogue epoch, Julian date (TDB); the Hipparcos epoch by default. */
  epochJd?: number;
}

/**
 * A star's ICRS catalogue data: `pmRaCosDec` and `pmDec` in radians per
 * Julian year (the right ascension rate multiplied by cos δ, as catalogues
 * give it); parallax in arcseconds, radial velocity in km/s (positive
 * receding), and the epoch a Julian date (TDB).
 */
export class Star {
  readonly name: string;
  readonly ra: number;
  readonly dec: number;
  readonly pmRaCosDec: number;
  readonly pmDec: number;
  readonly parallax: number;
  readonly radialVelocity: number;
  readonly epochJd: number;

  constructor({ name, ra, dec, pmRaCosDec = 0, pmDec = 0, parallax = 0, radialVelocity = 0, epochJd = HIPPARCOS_EPOCH_JD }: StarData) {
    this.name = name;
    this.ra = ra;
    this.dec = dec;
    this.pmRaCosDec = pmRaCosDec;
    this.pmDec = pmDec;
    this.parallax = parallax;
    this.radialVelocity = radialVelocity;
    this.epochJd = epochJd;
    Object.freeze(this);
  }

  /** Spica (HIP 65474) from the Hipparcos new reduction (van Leeuwen 2007, CDS I/311). */
  static spica(): Star {
    const [ra, dec, pmRaCosDec, pmDec, parallax, radialVelocity, epochJd] = core().spica() as unknown as number[];
    return new Star({ name: "Spica", ra: ra!, dec: dec!, pmRaCosDec, pmDec, parallax, radialVelocity, epochJd });
  }

  /** @internal */
  _data(): Float64Array {
    return Float64Array.of(this.ra, this.dec, this.pmRaCosDec, this.pmDec, this.parallax, this.radialVelocity, this.epochJd);
  }
}

/** The models an {@link Ephemeris} uses. */
export interface EphemerisReport {
  /** Time-scale and Earth-orientation models. */
  readonly time: ModelReport;
  /** Which point represents Mars to Pluto. */
  readonly planetCenter: string;
  /** The apparent-place chain. */
  readonly apparentPlace: string;
}

/** An ayanamsa's value, radians: numbers, or arrays of the length of the times. */
export interface AyanamsaValue<F extends number | Float64Array = number | Float64Array> {
  /** From the mean equinox of date: subtract it from mean-ecliptic longitudes. */
  readonly mean: F;
  /** From the true equinox of date (mean + Δψ): subtract it from true-ecliptic longitudes. */
  readonly trueEquinox: F;
}

/**
 * A user-defined ayanamsa: `value` (radians) at `epochJd` (TT), carried
 * with the IAU 2006 general precession in longitude. `equinox` says what
 * `value` is measured from: `"mean"` (the mean ayanamsa at the epoch) or
 * `"true"` (the true ayanamsa; the mean value at the epoch is then `value`
 * minus the nutation in longitude there).
 */
export class PrecessingAyanamsa {
  readonly epochJd: number;
  readonly value: number;
  readonly name: string;
  readonly equinox: "mean" | "true";

  constructor({ epochJd, value, name = "user", equinox = "mean" }: { epochJd: number; value: number; name?: string; equinox?: "mean" | "true" }) {
    if (equinox !== "mean" && equinox !== "true") {
      throw new RangeError(`equinox must be 'mean' or 'true', not ${JSON.stringify(equinox)}`);
    }
    this.epochJd = epochJd;
    this.value = value;
    this.name = name;
    this.equinox = equinox;
    Object.freeze(this);
  }
}

/** A user-defined ayanamsa: `rate` (radians per Julian year) times the Julian years since `zeroYear`. */
export class LinearAyanamsa {
  readonly zeroYear: number;
  readonly rate: number;
  readonly name: string;

  constructor({ zeroYear, rate, name = "user" }: { zeroYear: number; rate: number; name?: string }) {
    this.zeroYear = zeroYear;
    this.rate = rate;
    this.name = name;
    Object.freeze(this);
  }
}

/** A user-defined ayanamsa: `value + rate·T + acceleration·T²` (radians), with `T` the Julian years since `epochJd` (TT). */
export class QuadraticAyanamsa {
  readonly epochJd: number;
  readonly value: number;
  readonly rate: number;
  readonly acceleration: number;
  readonly name: string;

  constructor({ epochJd, value, rate, acceleration = 0, name = "user" }: { epochJd: number; value: number; rate: number; acceleration?: number; name?: string }) {
    this.epochJd = epochJd;
    this.value = value;
    this.rate = rate;
    this.acceleration = acceleration;
    this.name = name;
    Object.freeze(this);
  }
}

/** A user-defined ayanamsa holding `star` at sidereal `longitude` (radians), from its apparent place in the true ecliptic of date. */
export class StarAyanamsa {
  readonly star: Star;
  readonly longitude: number;
  readonly name: string;

  constructor({ star, longitude, name = "user" }: { star: Star; longitude: number; name?: string }) {
    this.star = star;
    this.longitude = longitude;
    this.name = name;
    Object.freeze(this);
  }
}

/**
 * A built-in ayanamsa's name, a user definition, or a function of a
 * {@link Time} returning the mean ayanamsa in radians.
 */
export type AyanamsaSpec =
  | AyanamsaName
  | PrecessingAyanamsa
  | LinearAyanamsa
  | QuadraticAyanamsa
  | StarAyanamsa
  | ((t: Time) => Numbers);

/** Options for {@link Ephemeris}. */
export interface EphemerisOptions {
  /** The time-scale models (default: `new TimeScales()`). */
  timeScales?: TimeScales;
  /**
   * Which point represents Mars to Pluto: `"barycenter"` (default; the
   * system barycentre, as in the DE kernels, within 0.07″ of the planet's
   * centre) or `"body"` (the planet's centre; needs the JPL satellite
   * kernels).
   */
  planetCenter?: PlanetCenterName;
}

/** Options selecting a frame and corrections. */
export interface PositionOptions<J = Numbers> {
  /** The frame; `"true-ecliptic-of-date"` by default. */
  frame?: FrameName;
  /** The corrections; `"apparent"` by default. */
  corrections?: CorrectionsName | Corrections;
  /** Where the body is seen from; `"geocentric"` by default. */
  center?: CenterName;
  /** Geodetic latitude, radians: for, and only for, `center: "topocentric"`. */
  latitude?: Place<J>;
  /** East longitude, radians: for, and only for, `center: "topocentric"`. */
  longitude?: Place<J>;
  /** Height above the WGS 84 ellipsoid, metres; 0 by default (topocentric only). */
  height?: Place<J>;
}

/** An observer's place for a {@link Time} `J`: numbers for a single time. */
export type Place<J> = J extends number ? number : Numbers;

/** Options for {@link Ephemeris.houses}. */
export interface HousesOptions<J> {
  /** Geographic latitude, radians. */
  latitude: Place<J>;
  /** East longitude, radians. */
  longitude: Place<J>;
  system: HouseSystemName;
}

/** Options for {@link Ephemeris.horizontal}. */
export interface HorizontalOptions<J> {
  /** Geodetic latitude, radians. */
  latitude: Place<J>;
  /** East longitude, radians. */
  longitude: Place<J>;
  /** Height above the WGS 84 ellipsoid, metres; 0 by default. */
  height?: Place<J>;
  /** The corrections; `"apparent"` by default. */
  corrections?: CorrectionsName | Corrections;
}

/** Options for {@link Ephemeris.riseTransitSet}. */
export interface RiseTransitSetOptions {
  /** Geodetic latitude, radians. */
  latitude: number;
  /** East longitude, radians. */
  longitude: number;
  /** Height above the WGS 84 ellipsoid, metres; 0 by default. */
  height?: number;
  /** `"upper"` (default), `"center"` or `"lower"`. */
  limb?: LimbName;
  /** Bennett refraction (standard conditions by default), or `null` for airless. */
  refraction?: Refraction | null;
  /** The apparent altitude of the horizon, radians; 0 by default, negative for the dip seen from a height. */
  horizon?: number;
}

/**
 * Geocentric positions from JPL kernels.
 *
 * `kernels` is one kernel or an array of kernels: {@link SpkKernel}
 * objects or kernel bytes. When several cover the same body and time, the
 * later one is used. Kernels are shared, not copied, between ephemerides.
 */
export class Ephemeris {
  readonly #core: CoreEphemeris;
  readonly #timeScales: TimeScales;

  constructor(kernels: KernelSource | readonly KernelSource[], { timeScales, planetCenter = "barycenter" }: EphemerisOptions = {}) {
    const sources = Array.isArray(kernels) ? (kernels as readonly KernelSource[]) : [kernels as KernelSource];
    if (sources.length === 0) throw new RangeError("give at least one kernel");
    this.#timeScales = timeScales ?? new TimeScales();
    const c = core();
    const list = new c.CoreKernelList();
    for (const k of sources) list.push(kernelOf(k)._core);
    this.#core = call(() => new c.CoreEphemeris(list, this.#timeScales._core, planetCenter));
    list.free();
  }

  /** The time-scale models. */
  get timeScales(): TimeScales {
    return this.#timeScales;
  }

  /** The names and versions of the models in use. */
  describe(): EphemerisReport {
    const [planetCenter, apparentPlace] = this.#core.describe() as [string, string];
    return Object.freeze({ time: this.#timeScales.describe(), planetCenter, apparentPlace });
  }

  /**
   * Barycentric `[position, velocity]`, km and km/s, of the body with NAIF
   * ID `naifId` at `et`, TDB seconds past J2000, chaining kernel segments
   * to the solar-system barycentre. The same form as
   * {@link SpkKernel.state}.
   */
  barycentricState(naifId: number, et: number): [number[], number[]] {
    const s = call(() => this.#core.barycentricState(naifId, et));
    return [Array.from(s.subarray(0, 3)), Array.from(s.subarray(3, 6))];
  }

  /**
   * The position of `body` at `t` (any time scale).
   *
   * The default is the apparent geocentric position in the ecliptic and
   * true equinox of date. `center` chooses where the body is seen from:
   * `"geocentric"` (default), `"topocentric"` (an observer at geodetic
   * `latitude`, east `longitude`, radians, and `height`, metres, WGS 84;
   * arrays broadcast), `"heliocentric"` or `"barycentric"`. The corrections
   * are those of an observer at the centre; deflection by the Sun is
   * applied only from the Earth. `"earth"` is a body only for the
   * heliocentric and barycentric centres.
   *
   * @throws {KernelError} if the kernels do not cover the body at that time.
   */
  position<J extends Numbers>(
    body: BodyName | "earth",
    t: Time<J>,
    { frame = "true-ecliptic-of-date", corrections = "apparent", center = "geocentric", latitude, longitude, height = 0 }: PositionOptions<J> = {},
  ): Position<J> {
    const c = Corrections.named(corrections);
    if (center === "topocentric") {
      if (latitude === undefined || longitude === undefined) throw new TypeError('center "topocentric" needs latitude and longitude');
    } else if (latitude !== undefined || longitude !== undefined) {
      throw new TypeError('latitude and longitude are only for center "topocentric"');
    }
    if (center === "geocentric") {
      const { scalar, n, arrays } = timeArrays(t);
      const [a, b] = arrays as [Float64Array, Float64Array];
      const out = call(() => this.#core.position(body, a, b, t.scale, c.lightTime, c.deflection, c.aberration, frame));
      return position(out, n, scalar) as Position<J>;
    }
    const { scalar, n, arrays } = timeArrays(t, latitude ?? 0, longitude ?? 0, height);
    const [a, b, lat, lon, h] = arrays as [Float64Array, Float64Array, Float64Array, Float64Array, Float64Array];
    const out = call(() => this.#core.positionFrom(body, a, b, t.scale, center, lat, lon, h, c.lightTime, c.deflection, c.aberration, frame));
    return position(out, n, scalar) as Position<J>;
  }

  /**
   * The geocentric place of `star` at `t`.
   *
   * Proper motion, radial velocity and parallax are always applied
   * (light-time is part of them); `corrections` selects deflection and
   * aberration. The distance is 1/parallax in au (infinite without a
   * parallax).
   */
  starPosition<J extends Numbers>(star: Star, t: Time<J>, { frame = "true-ecliptic-of-date", corrections = "apparent" }: PositionOptions = {}): Position<J> {
    const c = Corrections.named(corrections);
    const { scalar, n, arrays } = timeArrays(t);
    const [a, b] = arrays as [Float64Array, Float64Array];
    const out = call(() => this.#core.starPosition(star.name, star._data(), a, b, t.scale, c.deflection, c.aberration, frame));
    return position(out, n, scalar) as Position<J>;
  }

  /**
   * A point of the Moon's orbit at `t`, in the mean or true ecliptic of
   * date.
   *
   * `"mean-node"` and `"mean-apogee"` are the mean elements of Simon et al.
   * (1994) (IERS Conventions); latitude 0, distance NaN. `"true-node"` and
   * `"osculating-apogee"` come from the osculating orbit of the geometric
   * geocentric Moon; the node has latitude 0 and distance NaN, the apogee
   * its own latitude and distance a(1 + e).
   */
  lunarPoint<J extends Numbers>(point: LunarPointName, t: Time<J>, { frame = "true-ecliptic-of-date" }: { frame?: FrameName } = {}): Position<J> {
    const { scalar, n, arrays } = timeArrays(t);
    const [a, b] = arrays as [Float64Array, Float64Array];
    return position(call(() => this.#core.lunarPoint(point, a, b, t.scale, frame)), n, scalar) as Position<J>;
  }

  /**
   * The ayanamsa at `t`, from the mean and the true equinox of date.
   *
   * Built-in names: `"lahiri"` (23°15′00.658″ from the true equinox on
   * 1956-03-21, Indian Astronomical Ephemeris), `"fagan-bradley"`
   * (24°02′31.36″ at B1950.0) and `"krishnamurti"` (zero on 291-03-23, KP),
   * all carried with IAU 2006 precession; `"new-kp"` (22°22′30″ on
   * 1900-04-15 + 50.2388475″ T + 0.000111″ T², T in years; KP & Astrology
   * Year Book 2003); `"raman"` (zero in 397, 50 1/3″/yr) and `"yukteshwar"`
   * (20°54′36″ at the 1894 vernal equinox, 54″/yr), linear as defined;
   * `"true-chitra"` (Spica's apparent longitude minus 180°).
   */
  ayanamsa<J extends Numbers>(ayanamsa: AyanamsaSpec, t: Time<J>): AyanamsaValue<J> {
    const { scalar, n, arrays } = timeArrays(t);
    const [a, b] = arrays as [Float64Array, Float64Array];
    if (typeof ayanamsa === "function") {
      const mean = flatten(ayanamsa(t)).arrays[0] as Float64Array;
      const tt = this.#timeScales.convert(t as Time, "tt");
      const [dpsi] = nutation(tt.jd1 as Numbers, tt.jd2 as Numbers, { model: this.#timeScales.nutation });
      const d = flatten(dpsi).arrays[0] as Float64Array;
      const m = mean.length === n ? mean : new Float64Array(n).fill(mean[0] as number);
      const tr = m.map((x, i) => x + (d[i] as number));
      return Object.freeze(scalar ? { mean: m[0], trueEquinox: tr[0] } : { mean: m, trueEquinox: tr }) as AyanamsaValue<J>;
    }
    let kind = "named";
    let name = "";
    let x = 0;
    let y = 0;
    let rate = 0;
    let accel = 0;
    let star: Star | undefined;
    if (typeof ayanamsa === "string") {
      name = ayanamsa;
    } else if (ayanamsa instanceof PrecessingAyanamsa) {
      kind = ayanamsa.equinox === "mean" ? "precessing" : "precessing-true";
      [name, x, y] = [ayanamsa.name, ayanamsa.epochJd, ayanamsa.value];
    } else if (ayanamsa instanceof LinearAyanamsa) {
      [kind, name, x, y] = ["linear", ayanamsa.name, ayanamsa.zeroYear, ayanamsa.rate];
    } else if (ayanamsa instanceof QuadraticAyanamsa) {
      [kind, name, x, y, rate, accel] = ["quadratic", ayanamsa.name, ayanamsa.epochJd, ayanamsa.value, ayanamsa.rate, ayanamsa.acceleration];
    } else if (ayanamsa instanceof StarAyanamsa) {
      [kind, name, y, star] = ["star", ayanamsa.name, ayanamsa.longitude, ayanamsa.star];
    } else {
      throw new TypeError(`not an ayanamsa: ${String(ayanamsa)}`);
    }
    const out = call(() => this.#core.ayanamsa(kind, name, x, y, rate, accel, star?.name, star?._data(), a, b, t.scale));
    return Object.freeze({ mean: part(out, 0, n, scalar), trueEquinox: part(out, 1, n, scalar) }) as AyanamsaValue<J>;
  }

  /**
   * The position of `body` in the sidereal zodiac of `ayanamsa`: the
   * true-ecliptic position with the true-equinox ayanamsa subtracted from
   * the longitude and from its speed.
   */
  siderealPosition<J extends Numbers>(
    body: BodyName,
    t: Time<J>,
    { ayanamsa, corrections = "apparent" }: { ayanamsa: AyanamsaSpec; corrections?: CorrectionsName | Corrections },
  ): Position<J> {
    const p = this.position(body, t, { frame: "true-ecliptic-of-date", corrections }) as Position;
    const h = 1 / 1440;
    const shift = (dt: number) => new Time(t.jd1 as Numbers, add(t.jd2 as Numbers, dt), { scale: t.scale }) as Time<J>;
    const ay = this.ayanamsa(ayanamsa, t).trueEquinox as Numbers;
    const before = this.ayanamsa(ayanamsa, shift(-h)).trueEquinox as Numbers;
    const after = this.ayanamsa(ayanamsa, shift(h)).trueEquinox as Numbers;
    const tau = 2 * Math.PI;
    const mod = (v: number) => ((v % tau) + tau) % tau;
    if (typeof p.longitude === "number") {
      return Object.freeze({
        ...p,
        longitude: mod(p.longitude - (ay as number)),
        longitudeSpeed: (p.longitudeSpeed as number) - ((after as number) - (before as number)) / (2 * h),
      }) as Position<J>;
    }
    const [ayA, beA, afA] = [ay, before, after].map((v) => v as Float64Array) as [Float64Array, Float64Array, Float64Array];
    const speed = p.longitudeSpeed as Float64Array;
    return Object.freeze({
      ...p,
      longitude: p.longitude.map((v, i) => mod(v - (ayA[i] as number))),
      longitudeSpeed: speed.map((v, i) => v - ((afA[i] as number) - (beA[i] as number)) / (2 * h)),
    }) as Position<J>;
  }

  /**
   * House cusps and angles at `t` for geographic `latitude` and east
   * `longitude` (radians; numbers or arrays of the times' length). ARMC is
   * the local apparent sidereal time and the obliquity the true obliquity,
   * so the cusps are in the true ecliptic of date.
   *
   * @throws {HouseError} where the system is undefined (Placidus and Koch
   * at polar latitudes).
   */
  houses<J extends Numbers>(t: Time<J>, { latitude, longitude, system }: HousesOptions<J>): Houses<J> {
    const { scalar, n, arrays } = timeArrays(t, latitude, longitude);
    const [a, b, lat, lon] = arrays as [Float64Array, Float64Array, Float64Array, Float64Array];
    return housesResult(call(() => this.#core.houses(system, a, b, t.scale, lat, lon)), n, scalar) as Houses<J>;
  }

  /**
   * Topocentric azimuth and altitude (no refraction) of `body` at `t` for
   * an observer at geodetic `latitude`, east `longitude` (radians) and
   * `height` (metres, WGS 84).
   */
  horizontal<J extends Numbers>(
    body: BodyName,
    t: Time<J>,
    { latitude, longitude, height = 0, corrections = "apparent" }: HorizontalOptions<J>,
  ): Horizontal<J> {
    const c = Corrections.named(corrections);
    const { scalar, n, arrays } = timeArrays(t, latitude, longitude, height);
    const [a, b, lat, lon, h] = arrays as [Float64Array, Float64Array, Float64Array, Float64Array, Float64Array];
    const out = call(() => this.#core.horizontal(body, a, b, t.scale, lat, lon, h, c.lightTime, c.deflection, c.aberration));
    const [azimuth, altitude, distance] = parts(out, 3, n, scalar);
    return Object.freeze({ azimuth, altitude, distance }) as Horizontal<J>;
  }

  /**
   * Rising, transits and setting of `body` in the day from `start`.
   *
   * An event happens when the `limb` (`"upper"` by default, `"center"` or
   * `"lower"`) reaches the apparent altitude `horizon` (radians; 0 by
   * default, negative for the dip seen from a height), with `refraction`
   * (Bennett, standard conditions by default; `null` for airless). Times
   * are found to 0.1 ms; the day is sampled every 10 minutes, so a body
   * that only grazes the horizon for less than that can be missed. When the
   * body does not rise or set, `alwaysAbove` or `alwaysBelow` says why.
   */
  riseTransitSet(
    body: BodyName,
    start: Time<number>,
    { latitude, longitude, height = 0, limb = "upper", refraction = STANDARD_REFRACTION, horizon = 0 }: RiseTransitSetOptions,
  ): RiseTransitSet {
    if (!(start instanceof Time) || typeof start.jd1 !== "number") {
      throw new TypeError("start must be a single Time");
    }
    const r = call(() =>
      this.#core.riseTransitSet(
        body,
        start.jd1,
        start.jd2,
        start.scale,
        latitude,
        longitude,
        height,
        limb,
        refraction !== null,
        refraction?.pressureHpa ?? 0,
        refraction?.temperatureC ?? 0,
        horizon,
      ),
    );
    const event = (k: number) => {
      const [a, b] = [r[2 * k] as number, r[2 * k + 1] as number];
      return Number.isNaN(a) ? null : fromNormalized(a, b, start.scale);
    };
    return Object.freeze({
      rise: event(0),
      transit: event(1),
      set: event(2),
      lowerTransit: event(3),
      alwaysAbove: r[8] === 1,
      alwaysBelow: r[9] === 1,
    });
  }

  /**
   * The equation of time at `t`: apparent minus mean solar time, as an
   * angle in radians (multiply by 720/π for minutes).
   */
  equationOfTime<J extends Numbers>(t: Time<J>): Out<J> {
    const { scalar, n, arrays } = timeArrays(t);
    const [a, b] = arrays as [Float64Array, Float64Array];
    return part(call(() => this.#core.equationOfTime(a, b, t.scale)), 0, n, scalar) as Out<J>;
  }
}

function add(x: Numbers, dt: number): Numbers {
  return typeof x === "number" ? x + dt : x.map((v) => v + dt);
}
