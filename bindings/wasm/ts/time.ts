// Calendars, Julian dates and time scales.
//
// Julian dates are held in two parts, jd1 + jd2: jd1 is the Julian date of
// a midnight (it ends in .5) and jd2 the fraction of the day, in [0, 1).
// This keeps the full precision of a double (about 10 ps) for the time of
// day. Years use astronomical numbering: year 0 is 1 BC, year -1 is 2 BC.

import { flatten, isOptions, part, parts, type Numbers, type Out } from "./array.js";
import { core } from "./core.js";
import { call, TimeError } from "./errors.js";
import type { NutationModelName } from "./earth.js";
import type { CoreTimeScales } from "./core/ephetron_wasm.js";

/** Julian day number of the first Gregorian day, 1582-10-15. */
export const GREGORIAN_REFORM_JDN = 2299161;

/** `"gregorian"` (proleptic), `"julian"` (proleptic) or `"mixed"`. */
export type CalendarName = "gregorian" | "julian" | "mixed";

/**
 * A calendar: proleptic Gregorian, proleptic Julian, or mixed.
 *
 * The mixed calendar is Julian before `firstGregorianJdn` and Gregorian
 * from it on. The default switch is the 1582 reform: Thursday 1582-10-04
 * (Julian) was followed by Friday 1582-10-15 (Gregorian), Julian day number
 * 2299161.
 */
export class Calendar {
  readonly kind: CalendarName;
  readonly firstGregorianJdn: number;

  constructor({ kind = "mixed", firstGregorianJdn = GREGORIAN_REFORM_JDN }: { kind?: CalendarName; firstGregorianJdn?: number } = {}) {
    if (!["gregorian", "julian", "mixed"].includes(kind)) {
      throw new RangeError(`unknown calendar ${JSON.stringify(kind)}`);
    }
    this.kind = kind;
    this.firstGregorianJdn = firstGregorianJdn;
    Object.freeze(this);
  }

  /**
   * The mixed calendar switching on Julian day number `firstGregorianJdn`
   * (for example 2361222 for Great Britain's 1752 switch, 1752-09-14).
   */
  static mixed(firstGregorianJdn: number = GREGORIAN_REFORM_JDN): Calendar {
    return new Calendar({ kind: "mixed", firstGregorianJdn });
  }
}

/** Options naming a calendar. */
export interface CalendarOptions {
  /** The calendar; `"mixed"` (switching in 1582) by default. */
  calendar?: CalendarName | Calendar;
}

function calendarOf(c: CalendarName | Calendar | undefined): Calendar {
  return c instanceof Calendar ? c : new Calendar({ kind: c ?? "mixed" });
}

/**
 * A calendar date and time of day: numbers, or arrays of one length
 * (`Int32Array` for the integer fields).
 */
export interface CalendarDateTime<F extends number | Float64Array = number | Float64Array> {
  readonly year: F extends number ? number : Int32Array;
  readonly month: F extends number ? number : Int32Array;
  readonly day: F extends number ? number : Int32Array;
  readonly hour: F extends number ? number : Int32Array;
  readonly minute: F extends number ? number : Int32Array;
  readonly second: F;
}

function calendarResult(out: Float64Array, n: number, scalar: boolean): CalendarDateTime {
  const [y, mo, d, h, mi, s] = parts(out, 6, n, scalar);
  const int = (x: number | Float64Array | undefined) => (typeof x === "number" ? x : Int32Array.from(x as Float64Array));
  return Object.freeze({ year: int(y), month: int(mo), day: int(d), hour: int(h), minute: int(mi), second: s }) as CalendarDateTime;
}

/** Splits trailing options from positional arguments. */
function withOptions<O>(args: unknown[]): [unknown[], O | undefined] {
  const last = args[args.length - 1];
  return isOptions(last) ? [args.slice(0, -1), last as O] : [args, undefined];
}

function calendarArgs(args: unknown[]): unknown[] {
  if (args.length < 3 || args.length > 6) {
    throw new TypeError("expected year, month, day and optionally hour, minute, second");
  }
  const [y, mo, d, h = 0, mi = 0, s = 0] = args;
  return [y, mo, d, h, mi, s];
}

/**
 * Two-part Julian date `[jd1, jd2]` of a calendar date and time.
 *
 * For time scales with 86 400 s per day (TAI, TT, TDB, UT1); UTC dates with
 * leap seconds need {@link TimeScales.utc}. Hour, minute and the date must
 * be integers, and second in [0, 60). Arguments are numbers or equal-length
 * arrays.
 *
 * @throws {TimeError} for a date that does not exist in the calendar
 * (including the days skipped at a mixed calendar's switch).
 */
export function jdFromCalendar<J extends Numbers>(year: J, month: Numbers, day: Numbers, options?: CalendarOptions): [Out<J>, Out<J>];
export function jdFromCalendar<J extends Numbers>(year: J, month: Numbers, day: Numbers, hour: Numbers, options?: CalendarOptions): [Out<J>, Out<J>];
export function jdFromCalendar<J extends Numbers>(year: J, month: Numbers, day: Numbers, hour: Numbers, minute: Numbers, options?: CalendarOptions): [Out<J>, Out<J>];
export function jdFromCalendar<J extends Numbers>(year: J, month: Numbers, day: Numbers, hour: Numbers, minute: Numbers, second: Numbers, options?: CalendarOptions): [Out<J>, Out<J>];
export function jdFromCalendar(...args: unknown[]): [Numbers, Numbers] {
  const [positional, options] = withOptions<CalendarOptions>(args);
  const cal = calendarOf(options?.calendar);
  const { scalar, n, arrays } = flatten(...calendarArgs(positional));
  const [y, mo, d, h, mi, s] = arrays as [Float64Array, Float64Array, Float64Array, Float64Array, Float64Array, Float64Array];
  const out = call(() => core().jdFromCalendar(y, mo, d, h, mi, s, cal.kind, cal.firstGregorianJdn));
  return [part(out, 0, n, scalar), part(out, 1, n, scalar)];
}

/**
 * Calendar date and time of day of a Julian date `jd1 + jd2`, for time
 * scales with 86 400 s per day.
 */
export function calendarFromJd<J extends Numbers>(jd1: J, jd2: Numbers = 0, options: CalendarOptions = {}): CalendarDateTime<Out<J>> {
  const cal = calendarOf(options.calendar);
  const { scalar, n, arrays } = flatten(jd1, jd2);
  const [a, b] = arrays as [Float64Array, Float64Array];
  return calendarResult(call(() => core().calendarFromJd(a, b, cal.kind, cal.firstGregorianJdn)), n, scalar) as CalendarDateTime<Out<J>>;
}

/** Splits `jd1 + jd2` into a midnight (ending in .5) and a fraction of the day in [0, 1), keeping full precision. */
export function normalizeJd<J extends Numbers>(jd1: J, jd2: Numbers = 0): [Out<J>, Out<J>] {
  const { scalar, n, arrays } = flatten(jd1, jd2);
  const [a, b] = arrays as [Float64Array, Float64Array];
  const out = call(() => core().normalizeJd(a, b));
  return [part(out, 0, n, scalar), part(out, 1, n, scalar)] as [Out<J>, Out<J>];
}

/** Observer terms for {@link tdbMinusTt}. */
export interface TdbOptions {
  /** UT1 as a fraction of a day. */
  ut?: Numbers;
  /** East longitude, radians. */
  elong?: Numbers;
  /** Distance from the spin axis, km. */
  u?: Numbers;
  /** Distance north of the equatorial plane, km. */
  v?: Numbers;
}

/**
 * TDB − TT in seconds at the Julian date `jd1 + jd2` (TT or TDB): the full
 * Fairhead & Bretagnon (1990) series. With no options it is the geocentric
 * value used by {@link TimeScales.convert}; the topocentric terms are at
 * most about 2 microseconds.
 */
export function tdbMinusTt<J extends Numbers>(jd1: J, jd2: Numbers = 0, { ut = 0, elong = 0, u = 0, v = 0 }: TdbOptions = {}): Out<J> {
  const { scalar, n, arrays } = flatten(jd1, jd2, ut, elong, u, v);
  const [a, b, c, d, e, f] = arrays as [Float64Array, Float64Array, Float64Array, Float64Array, Float64Array, Float64Array];
  return part(call(() => core().tdbMinusTt(a, b, c, d, e, f)), 0, n, scalar) as Out<J>;
}

/** The time scales, by name. */
export const Scale = Object.freeze({
  /** Coordinated Universal Time. */
  UTC: "utc",
  /** International Atomic Time. */
  TAI: "tai",
  /** Terrestrial Time: TAI + 32.184 s. */
  TT: "tt",
  /** Barycentric Dynamical Time: TT plus a periodic term under 1.7 ms. */
  TDB: "tdb",
  /** Universal Time, following the Earth's rotation. */
  UT1: "ut1",
} as const);

/** A time scale: `"utc"`, `"tai"`, `"tt"`, `"tdb"` or `"ut1"`. */
export type ScaleName = (typeof Scale)[keyof typeof Scale];

const SCALES: readonly string[] = Object.values(Scale);

function checkScale(scale: unknown): ScaleName {
  if (typeof scale !== "string" || !SCALES.includes(scale)) {
    throw new RangeError(`unknown time scale ${JSON.stringify(scale)}; expected one of ${SCALES.join(", ")}`);
  }
  return scale as ScaleName;
}

/** Options for a {@link Time}. */
export interface TimeOptions {
  /** The time scale. */
  scale: ScaleName;
}

/** Options for {@link Time.fromCalendar}. */
export interface FromCalendarOptions extends TimeOptions, CalendarOptions {}

/**
 * An instant, or an array of instants, in one time scale.
 *
 * Held as a two-part Julian date normalised so that `jd1` is a midnight
 * (ends in .5) and `jd2` is the fraction of the day, in [0, 1). For UTC the
 * date is a quasi Julian date: each UTC day spans one unit, whether it
 * lasts 86 399, 86 400 or 86 401 seconds.
 *
 * A `Time` built from numbers holds numbers (`Time<number>`); one built
 * from arrays holds `Float64Array`s.
 */
export class Time<J extends Numbers = Numbers> {
  /** The time scale. */
  readonly scale: ScaleName;
  /** The midnight part of the Julian date (ends in .5). */
  readonly jd1: J;
  /** The fraction of the day since `jd1`, in [0, 1). */
  readonly jd2: J;

  /**
   * The instant `jd1 + jd2` (any split) in `scale`.
   *
   * @example new Time(2451545.0, { scale: "tt" })
   */
  constructor(jd1: J, options: TimeOptions);
  constructor(jd1: J, jd2: Numbers, options: TimeOptions);
  constructor(jd1: J, jd2OrOptions: Numbers | TimeOptions, maybeOptions?: TimeOptions) {
    const [jd2, options] = isOptions(jd2OrOptions) ? [0, jd2OrOptions as TimeOptions] : [jd2OrOptions as Numbers, maybeOptions];
    this.scale = checkScale(options?.scale);
    const [a, b] = normalizeJd(jd1, jd2);
    this.jd1 = a as J;
    this.jd2 = b as J;
    Object.freeze(this);
  }

  /**
   * The instant of a calendar date and clock time in `options.scale`, for
   * the scales with 86 400 s per day (TAI, TT, TDB, UT1); see
   * {@link jdFromCalendar}.
   *
   * UTC dates need {@link TimeScales.utc}, which knows the leap seconds;
   * UTC is undefined before 1960, so earlier civil times are usually given
   * in UT1.
   *
   * @example Time.fromCalendar(2024, 3, 20, 12, { scale: "tt" })
   */
  static fromCalendar<J extends Numbers>(year: J, month: Numbers, day: Numbers, options: FromCalendarOptions): Time<Out<J>>;
  static fromCalendar<J extends Numbers>(year: J, month: Numbers, day: Numbers, hour: Numbers, options: FromCalendarOptions): Time<Out<J>>;
  static fromCalendar<J extends Numbers>(year: J, month: Numbers, day: Numbers, hour: Numbers, minute: Numbers, options: FromCalendarOptions): Time<Out<J>>;
  static fromCalendar<J extends Numbers>(year: J, month: Numbers, day: Numbers, hour: Numbers, minute: Numbers, second: Numbers, options: FromCalendarOptions): Time<Out<J>>;
  static fromCalendar(...args: unknown[]): Time {
    const [positional, options] = withOptions<FromCalendarOptions>(args);
    const scale = checkScale(options?.scale);
    if (scale === "utc") {
      throw new TimeError("UTC days can have a leap second; use TimeScales.utc for UTC dates");
    }
    const [y, mo, d, h, mi, s] = calendarArgs(positional) as Numbers[];
    const [jd1, jd2] = (jdFromCalendar as (...a: unknown[]) => [Numbers, Numbers])(y, mo, d, h, mi, s, { calendar: options?.calendar });
    return fromNormalized(jd1, jd2, scale);
  }

  /** The Julian date as one number (loses precision: about 40 µs). */
  get jd(): J {
    return combine(this.jd1, this.jd2, 0) as J;
  }

  /** The Modified Julian Date as one number (loses some precision). */
  get mjd(): J {
    return combine(this.jd1, this.jd2, 2400000.5) as J;
  }

  /** The array shape: `[]` for a single time, `[n]` for an array. */
  get shape(): number[] {
    return typeof this.jd1 === "number" ? [] : [this.jd1.length];
  }

  /** Whether `other` is the same instants in the same scale. */
  equals(other: Time): boolean {
    if (!(other instanceof Time) || other.scale !== this.scale) return false;
    if (typeof this.jd1 === "number" || typeof other.jd1 === "number") {
      return this.jd1 === other.jd1 && this.jd2 === other.jd2;
    }
    const [a1, a2, b1, b2] = [this.jd1, this.jd2 as Float64Array, other.jd1, other.jd2 as Float64Array];
    return a1.length === b1.length && a1.every((x, i) => x === b1[i] && a2[i] === b2[i]);
  }

  toString(): string {
    const show = (x: Numbers) => (typeof x === "number" ? String(x) : `[${Array.from(x).join(", ")}]`);
    return `Time(jd1=${show(this.jd1)}, jd2=${show(this.jd2)}, scale=${this.scale})`;
  }
}

function combine(a: Numbers, b: Numbers, offset: number): Numbers {
  if (typeof a === "number") return a - offset + (b as number);
  const bb = b as Float64Array;
  return a.map((x, i) => x - offset + (bb[i] as number));
}

/** A Time from parts already normalised (internal). */
export function fromNormalized<J extends Numbers>(jd1: J, jd2: J, scale: ScaleName): Time<J> {
  const t = Object.create(Time.prototype) as { -readonly [K in keyof Time<J>]: Time<J>[K] };
  t.scale = scale;
  t.jd1 = jd1;
  t.jd2 = jd2;
  return Object.freeze(t) as unknown as Time<J>;
}

/** The parts of a Time as arrays, and whether it is a single time. */
export function timeArrays(t: Time, ...more: unknown[]): { scalar: boolean; n: number; arrays: Float64Array[] } {
  if (!(t instanceof Time)) {
    throw new TypeError("expected a Time");
  }
  return flatten(t.jd1, t.jd2, ...more);
}

/** The models a {@link TimeScales} uses. */
export interface ModelReport {
  /** The leap-second table and its expiry. */
  readonly leapSeconds: string;
  /** The policy for UTC beyond the table. */
  readonly utcPolicy: string;
  /** The TDB − TT model. */
  readonly tdb: string;
  /** The source of UT1: the ΔT model (name and version) or UT1 − UTC. */
  readonly ut1: string;
  /** Whether extrapolated ΔT is allowed. */
  readonly deltaTPolicy: string;
  /** The precession model (for sidereal time). */
  readonly precession: string;
  /** The nutation model (for apparent sidereal time). */
  readonly nutation: string;
}

/**
 * A user-supplied ΔT table: `seconds` at increasing Julian epochs `years`
 * (2000.0 + (JD(TT) − 2451545.0) / 365.25), interpolated with 4-point
 * Lagrange polynomials. Dates outside it throw {@link DeltaTRangeError}.
 */
export class DeltaTTable {
  readonly years: Float64Array;
  readonly seconds: Float64Array;
  readonly name: string;

  constructor({ years, seconds, name = "user" }: { years: ArrayLike<number>; seconds: ArrayLike<number>; name?: string }) {
    this.years = Float64Array.from(years);
    this.seconds = Float64Array.from(seconds);
    this.name = name;
    Object.freeze(this);
  }
}

/**
 * A user-supplied table of UT1 − UTC (seconds) at 0h UTC on the days
 * `mjd`, for example from the IERS EOP C04 series or Bulletin A.
 * Interpolated in UT1 − TAI with 4-point Lagrange polynomials; dates
 * outside it throw {@link EopRangeError}.
 */
export class EopTable {
  readonly mjd: Float64Array;
  readonly ut1MinusUtc: Float64Array;
  readonly name: string;

  constructor({ mjd, ut1MinusUtc, name = "user" }: { mjd: ArrayLike<number>; ut1MinusUtc: ArrayLike<number>; name?: string }) {
    this.mjd = Float64Array.from(mjd);
    this.ut1MinusUtc = Float64Array.from(ut1MinusUtc);
    this.name = name;
    Object.freeze(this);
  }
}

/** How a ΔT value was obtained. */
export type DeltaTRegimeName = "observed" | "predicted" | "reconstructed" | "extrapolated" | "user-supplied";

const REGIMES: readonly DeltaTRegimeName[] = ["observed", "predicted", "reconstructed", "extrapolated", "user-supplied"];

/** ΔT = TT − UT1 in seconds, and how each value was obtained. */
export interface DeltaT<F extends number | Float64Array = number | Float64Array> {
  readonly seconds: F;
  /** `"observed"`, `"predicted"`, `"reconstructed"`, `"extrapolated"` or `"user-supplied"` (an array for arrays of times). */
  readonly regime: F extends number ? DeltaTRegimeName : DeltaTRegimeName[];
}

/** `"error"` or `"assume_no_new_leap_seconds"`. */
export type UtcPolicyName = "error" | "assume_no_new_leap_seconds";
/** A built-in ΔT model. */
export type DeltaTModelName = "builtin" | "espenak-meeus-2006";

/** Options for {@link TimeScales}. */
export interface TimeScalesOptions {
  /**
   * What to do with UTC on or after the leap-second table's expiry:
   * `"assume_no_new_leap_seconds"` (default) keeps the last TAI − UTC
   * offset; `"error"` throws {@link UtcRangeError}. UTC before 1960 always
   * throws.
   */
  utcBeyondTable?: UtcPolicyName;
  /**
   * The text of a newer IERS `Leap_Second.dat`, to use instead of the
   * built-in table. (Python takes a file path, `leap_second_file`; the
   * WebAssembly package has no file system, so pass the file's contents.)
   */
  leapSecondFileText?: string;
  /**
   * The ΔT model used for UT1: `"builtin"` (measurements from 1955 with
   * USNO's predictions, the Morrison et al. 2021 spline from −720,
   * documented extrapolations outside), `"espenak-meeus-2006"`, a constant
   * in seconds, or a {@link DeltaTTable}.
   */
  deltaT?: DeltaTModelName | number | DeltaTTable;
  /**
   * Use ΔT values outside the model's data (before −720 or after USNO's
   * predictions for `"builtin"`), reported with regime `"extrapolated"`.
   * Default `true`; `false` throws {@link DeltaTRangeError} for them.
   */
  deltaTExtrapolation?: boolean;
  /** Take UT1 from UT1 − UTC instead of ΔT: a constant in seconds, or an {@link EopTable}. */
  ut1MinusUtc?: number | EopTable | null;
  /**
   * The nutation model for apparent sidereal time: `"iau2000a"` (default;
   * with the IAU 2006 adjustments) or `"iau2000b"` (abridged: pole within
   * about 1 mas of 2000A, GAST within a few mas).
   */
  nutation?: NutationModelName;
}

/**
 * The models and policies for converting between time scales.
 *
 * Nothing is global: each `TimeScales` holds its own tables and policies.
 */
export class TimeScales {
  /** @internal */
  readonly _core: CoreTimeScales;
  readonly #nutation: NutationModelName;

  constructor({
    utcBeyondTable = "assume_no_new_leap_seconds",
    leapSecondFileText,
    deltaT = "builtin",
    deltaTExtrapolation = true,
    ut1MinusUtc = null,
    nutation = "iau2000a",
  }: TimeScalesOptions = {}) {
    const table = deltaT instanceof DeltaTTable ? deltaT : undefined;
    const constant = typeof deltaT === "number" ? deltaT : undefined;
    const model = typeof deltaT === "string" ? deltaT : "builtin";
    const eop = ut1MinusUtc instanceof EopTable ? ut1MinusUtc : undefined;
    const dut1 = typeof ut1MinusUtc === "number" ? ut1MinusUtc : undefined;
    if (deltaT !== undefined && table === undefined && constant === undefined && typeof deltaT !== "string") {
      throw new TypeError("deltaT must be a model name, a number or a DeltaTTable");
    }
    this.#nutation = nutation;
    const c = core();
    this._core = call(
      () =>
        new c.CoreTimeScales(
          utcBeyondTable,
          leapSecondFileText,
          model,
          constant,
          table?.years,
          table?.seconds,
          table?.name,
          deltaTExtrapolation,
          dut1,
          eop?.mjd,
          eop?.ut1MinusUtc,
          eop?.name,
          nutation,
        ),
    );
  }

  /** The nutation model. */
  get nutation(): NutationModelName {
    return this.#nutation;
  }

  /** The names and versions of the models in use. */
  describe(): ModelReport {
    const [leapSeconds, utcPolicy, tdb, ut1, deltaTPolicy, precession, nutation] = this._core.describe() as string[];
    return Object.freeze({ leapSeconds, utcPolicy, tdb, ut1, deltaTPolicy, precession, nutation }) as ModelReport;
  }

  /**
   * UTC instants from Gregorian dates and clock times. During a leap
   * second, `second` may be in [60, 61) at 23:59. Arguments are numbers or
   * equal-length arrays.
   */
  utc<J extends Numbers>(year: J, month: Numbers, day: Numbers, hour: Numbers = 0, minute: Numbers = 0, second: Numbers = 0): Time<Out<J>> {
    const { scalar, n, arrays } = flatten(year, month, day, hour, minute, second);
    const [y, mo, d, h, mi, s] = arrays as [Float64Array, Float64Array, Float64Array, Float64Array, Float64Array, Float64Array];
    const out = call(() => this._core.utc(y, mo, d, h, mi, s));
    return fromNormalized(part(out, 0, n, scalar), part(out, 1, n, scalar), "utc") as Time<Out<J>>;
  }

  /** Gregorian date and clock time of UTC instants (23:59:60.x during a leap second). */
  utcToCalendar<J extends Numbers>(t: Time<J>): CalendarDateTime<J> {
    if (t.scale !== "utc") {
      throw new TimeError(`expected a UTC time, got ${t.scale.toUpperCase()}`);
    }
    const { scalar, n, arrays } = timeArrays(t);
    const [a, b] = arrays as [Float64Array, Float64Array];
    return calendarResult(call(() => this._core.utcToCalendar(a, b)), n, scalar) as CalendarDateTime<J>;
  }

  /** `t` converted to the time scale `to`. */
  convert<J extends Numbers>(t: Time<J>, to: ScaleName): Time<J> {
    const target = checkScale(to);
    if (target === t.scale) return t;
    const { scalar, n, arrays } = timeArrays(t);
    const [a, b] = arrays as [Float64Array, Float64Array];
    const out = call(() => this._core.convert(a, b, t.scale, target));
    return fromNormalized(part(out, 0, n, scalar), part(out, 1, n, scalar), target) as Time<J>;
  }

  /** Earth rotation angle (IAU 2000), radians in [0, 2π), at `t` (any scale; converted to UT1). */
  earthRotationAngle<J extends Numbers>(t: Time<J>): Out<J> {
    return this.#angle(t, "era");
  }

  /** Greenwich mean sidereal time (IAU 2006), radians in [0, 2π), at `t` (any scale; uses UT1 and TT). */
  gmst<J extends Numbers>(t: Time<J>): Out<J> {
    return this.#angle(t, "gmst");
  }

  /**
   * Greenwich apparent sidereal time, radians in [0, 2π), at `t` (any
   * scale): IAU 2006 precession with this object's nutation model, computed
   * as ERA minus the equation of the origins.
   */
  gast<J extends Numbers>(t: Time<J>): Out<J> {
    return this.#angle(t, "gast");
  }

  /** GAST − GMST, radians in [−π, π), at `t` (any scale). */
  equationOfEquinoxes<J extends Numbers>(t: Time<J>): Out<J> {
    return this.#angle(t, "ee");
  }

  #angle<J extends Numbers>(t: Time<J>, kind: string): Out<J> {
    const { scalar, n, arrays } = timeArrays(t);
    const [a, b] = arrays as [Float64Array, Float64Array];
    return part(call(() => this._core.angle(a, b, t.scale, kind)), 0, n, scalar) as Out<J>;
  }

  /**
   * ΔT = TT − UT1 at `t` (any scale), and how it was obtained.
   *
   * @throws {DeltaTRangeError} for extrapolated values when
   * `deltaTExtrapolation` is `false`.
   */
  deltaT<J extends Numbers>(t: Time<J>): DeltaT<Out<J>> {
    const { scalar, n, arrays } = timeArrays(t);
    const [a, b] = arrays as [Float64Array, Float64Array];
    const out = call(() => this._core.deltaT(a, b, t.scale));
    const seconds = part(out, 0, n, scalar);
    const codes = out.subarray(n, 2 * n);
    const names = Array.from(codes, (c) => REGIMES[c] as DeltaTRegimeName);
    return Object.freeze({ seconds, regime: scalar ? names[0] : names }) as DeltaT<Out<J>>;
  }
}
