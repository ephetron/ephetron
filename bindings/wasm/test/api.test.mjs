// The JavaScript API: loading, arguments, broadcasting, errors and the
// parts of the API written in TypeScript. Numerics are checked by
// fixtures.test.mjs and native.test.mjs.

import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { describe, test } from "node:test";

// helpers.mjs imports the Node entry point, which loads the module; the
// browser entry point's init() is tested in browser-entry.test.mjs.
import * as browser from "../dist/index.js";

import { fullKernel, needsKernel, radians } from "./helpers.mjs";

const {
  Calendar,
  Corrections,
  DeltaTTable,
  EopTable,
  Ephemeris,
  GREGORIAN_REFORM_JDN,
  HouseError,
  KernelError,
  LinearAyanamsa,
  PrecessingAyanamsa,
  QuadraticAyanamsa,
  Refraction,
  Scale,
  SpkKernel,
  Star,
  StarAyanamsa,
  Time,
  TimeError,
  TimeScales,
  UtcRangeError,
  DeltaTRangeError,
  EopRangeError,
  calendarFromJd,
  houses,
  jdFromCalendar,
  normalizeJd,
  nutation,
  subsetKernel,
} = browser;

test("exports", () => {
  // The public names; additions only within 0.2.x (as tests/python_api.txt
  // for Python).
  assert.deepEqual(Object.keys(browser).sort(), [
    "Calendar", "Corrections", "DeltaTRangeError", "DeltaTTable", "EopRangeError", "EopTable", "Ephemeris",
    "GREGORIAN_REFORM_JDN", "HIPPARCOS_EPOCH_JD", "HouseError", "KernelError", "LinearAyanamsa",
    "PrecessingAyanamsa", "QuadraticAyanamsa", "Refraction", "STANDARD_REFRACTION", "Scale", "SpkKernel",
    "Star", "StarAyanamsa", "Time", "TimeError", "TimeScales", "UtcRangeError", "calendarFromJd", "houses",
    "init", "jdFromCalendar", "normalizeJd", "nutation", "refraction", "subsetKernel", "tdbMinusTt", "version",
  ]);
});

describe("Time", () => {
  test("normalises and keeps the scale", () => {
    const t = new Time(2451545.25, { scale: "tt" });
    assert.deepEqual([t.jd1, t.jd2, t.scale], [2451544.5, 0.75, "tt"]);
    assert.deepEqual(t.shape, []);
    assert.equal(t.jd, 2451545.25);
    assert.equal(t.mjd, 51544.75);
    assert.ok(t.equals(new Time(2451544.5, 0.75, { scale: "tt" })));
    assert.ok(!t.equals(new Time(2451545.25, { scale: "tdb" })));
    assert.equal(String(t), "Time(jd1=2451544.5, jd2=0.75, scale=tt)");
    assert.ok(Object.isFrozen(t));
    assert.equal(Scale.UT1, "ut1");
  });

  test("arrays", () => {
    const t = new Time(Float64Array.of(2451545.0, 2451546.0), 0.25, { scale: "utc" });
    assert.ok(t.jd1 instanceof Float64Array);
    assert.deepEqual(Array.from(t.jd2), [0.75, 0.75]);
    assert.deepEqual(t.shape, [2]);
    assert.throws(() => new Time(Float64Array.of(1, 2), Float64Array.of(1, 2, 3), { scale: "tt" }), RangeError);
    assert.throws(() => new Time(2451545, { scale: "gps" }), /unknown time scale/);
    assert.throws(() => new Time("2451545", { scale: "tt" }), TypeError);
  });

  test("fromCalendar takes 3 to 6 numbers and options", () => {
    const a = Time.fromCalendar(2000, 1, 1, 12, { scale: "tt" });
    assert.equal(a.jd, 2451545.0);
    const b = Time.fromCalendar(2000, 1, 1, 12, 0, 0, { scale: "tt" });
    assert.ok(a.equals(b));
    const c = Time.fromCalendar(Float64Array.of(2000, 2001), 1, 1, { scale: "tdb" });
    assert.deepEqual(Array.from(c.jd1), [2451544.5, 2451910.5]);
    assert.throws(() => Time.fromCalendar(2000, 1, 1, { scale: "utc" }), TimeError);
    assert.throws(() => Time.fromCalendar(1582, 10, 10, { scale: "tt" }), TimeError);
    const julian = Time.fromCalendar(1582, 10, 10, { scale: "tt", calendar: "julian" });
    assert.equal(julian.jd1, 2299165.5);
  });
});

describe("calendars", () => {
  test("round trip and calendars", () => {
    const [jd1, jd2] = jdFromCalendar(2024, 2, 29, 6, 30, 15.5);
    const d = calendarFromJd(jd1, jd2);
    assert.deepEqual([d.year, d.month, d.day, d.hour, d.minute, d.second], [2024, 2, 29, 6, 30, 15.5]);
    const arr = calendarFromJd(Float64Array.of(2299159.5, 2299160.5));
    assert.ok(arr.year instanceof Int32Array && arr.second instanceof Float64Array);
    assert.deepEqual([...arr.month, ...arr.day], [10, 10, 4, 15]);
    const gb = Calendar.mixed(2361222);
    // Great Britain: 1752-09-02 (Julian) was followed by 1752-09-14.
    assert.deepEqual(calendarFromJd(Float64Array.of(2361220.5, 2361221.5), 0, { calendar: gb }).day, Int32Array.of(2, 14));
    assert.equal(GREGORIAN_REFORM_JDN, 2299161);
    assert.deepEqual(normalizeJd(2451545.0), [2451544.5, 0.5]);
    assert.throws(() => jdFromCalendar(2023, 2, 29), TimeError);
    assert.throws(() => jdFromCalendar(2024, 1, 1.5), /integer/);
    assert.throws(() => new Calendar({ kind: "lunar" }), RangeError);
  });

  test("errors in batches name the element", () => {
    assert.throws(() => jdFromCalendar(Float64Array.of(2024, 2023), 2, 29), /^TimeError: element 1: /);
  });
});

describe("TimeScales", () => {
  test("options and reports", () => {
    const ts = new TimeScales({ nutation: "iau2000b", deltaT: 69.2 });
    assert.equal(ts.nutation, "iau2000b");
    const r = ts.describe();
    assert.deepEqual(Object.keys(r), ["leapSeconds", "utcPolicy", "tdb", "ut1", "deltaTPolicy", "precession", "nutation"]);
    assert.match(r.ut1, /69\.2/);
    const t = Time.fromCalendar(2020, 1, 1, { scale: "tt" });
    assert.ok(Math.abs(ts.deltaT(t).seconds - 69.2) < 1e-12);
    assert.equal(new TimeScales().deltaT(t).regime, "observed");
    assert.throws(() => new TimeScales({ nutation: "iau1980" }), RangeError);
    assert.throws(() => new TimeScales({ deltaT: {} }), TypeError);
  });

  test("UTC policies and leap seconds", () => {
    const ts = new TimeScales();
    assert.throws(() => ts.utc(1959, 12, 31), UtcRangeError);
    assert.doesNotThrow(() => ts.utc(2200, 1, 1)); // default: no new leap seconds
    assert.equal(ts.describe().utcPolicy, "assume no new leap seconds");
    assert.throws(() => new TimeScales({ utcBeyondTable: "error" }).utc(2200, 1, 1), UtcRangeError);
    const leap = ts.utc(2016, 12, 31, 23, 59, 60.5);
    const d = ts.utcToCalendar(leap);
    assert.deepEqual([d.hour, d.minute, d.second], [23, 59, 60.5]);
    assert.throws(() => ts.utcToCalendar(Time.fromCalendar(2000, 1, 1, { scale: "tt" })), TimeError);
    assert.throws(() => new TimeScales({ leapSecondFileText: "not a leap second file" }), TimeError);
  });

  test("tables", () => {
    const table = new DeltaTTable({ years: [2000, 2001, 2002, 2003], seconds: [64, 64.5, 65, 65.5], name: "mine" });
    const ts = new TimeScales({ deltaT: table });
    const t = Time.fromCalendar(2001, 7, 2, { scale: "tt" });
    assert.equal(ts.deltaT(t).regime, "user-supplied");
    assert.throws(() => ts.deltaT(Time.fromCalendar(2010, 1, 1, { scale: "tt" })), DeltaTRangeError);
    const eop = new EopTable({ mjd: [58849, 58850, 58851, 58852], ut1MinusUtc: [-0.17, -0.171, -0.172, -0.173] });
    const e = new TimeScales({ ut1MinusUtc: eop });
    assert.match(e.describe().ut1, /user/);
    assert.throws(() => e.convert(e.utc(2021, 1, 1), "ut1"), EopRangeError);
    const far = Time.fromCalendar(2200, 1, 1, { scale: "tt" });
    assert.equal(new TimeScales().deltaT(far).regime, "extrapolated"); // default
    assert.throws(() => new TimeScales({ deltaTExtrapolation: false }).deltaT(far), DeltaTRangeError);
  });

  test("conversions and angles keep shape", () => {
    const ts = new TimeScales();
    const t = ts.utc(Float64Array.of(2020, 2021), 6, 1);
    const tt = ts.convert(t, "tt");
    assert.equal(tt.scale, "tt");
    assert.ok(tt.jd1 instanceof Float64Array);
    assert.equal(ts.convert(tt, "tt"), tt);
    assert.ok(ts.gast(t) instanceof Float64Array);
    assert.equal(typeof ts.gmst(ts.utc(2020, 6, 1)), "number");
    assert.equal(ts.deltaT(t).regime.length, 2);
    const [dpsi] = nutation(2451545.0, 0, { model: "iau2000b" });
    assert.equal(typeof dpsi, "number");
  });
});

describe("kernels and ephemeris", { skip: needsKernel }, () => {
  test("SpkKernel", () => {
    const k = SpkKernel.fromBytes(fullKernel());
    const segs = k.segments();
    assert.equal(segs.length, 14);
    const moon = segs.find((s) => s.target === 301);
    assert.deepEqual([moon.center, moon.dataType, moon.frame, moon.supported], [3, 2, 1, true]);
    const [pos, vel] = k.state(301, 3, 0.0);
    assert.equal(Math.round(Math.hypot(...pos)), 397559);
    assert.equal(vel.length, 3);
    assert.throws(() => k.state(499, 0, 0.0), KernelError);
    assert.throws(() => SpkKernel.fromBytes(new Uint8Array(2048)), KernelError);
    assert.throws(() => SpkKernel.fromBytes("de440s.bsp"), TypeError);
    // An ArrayBuffer works too.
    const buf = fullKernel();
    const ab = buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.byteLength);
    assert.equal(SpkKernel.fromBytes(ab).segments().length, 14);
  });

  test("subsets", () => {
    const k = SpkKernel.fromBytes(fullKernel());
    const start = Time.fromCalendar(2024, 1, 1, { scale: "tdb" });
    const end = Time.fromCalendar(2025, 1, 1, { scale: "tdb" });
    const small = subsetKernel(k, { bodies: ["sun", "moon"], start, end });
    assert.ok(small instanceof Uint8Array && small.length < 200_000);
    const segs = SpkKernel.fromBytes(small).segments();
    assert.deepEqual(segs.map((s) => s.target).sort((a, b) => a - b), [3, 10, 301, 399]);
    const t = Time.fromCalendar(2024, 6, 1, { scale: "tt" });
    const a = new Ephemeris(k).position("moon", t);
    const b = new Ephemeris(small).position("moon", t);
    assert.deepEqual(a, b);
    assert.throws(() => new Ephemeris(small).position("mars", t), KernelError);
    assert.throws(() => subsetKernel(k, { bodies: ["vulcan"] }), /unknown body/);
    assert.throws(() => k.subset([499]), KernelError);
    assert.equal(SpkKernel.fromBytes(k.subset(null, 0, 86400)).segments().length, 14);
  });

  test("ephemeris options", () => {
    const k = SpkKernel.fromBytes(fullKernel());
    assert.throws(() => new Ephemeris([]), RangeError);
    const body = new Ephemeris([k, k], { planetCenter: "body" });
    assert.match(body.describe().planetCenter, /centre|center/i);
    assert.throws(() => body.position("mars", Time.fromCalendar(2024, 1, 1, { scale: "tt" })), KernelError);
    assert.throws(() => new Ephemeris(k, { planetCenter: "middle" }), RangeError);
    const eph = new Ephemeris(k);
    assert.ok(eph.timeScales instanceof TimeScales);
    assert.equal(eph.describe().time.precession, eph.timeScales.describe().precession);
  });

  test("positions, frames and corrections", () => {
    const eph = new Ephemeris(fullKernel());
    const t = eph.timeScales.utc(2024, 3, 20, 3, 6);
    const p = eph.position("sun", t);
    assert.equal(typeof p.longitude, "number");
    assert.ok(Object.isFrozen(p));
    const g = eph.position("sun", t, { corrections: "geometric", frame: "icrf" });
    const g2 = eph.position("sun", t, { corrections: new Corrections({ lightTime: false, deflection: false, aberration: false }), frame: "icrf" });
    assert.deepEqual(g, g2);
    assert.throws(() => eph.position("sun", t, { corrections: "true" }), RangeError);
    assert.throws(() => eph.position("vulcan", t), RangeError);
    assert.throws(() => eph.position("sun", t, { frame: "galactic" }), RangeError);
    const many = eph.position("moon", eph.timeScales.utc(2024, 3, Float64Array.of(20, 21, 22)));
    assert.equal(many.longitude.length, 3);
    assert.equal(many.longitude[0], eph.position("moon", t.constructor === Time ? eph.timeScales.utc(2024, 3, 20) : t).longitude);
  });

  test("centers and J2000 frames", () => {
    const eph = new Ephemeris(fullKernel());
    const t = new Time(2451545.0, { scale: "tt" });
    assert.throws(() => eph.position("moon", t, { center: "topocentric", latitude: 0.5 }), TypeError);
    assert.throws(() => eph.position("moon", t, { latitude: 0.5, longitude: 0.1 }), TypeError);
    assert.throws(() => eph.position("moon", t, { center: "selenocentric" }), RangeError);
    assert.throws(() => eph.position("earth", t), RangeError);
    assert.throws(() => eph.position("sun", t, { center: "heliocentric" }), RangeError);
    const e = eph.position("earth", t, { center: "heliocentric", corrections: "geometric", frame: "icrf" });
    const s = eph.position("sun", t, { corrections: "geometric", frame: "icrf" });
    assert.ok(Math.abs(e.distance - s.distance) < 1e-15);
    const topo = eph.position("moon", new Time(Float64Array.of(2451545.0, 2451545.25), { scale: "tt" }), {
      center: "topocentric",
      latitude: Float64Array.of(0, 0.9),
      longitude: 0,
    });
    assert.equal(topo.longitude.length, 2);
    const icrf = eph.position("mars", t, { frame: "icrf" });
    const j2000 = eph.position("mars", t, { frame: "mean-equator-j2000" });
    assert.ok(Math.abs(icrf.longitude - j2000.longitude) > 0 && Math.abs(icrf.longitude - j2000.longitude) < 1.5e-7);
  });

  test("stars and lunar points", () => {
    const eph = new Ephemeris(fullKernel());
    const t = Time.fromCalendar(2024, 1, 1, { scale: "tt" });
    const spica = Star.spica();
    assert.equal(spica.name, "Spica");
    const p = eph.starPosition(spica, t);
    assert.ok(Math.abs(p.longitude - radians(204.1)) < radians(0.2));
    const custom = new Star({ name: "x", ra: spica.ra, dec: spica.dec });
    assert.equal(custom.epochJd, 2448349.0625);
    const node = eph.lunarPoint("mean-node", t);
    assert.ok(Number.isNaN(node.distance));
    assert.throws(() => eph.lunarPoint("true-node", t, { frame: "icrf" }), /ecliptic of date/);
  });

  test("ayanamsas: built in, user defined and callables", () => {
    const eph = new Ephemeris(fullKernel());
    const t = Time.fromCalendar(Float64Array.of(1956, 2024), 3, 21, { scale: "tt" });
    const lahiri = eph.ayanamsa("lahiri", t);
    // Lahiri is 23°15′00.658″ from the true equinox on 1956-03-21 0h TT.
    const def = new PrecessingAyanamsa({ epochJd: 2435553.5, value: radians(23 + 15 / 60 + 0.658 / 3600), equinox: "true" });
    const mine = eph.ayanamsa(def, t);
    assert.ok(Math.abs(mine.trueEquinox[1] - lahiri.trueEquinox[1]) < 1e-15);
    // A callable gives the mean ayanamsa; the true one adds Δψ.
    const fn = eph.ayanamsa((x) => eph.ayanamsa("lahiri", x).mean, t);
    assert.ok(Math.abs(fn.trueEquinox[1] - lahiri.trueEquinox[1]) < 1e-15);
    const chitra = eph.ayanamsa("true-chitra", t);
    const star = eph.ayanamsa(new StarAyanamsa({ star: Star.spica(), longitude: Math.PI }), t);
    assert.deepEqual(star, chitra);
    const lin = eph.ayanamsa(new LinearAyanamsa({ zeroYear: 397, rate: radians(50.333333 / 3600) }), t);
    const quad = eph.ayanamsa(new QuadraticAyanamsa({ epochJd: 2451545, value: 0.4, rate: 1e-4 }), t);
    assert.equal(lin.mean.length, 2);
    assert.equal(quad.mean.length, 2);
    assert.throws(() => eph.ayanamsa("galactic", t), RangeError);
    assert.throws(() => eph.ayanamsa(42, t), TypeError);
    assert.throws(() => new PrecessingAyanamsa({ epochJd: 0, value: 0, equinox: "apparent" }), RangeError);
  });

  test("sidereal positions", () => {
    const eph = new Ephemeris(fullKernel());
    const t = eph.timeScales.utc(2024, 3, 20, 3, 6);
    const p = eph.position("moon", t);
    const s = eph.siderealPosition("moon", t, { ayanamsa: "lahiri" });
    const ay = eph.ayanamsa("lahiri", t).trueEquinox;
    assert.ok(Math.abs(s.longitude - (p.longitude - ay)) < 1e-15);
    assert.ok(Math.abs(s.longitudeSpeed - p.longitudeSpeed) < 1e-5);
    assert.equal(s.latitude, p.latitude);
    const arr = eph.siderealPosition("moon", eph.timeScales.utc(2024, 3, Float64Array.of(20, 21)), { ayanamsa: "lahiri" });
    assert.equal(arr.longitude.length, 2);
  });

  test("houses", () => {
    const eph = new Ephemeris(fullKernel());
    const t = eph.timeScales.utc(2024, 3, 20, 3, 6);
    const h = eph.houses(t, { latitude: radians(28.61), longitude: radians(77.21), system: "placidus" });
    assert.equal(h.cusps.length, 12);
    assert.ok(Math.abs(h.cusps[0] - h.ascendant) < 1e-12);
    const many = eph.houses(t, { latitude: Float64Array.of(0.1, 0.5), longitude: 0, system: "koch" });
    assert.equal(many.cusps.length, 24);
    const one = eph.houses(t, { latitude: 0.5, longitude: 0, system: "koch" });
    assert.deepEqual(Array.from(many.cusps.subarray(12)), Array.from(one.cusps));
    assert.throws(() => eph.houses(t, { latitude: radians(80), longitude: 0, system: "placidus" }), HouseError);
    assert.throws(() => eph.houses(t, { latitude: 0, longitude: 0, system: "topocentric" }), RangeError);
    const free = houses(h.armc, radians(28.61), radians(23.44), { system: "equal" });
    assert.ok(Math.abs(free.cusps[9] - (free.ascendant + 1.5 * Math.PI) % (2 * Math.PI)) < 1e-12);
  });

  test("horizontal and rise/set", () => {
    const eph = new Ephemeris(fullKernel());
    const ts = eph.timeScales;
    const t = ts.utc(Float64Array.of(2024, 2024), 1, 1, Float64Array.of(0, 12));
    const h = eph.horizontal("sun", t, { latitude: Float64Array.of(radians(10), radians(50)), longitude: 0 });
    assert.equal(h.altitude.length, 2);
    const r = eph.riseTransitSet("sun", ts.utc(2024, 6, 21), { latitude: radians(51.48), longitude: 0, refraction: new Refraction({ pressureHpa: 1000 }) });
    assert.ok(r.rise instanceof Time && r.rise.scale === "utc");
    assert.equal(r.alwaysAbove, false);
    assert.throws(() => eph.riseTransitSet("sun", t, { latitude: 0, longitude: 0 }), /single Time/);
    assert.throws(() => eph.riseTransitSet("sun", ts.utc(2024, 6, 21), { latitude: 0, longitude: 0, limb: "edge" }), RangeError);
    const eot = eph.equationOfTime(ts.utc(Float64Array.of(2024, 2024), Float64Array.of(2, 11), Float64Array.of(11, 3)));
    assert.ok(eot[0] < 0 && eot[1] > 0);
  });
});
