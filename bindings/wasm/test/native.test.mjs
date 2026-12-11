// WebAssembly against the native core: the same grid of inputs through the
// npm package and through the Rust crate compiled for this machine
// (examples/native_reference.rs), compared within the cross-platform
// tolerance (docs/accuracy.md).

import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { mkdirSync, readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import {
  Corrections,
  Ephemeris,
  Star,
  Time,
  TimeScales,
  calendarFromJd,
  nutation,
  tdbMinusTt,
} from "ephetron";

import { DE440S, ROOT, fullKernel, needsKernel } from "./helpers.mjs";

/**
 * Largest differences allowed between WebAssembly and native results (the
 * cross-platform tolerance of docs/accuracy.md). Targets use different
 * implementations of sin, cos, atan2 and friends, which may differ in the
 * last bit; measured differences are a few units in the last place of the
 * largest values (Pluto's 50 au distance: 7e-15 au).
 */
export const TOLERANCE = {
  /** Angles, radians (1e-13 rad = 0.02 µas; measured: 5e-15). */
  angle: 1e-13,
  /** Distances, au (1e-13 au = 1.5 cm; measured: 7e-15). */
  distance: 1e-13,
  /**
   * Speeds, radians or au per day. They are differences of positions over
   * ±1 minute, so the positions' rounding is multiplied by 720 (measured:
   * 1e-11, Pluto's range rate).
   */
  rate: 1e-10,
  /** Event times, days (1e-9 day = 86 µs, the rise/set search's final step; measured: 5e-15). */
  event: 1e-9,
  /** Time-scale conversions (days), ΔT and TDB − TT (seconds); measured: 0. */
  time: 1e-12,
};

const TAU = 2 * Math.PI;
const ANGLES = new Set([
  "longitude", "latitude", "azimuth", "altitude", "ascendant", "midheaven", "armc", "vertex", "cusps",
  "mean", "trueEquinox", "era", "gmst", "gast", "ee", "value", "dpsi", "deps",
]);

function kindOf(caseKind, field) {
  if (caseKind === "riseTransitSet") return field === "flags" ? "exact" : "event";
  if (caseKind === "convert" || caseKind === "calendar" || field === "deltaT" || caseKind === "tdbMinusTt") return "time";
  if (field.endsWith("Speed")) return "rate";
  if (field === "distance") return "distance";
  if (ANGLES.has(field)) return "angle";
  throw new Error(`no tolerance for ${caseKind}.${field}`);
}

function diff(kind, field, a, b) {
  if (a === null || b === null || Number.isNaN(a) || Number.isNaN(b)) {
    return (a === null || Number.isNaN(a)) === (b === null || Number.isNaN(b)) ? 0 : Infinity;
  }
  let d = Math.abs(a - b);
  if (kind === "angle" && field !== "latitude" && field !== "altitude") d = Math.min(d, Math.abs(TAU - d));
  return d;
}

function reference() {
  // Regenerated on every run, so it always matches the current core.
  const dir = join(ROOT, "bindings", "wasm", "test", ".reference");
  mkdirSync(dir, { recursive: true });
  const path = join(dir, "native.json");
  execFileSync(
    "cargo",
    ["run", "--quiet", "--release", "--locked", "-p", "ephetron-wasm", "--example", "native_reference", "--", DE440S, path],
    { cwd: ROOT, stdio: ["ignore", "inherit", "inherit"] },
  );
  return JSON.parse(readFileSync(path, "utf8"));
}

/** The JavaScript results for one case, by field. */
function compute(eph, c) {
  const t = () => new Time(Float64Array.from(c.jd1), Float64Array.from(c.jd2), { scale: c.kind === "sidereal" || c.kind === "convert" ? "utc" : "tt" });
  switch (c.kind) {
    case "position":
      return eph.position(c.body, t(), { frame: c.frame, corrections: c.corrections });
    case "positionFrom": {
      const place = c.center === "topocentric" ? { latitude: c.latitude, longitude: c.longitude, height: c.height } : {};
      return eph.position(c.body, t(), { frame: c.frame, center: c.center, ...place });
    }
    case "star":
      return eph.starPosition(Star.spica(), t(), { frame: c.frame });
    case "lunarPoint":
      return eph.lunarPoint(c.point, t(), { frame: c.frame });
    case "ayanamsa":
      return eph.ayanamsa(c.name, t());
    case "houses":
      return eph.houses(t(), { latitude: c.latitude, longitude: c.longitude, system: c.system });
    case "horizontal":
      return eph.horizontal(c.body, t(), { latitude: c.latitude, longitude: c.longitude, height: c.height });
    case "riseTransitSet": {
      const start = new Time(c.start[0], c.start[1], { scale: "utc" });
      const r = eph.riseTransitSet(c.body, start, { latitude: c.latitude, longitude: c.longitude, height: c.height });
      const ev = (x) => (x === null ? [NaN, NaN] : [x.jd1, x.jd2]);
      return {
        rise: ev(r.rise),
        transit: ev(r.transit),
        set: ev(r.set),
        lowerTransit: ev(r.lowerTransit),
        flags: [Number(r.alwaysAbove), Number(r.alwaysBelow)],
      };
    }
    case "equationOfTime":
      return { value: eph.equationOfTime(t()) };
    case "sidereal": {
      const ts = eph.timeScales;
      const u = t();
      return {
        era: ts.earthRotationAngle(u),
        gmst: ts.gmst(u),
        gast: ts.gast(u),
        ee: ts.equationOfEquinoxes(u),
        deltaT: ts.deltaT(u).seconds,
      };
    }
    case "convert": {
      const x = eph.timeScales.convert(t(), c.to);
      return { jd1: x.jd1, jd2: x.jd2 };
    }
    case "nutation": {
      const [dpsi, deps] = nutation(Float64Array.from(c.jd1), Float64Array.from(c.jd2), { model: c.model });
      return { dpsi, deps };
    }
    case "tdbMinusTt":
      return { value: tdbMinusTt(Float64Array.from(c.jd1), Float64Array.from(c.jd2), { ut: 0.3, elong: 1.2, u: 5000, v: 2000 }) };
    case "calendar": {
      const d = calendarFromJd(Float64Array.from(c.jd1), Float64Array.from(c.jd2));
      const seconds = Array.from(d.second, (s, i) => s + 60 * (d.minute[i] + 60 * d.hour[i]));
      return { dateAndSeconds: Array.from(d.year).flatMap((y, i) => [y, d.month[i], d.day[i], seconds[i]]) };
    }
    default:
      throw new Error(`unknown case ${c.kind}`);
  }
}

test("WebAssembly matches the native core", { skip: needsKernel }, () => {
  const ref = reference();
  const eph = new Ephemeris(fullKernel(), { timeScales: new TimeScales({ deltaTExtrapolation: true }) });
  const worst = {};
  let values = 0;
  let identical = 0;
  const failures = [];
  for (const c of ref.cases) {
    const ours = compute(eph, c);
    for (const [field, expected] of Object.entries(c.out)) {
      const got = Array.from(ours[field]);
      assert.equal(got.length, expected.length, `${c.kind}.${field}: length`);
      const kind = kindOf(c.kind, field);
      expected.forEach((b, i) => {
        const a = got[i];
        values += 1;
        if (a === b || (b === null && Number.isNaN(a))) identical += 1;
        const d = kind === "exact" ? (a === b ? 0 : Infinity) : diff(kind, field, a, b);
        const key = `${c.kind}.${field}`;
        if (!(d <= (worst[key]?.d ?? -1))) worst[key] = { d, kind };
        const tol = kind === "exact" ? 0 : TOLERANCE[kind];
        if (!(d <= tol)) failures.push(`${key}[${i}] (${JSON.stringify({ ...c, out: undefined, jd1: undefined, jd2: undefined })}): ${a} vs ${b}, |Δ| ${d}`);
      });
    }
  }
  console.log(`native comparison: ${values} values, ${identical} bit-identical (${((100 * identical) / values).toFixed(1)} %)`);
  for (const [key, { d, kind }] of Object.entries(worst).sort()) {
    console.log(`  ${key.padEnd(28)} max |Δ| ${d.toExponential(2).padStart(9)}  (${kind}, tolerance ${kind === "exact" ? 0 : TOLERANCE[kind]})`);
  }
  assert.deepEqual(failures.slice(0, 20), []);
  assert.ok(ref.cases.length > 200);
});

test("the version matches the native crate", { skip: needsKernel }, async () => {
  const { version } = await import("ephetron");
  const cargo = readFileSync(join(ROOT, "Cargo.toml"), "utf8");
  const v = /\[workspace\.package\][^[]*?version = "([^"]+)"/s.exec(cargo)?.[1];
  assert.equal(version(), v);
  assert.ok(Corrections.named("apparent").lightTime);
});
