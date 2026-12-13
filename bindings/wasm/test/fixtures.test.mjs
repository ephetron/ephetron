// The shared JPL Horizons fixtures (fixtures/horizons/), with the same
// checks and tolerances as the Python tests:
//   bindings/python/tests/test_horizons_fixtures.py   (time scales)
//   bindings/python/tests/test_positions_horizons.py  (positions)
//   bindings/python/tests/test_riseset.py             (rise, set, transit)
// The kernel tests run with DE440s and with the recommended web subset.

import assert from "node:assert/strict";
import { describe, test } from "node:test";

import {
  Corrections,
  Ephemeris,
  Refraction,
  STANDARD_REFRACTION,
  Time,
  TimeScales,
  refraction,
  tdbMinusTt,
} from "ephetron";

import { KERNELS, degrees, load, mod, needsKernel, radians } from "./helpers.mjs";

// ---- Time scales (test_horizons_fixtures.py) ----

const SECONDS_OF_TIME_PER_RADIAN = (12 * 3600) / Math.PI;
const EARTH_EQUATORIAL_RADIUS_KM = 6378.137;
const UT1_SAMPLING_BOUND_S = 0.85e-3;
const LAST_ROUNDING_S = 0.5e-4;
const TDB_ROUNDING_S = 0.5e-6;
const HORIZONS_LAST_OFFSET_S = 3.31e-3;
const TDB_TRUNCATION_BOUND_S = 9.9e-6;
const TDB_MINUS_TT_MAX_S = 1.7e-3;

function siteLongitude(data) {
  return radians(Number(data.query.SITE_COORD.replaceAll("'", "").split(",")[0]));
}

describe("time scales against Horizons", () => {
  for (const name of ["time_equator_lon0_modern.json", "time_equator_lon90_modern.json"]) {
    test(`apparent sidereal time: ${name}`, () => {
      const data = load(name);
      const ts = new TimeScales();
      const elong = siteLongitude(data);
      for (const row of data.rows) {
        const t = new Time(row.jd_ut, { scale: "utc" });
        const last = mod(ts.gast(t) + elong, 2 * Math.PI) * SECONDS_OF_TIME_PER_RADIAN;
        const diff = mod(last - row.last_seconds_of_time + 43200, 86400) - 43200;
        assert.ok(
          Math.abs(diff - HORIZONS_LAST_OFFSET_S) <= UT1_SAMPLING_BOUND_S + LAST_ROUNDING_S,
          `${row.date_ut}: ${diff}`,
        );
      }
    });

    test(`TDB - UTC: ${name}`, () => {
      const data = load(name);
      const ts = new TimeScales();
      const elong = siteLongitude(data);
      for (const row of data.rows) {
        const t = new Time(row.jd_ut, { scale: "utc" });
        const tt = ts.convert(t, "tt");
        const ut1 = ts.convert(t, "ut1");
        const ttMinusUtc = (tt.jd1 - t.jd1 + (tt.jd2 - t.jd2)) * 86400;
        const ours =
          ttMinusUtc +
          tdbMinusTt(tt.jd1, tt.jd2, { ut: ut1.jd2, elong, u: EARTH_EQUATORIAL_RADIUS_KM, v: 0 });
        const tol = TDB_TRUNCATION_BOUND_S + TDB_ROUNDING_S;
        assert.ok(Math.abs(ours - row.tdb_minus_ut_s) <= tol, `${row.date_ut}: ${ours}`);
      }
    });
  }

  test("historical ΔT within the spread of reconstructions", () => {
    // From 1955 ours is measured (USNO); Horizons still uses a
    // reconstruction there, 0.078 s below the measured value at 1960.0.
    const data = load("time_equator_lon0_historical.json");
    const ours = new TimeScales();
    const other = new TimeScales({ deltaT: "espenak-meeus-2006" });
    for (const row of data.rows) {
      const t = new Time(row.jd_ut, { scale: "ut1" });
      const d = ours.deltaT(t);
      const dt = d.seconds;
      if (d.regime === "observed") {
        assert.ok(row.date_ut.startsWith("1960"), row.date_ut);
        assert.ok(Math.abs(dt - row.tdb_minus_ut_s - 0.078) <= 0.002, `${row.date_ut}: ${dt}`);
        continue;
      }
      const spread = Math.abs(dt - other.deltaT(t).seconds);
      const tol = spread + TDB_MINUS_TT_MAX_S + TDB_ROUNDING_S;
      assert.ok(Math.abs(dt - row.tdb_minus_ut_s) <= tol, `${row.date_ut}: ${dt}`);
    }
  });
});

// ---- Positions (test_positions_horizons.py) ----

const MAS = degrees(1) * 3.6e6;
const AU_KM = 149597870.7;
const PLANET_TOL_MAS = 0.01;
const MOON_TOL_MAS = 6.0;
const DISTANCE_TOL_KM = 1e-3;
const RANGE_RATE_TOL = 1e-6;
const MOON_RANGE_RATE_TOL = 1e-5;
const C_KM_S = 299792.458;
const HORIZONS_EQUINOX_OFFSET_MAS = 53.0;
const EQUINOX_SPREAD_MAS = 4.0;
const APPARENT_DEC_TOL_MAS = 1.5;
const [EOP_START_JD, EOP_END_JD] = [2437684.5, 2461100.5];

const tolerance = (body) => (body === "moon" ? MOON_TOL_MAS : PLANET_TOL_MAS);
const tolRate = (body) => (body === "moon" ? MOON_RANGE_RATE_TOL : RANGE_RATE_TOL);
const unitVector = (lon, lat) => [Math.cos(lon) * Math.cos(lat), Math.sin(lon) * Math.cos(lat), Math.sin(lat)];
const norm = (v) => Math.hypot(...v);
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const sub = (a, b) => a.map((x, i) => x - b[i]);

// ---- Rise and set (test_riseset.py) ----

const AS = radians(1 / 3600);
const RADII_KM = { sun: 695700.0, moon: 1737.4, venus: 6051.8 };
const ALTITUDE_TOL_AS = 0.5;
const AZIMUTH_TOL_AS = 1.0;
const TIMING_TOL_S = 0.2;
const site = (c) => [radians(c.latitude_deg), radians(c.longitude_deg)];

for (const [label, kernel] of KERNELS) {
  describe(`positions against Horizons (${label})`, { skip: needsKernel }, () => {
    const eph = () => new Ephemeris(kernel());

    test("light-time and aberration vectors (Horizons LT+S)", () => {
      const e = eph();
      const ltS = new Corrections({ lightTime: true, deflection: false, aberration: true });
      for (const [body, data] of Object.entries(load("positions/vectors_lt_s.json").bodies)) {
        for (const row of data.rows) {
          const p = e.position(body, new Time(row.jd_tdb, { scale: "tdb" }), { frame: "icrf", corrections: ltS });
          const ours = unitVector(p.longitude, p.latitude);
          const theirs = row.position_au;
          const angle = norm(cross(ours, theirs.map((x) => x / norm(theirs)))) * MAS;
          assert.ok(angle <= tolerance(body), `${body} ${row.jd_tdb}: ${angle}`);
          const dist = Math.abs(p.distance - norm(theirs)) * AU_KM;
          assert.ok(dist <= DISTANCE_TOL_KM, `${body} ${row.jd_tdb}: ${dist}`);
        }
      }
    });

    // test_centers_horizons.py: angle (mas) and distance (km) tolerances.
    test("heliocentric, barycentric and topocentric (centers.json)", () => {
      const e = eph();
      const data = load("positions/centers.json");
      const ltS = new Corrections({ lightTime: true, deflection: false, aberration: true });
      const corrections = { NONE: "geometric", "LT+S": ltS };
      const check = (p, row, [tolAngle, tolKm], what) => {
        const theirs = row.position_au;
        const angle = norm(cross(unitVector(p.longitude, p.latitude), theirs.map((x) => x / norm(theirs)))) * MAS;
        assert.ok(angle <= tolAngle, `${what} ${row.jd_tdb}: ${angle}`);
        const dist = Math.abs(p.distance - norm(theirs)) * AU_KM;
        assert.ok(dist <= tolKm, `${what} ${row.jd_tdb}: ${dist}`);
      };
      for (const center of ["heliocentric", "barycentric"]) {
        for (const [corr, c] of Object.entries(corrections)) {
          for (const [body, rows] of Object.entries(data[center][corr])) {
            for (const row of rows) {
              const p = e.position(body, new Time(row.jd_tdb, { scale: "tdb" }), { frame: "icrf", corrections: c, center });
              check(p, row, body === "moon" ? [0.02, 0.02] : [0.01, 1e-3], `${center} ${corr} ${body}`);
            }
          }
        }
      }
      for (const [name, site] of Object.entries(data.topocentric)) {
        const place = {
          latitude: radians(site.latitude_deg),
          longitude: radians(site.east_longitude_deg),
          height: site.height_km * 1000,
        };
        for (const [body, rows] of Object.entries(site.bodies)) {
          for (const row of rows) {
            const t = new Time(row.jd_tdb, { scale: "tdb" });
            const p = e.position(body, t, { frame: "icrf", corrections: ltS, center: "topocentric", ...place });
            check(p, row, body === "moon" ? [6.0, 0.015] : [0.02, 0.015], `${name} ${body}`);
          }
        }
      }
    });

    test("astrometric ICRF", () => {
      const e = eph();
      for (const [body, data] of Object.entries(load("positions/observer.json").bodies)) {
        for (const row of data.rows) {
          const p = e.position(body, new Time(row.jd_tt, { scale: "tt" }), { frame: "icrf", corrections: "astrometric" });
          const dra = (mod(degrees(p.longitude) - row.ra_icrf_deg + 180, 360) - 180) * 3.6e6 * Math.cos(p.latitude);
          const ddec = (degrees(p.latitude) - row.dec_icrf_deg) * 3.6e6;
          assert.ok(Math.max(Math.abs(dra), Math.abs(ddec)) <= tolerance(body), `${body} ${row.date_tt}: ${dra} ${ddec}`);
        }
      }
    });

    test("apparent distance and range rate", () => {
      const e = eph();
      const ts = e.timeScales;
      for (const [body, data] of Object.entries(load("positions/observer.json").bodies)) {
        const naif = Number(data.command);
        for (const row of data.rows) {
          const t = new Time(row.jd_tt, { scale: "tt" });
          const p = e.position(body, t, { frame: "icrf", corrections: "astrometric" });
          assert.ok(Math.abs(p.distance - row.delta_au) * AU_KM <= DISTANCE_TOL_KM);
          const tdb = ts.convert(t, "tdb");
          const et = (tdb.jd1 - 2451545.0 + tdb.jd2) * 86400;
          const tau = (p.distance * AU_KM) / C_KM_S;
          const [tp, tv] = e.barycentricState(naif, et - tau);
          const [ep, ev] = e.barycentricState(399, et);
          const d = sub(tp, ep);
          const u = d.map((x) => x / norm(d));
          const relative = dot(u, sub(tv, ev));
          assert.ok(Math.abs(relative - row.deldot_km_s) <= tolRate(body), `${body} ${row.date_tt}`);
          const rate = (p.distanceSpeed * AU_KM) / 86400;
          const derivative = relative - (dot(u, tv) * rate) / C_KM_S;
          assert.ok(Math.abs(rate - derivative) <= 1e-6, `${body} ${row.date_tt}`);
        }
      }
    });

    test("apparent of date where conventions compare", () => {
      const e = eph();
      let rows = 0;
      for (const [body, data] of Object.entries(load("positions/observer.json").bodies)) {
        for (const row of data.rows) {
          if (!(EOP_START_JD <= row.jd_tt && row.jd_tt <= EOP_END_JD)) continue;
          rows += 1;
          const p = e.position(body, new Time(row.jd_tt, { scale: "tt" }), { frame: "true-equator-of-date" });
          const dra = (mod(degrees(p.longitude) - row.ra_apparent_deg + 180, 360) - 180) * 3.6e6;
          const ddec = (degrees(p.latitude) - row.dec_apparent_deg) * 3.6e6;
          assert.ok(Math.abs(ddec) <= APPARENT_DEC_TOL_MAS, `${body} ${row.date_tt}: ${ddec}`);
          assert.ok(Math.abs(dra - HORIZONS_EQUINOX_OFFSET_MAS) <= EQUINOX_SPREAD_MAS, `${body} ${row.date_tt}: ${dra}`);
        }
      }
      assert.ok(rows >= 40);
    });
  });

  describe(`rise, set and transit against Horizons (${label})`, { skip: needsKernel }, () => {
    const eph = () => new Ephemeris(kernel());

    test("topocentric coordinates", () => {
      const e = eph();
      for (const c of load("riseset/events.json").cases) {
        const [latitude, longitude] = site(c);
        for (const row of c.rows) {
          const h = e.horizontal(c.body, new Time(row.jd_utc, { scale: "utc" }), { latitude, longitude });
          const dalt = (degrees(h.altitude) - row.elevation_deg) * 3600;
          const daz = (mod(degrees(h.azimuth) - row.azimuth_deg + 180, 360) - 180) * 3600;
          assert.ok(Math.abs(dalt) <= ALTITUDE_TOL_AS, `${c.site} ${c.body} ${row.kind}: ${dalt}`);
          assert.ok(Math.abs(daz * Math.cos(h.altitude)) <= AZIMUTH_TOL_AS, `${c.site} ${row.kind}`);
        }
      }
    });

    test("event times", () => {
      const e = eph();
      const goal0 = -refraction(0.0);
      let checked = 0;
      for (const c of load("riseset/events.json").cases) {
        const [latitude, longitude] = site(c);
        for (const row of c.rows) {
          const kind = row.kind;
          if (kind.startsWith("sample")) continue;
          const h = e.horizontal(c.body, new Time(row.jd_utc, { scale: "utc" }), { latitude, longitude });
          const h1 = e.horizontal(c.body, new Time(row.jd_utc + 1 / 86400, { scale: "utc" }), { latitude, longitude });
          let dt;
          if (kind === "rise" || kind === "set") {
            const sd = Math.asin(RADII_KM[c.body] / (h.distance * AU_KM));
            const residual = radians(row.elevation_deg) - (goal0 - sd);
            dt = residual / (h1.altitude - h.altitude);
          } else {
            const az = row.azimuth_deg;
            const a = mod(az + 180, 360) - 180;
            const b = mod(az, 360) - 180;
            const residual = Math.abs(a) <= Math.abs(b) ? a : b;
            const rate = mod(degrees(h1.azimuth - h.azimuth) + 180, 360) - 180;
            dt = residual / rate;
          }
          assert.ok(Math.abs(dt) <= TIMING_TOL_S, `${c.site} ${c.date} ${c.body} ${kind}: ${dt}`);
          checked += 1;
        }
      }
      assert.ok(checked > 100);
    });

    test("fixture events are reproduced", () => {
      const e = eph();
      const ts = e.timeScales;
      for (const c of load("riseset/events.json").cases) {
        const [latitude, longitude] = site(c);
        const [y, m, d] = c.date.split("-").map(Number);
        const r = e.riseTransitSet(c.body, ts.utc(y, m, d), { latitude, longitude });
        for (const row of c.rows) {
          if (row.kind.startsWith("sample")) continue;
          const key = row.kind === "lower_transit" ? "lowerTransit" : row.kind;
          const t = r[key];
          assert.ok(t !== null, `${c.site} ${c.date} ${row.kind}`);
          assert.ok(Math.abs(t.jd1 - row.jd_utc + t.jd2) * 86400 <= 1e-3);
        }
      }
    });

    test("event definition is met", () => {
      const e = eph();
      const ts = e.timeScales;
      const [latitude, longitude] = [radians(40.0), radians(-74.0)];
      for (const [limb, sign] of [["upper", 1], ["center", 0], ["lower", -1]]) {
        for (const model of [STANDARD_REFRACTION, new Refraction({ pressureHpa: 980.0, temperatureC: 25.0 }), null]) {
          const r = e.riseTransitSet("moon", ts.utc(2024, 9, 1), {
            latitude,
            longitude,
            limb,
            refraction: model,
            horizon: radians(-0.5),
          });
          for (const t of [r.rise, r.set]) {
            assert.ok(t !== null);
            const h = e.horizontal("moon", t, { latitude, longitude });
            const sd = Math.asin(RADII_KM.moon / (h.distance * AU_KM));
            const ref = model === null ? 0 : refraction(radians(-0.5), model);
            const goal = radians(-0.5) - ref - sign * sd;
            assert.ok(Math.abs(h.altitude - goal) <= 0.01 * AS, `${limb} ${JSON.stringify(model)}`);
          }
        }
      }
    });

    test("polar day and night", () => {
      const e = eph();
      const ts = e.timeScales;
      const latitude = radians(78.2);
      const summer = e.riseTransitSet("sun", ts.utc(2024, 6, 21), { latitude, longitude: 0.27 });
      assert.ok(summer.rise === null && summer.set === null);
      assert.ok(summer.alwaysAbove && !summer.alwaysBelow);
      assert.ok(summer.transit !== null && summer.lowerTransit !== null);
      const winter = e.riseTransitSet("sun", ts.utc(2024, 12, 21), { latitude, longitude: 0.27 });
      assert.ok(winter.alwaysBelow && !winter.alwaysAbove);
    });

    test("equation of time: Meeus example 28.a", () => {
      const e = eph();
      const seconds = (e.equationOfTime(new Time(2448908.5, { scale: "tt" })) * 43200) / Math.PI;
      assert.ok(Math.abs(seconds - (13 * 60 + 42.6)) <= 0.5);
    });

    test("equation of time matches solar transit", () => {
      const e = eph();
      const ts = e.timeScales;
      for (const [y, m, d] of [[2024, 2, 11], [2024, 5, 14], [2024, 11, 3]]) {
        const r = e.riseTransitSet("sun", ts.utc(y, m, d), { latitude: 0.8985, longitude: 0.0 });
        assert.ok(r.transit !== null);
        const ut1 = ts.convert(r.transit, "ut1");
        const eot = (e.equationOfTime(r.transit) * 43200) / Math.PI;
        assert.ok(Math.abs((ut1.jd2 - 0.5) * 86400 + eot) <= 0.05);
      }
    });
  });
}

describe("fixtures record their query", () => {
  test("time fixtures", () => {
    for (const name of ["time_equator_lon0_modern.json", "time_equator_lon90_modern.json", "time_equator_lon0_historical.json"]) {
      const data = load(name);
      assert.ok(data.api.startsWith("https://ssd.jpl.nasa.gov/"));
      for (const k of ["QUANTITIES", "TLIST", "SITE_COORD", "TIME_TYPE"]) assert.ok(k in data.query);
      assert.ok(data.retrieved_utc);
      assert.equal(data.rows.length, data.query.TLIST.split(/\s+/).length);
    }
  });

  test("position fixtures", () => {
    for (const name of ["positions/vectors_lt_s.json", "positions/observer.json"]) {
      const data = load(name);
      assert.ok(data.api.startsWith("https://ssd.jpl.nasa.gov/"));
      for (const k of ["TLIST", "CENTER", "TIME_TYPE", "EPHEM_TYPE"]) assert.ok(k in data.query);
      const n = data.query.TLIST.split(/\s+/).length;
      assert.equal(Object.keys(data.bodies).length, 10);
      for (const b of Object.values(data.bodies)) assert.equal(b.rows.length, n);
    }
  });
});

test("refraction formula", () => {
  const h = [0.0, 5.0, 30.0].map(radians);
  const out = refraction(Float64Array.from(h));
  h.forEach((x, i) => {
    const hd = degrees(x);
    const bennett = radians(1 / Math.tan(radians(hd + 7.31 / (hd + 4.4))) / 60);
    assert.ok(Math.abs(out[i] - bennett) <= 1e-12 * Math.abs(bennett));
  });
  const scaled = refraction(0.0, new Refraction({ pressureHpa: 505.0, temperatureC: 10.0 }));
  assert.ok(Math.abs(scaled - refraction(0.0) / 2) <= 1e-15);
  assert.throws(() => refraction(radians(-3.0)), (e) => e instanceof RangeError && /-2/.test(e.message));
});
