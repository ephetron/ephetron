// The shared measured-ΔT fixture (fixtures/delta_t/measured.csv, written by
// tools/build_delta_t.py), with the same tolerances as
// crates/core/tests/delta_t_fixture.rs and bindings/python/tests/test_ut1.py:
// IERS EOP 20 C04 every 30 days from 1962 (2 ms), USNO 1955.0–1961.5 (0.02 s).

import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { Time, TimeScales } from "ephetron";

import { ROOT } from "./helpers.mjs";

test("built-in ΔT matches the measured values", () => {
  const text = readFileSync(join(ROOT, "fixtures", "delta_t", "measured.csv"), "utf8");
  const lines = text.split("\n").filter((l) => l && !l.startsWith("#"));
  assert.equal(lines[0], "source,date,mjd_tt,delta_t,tolerance");
  const rows = lines.slice(1).map((l) => l.split(","));
  assert.equal(rows.filter((f) => f[0] === "usno").length, 14);
  const ts = new TimeScales();
  for (const f of rows) {
    const [mjdTt, measured, tol] = [Number(f[2]), Number(f[3]), Number(f[4])];
    const dt = ts.deltaT(new Time(2400000.5, mjdTt, { scale: "tt" }));
    assert.ok(Math.abs(dt.seconds - measured) <= tol, `${f.join(",")}: ${dt.seconds}`);
    assert.ok(["observed", "predicted"].includes(dt.regime), `${f.join(",")}: ${dt.regime}`);
  }
});
