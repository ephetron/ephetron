// The shared house regression fixture (fixtures/regression/houses.csv,
// written by tools/build_house_fixtures.py), with the same tolerance as
// crates/core/tests/houses_fixture.rs and bindings/python/tests/test_houses.py.

import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { join } from "node:path";
import { test } from "node:test";

import { HouseError, houses } from "ephetron";

import { ROOT } from "./helpers.mjs";

const TOL = 1e-12;

function diff(a, b) {
  const d = (((a - b) % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI);
  return Math.min(d, 2 * Math.PI - d);
}

test("houses match the regression fixture", () => {
  const text = readFileSync(join(ROOT, "fixtures", "regression", "houses.csv"), "utf8");
  const lines = text.split("\n").filter((l) => l && !l.startsWith("#"));
  const rows = lines.slice(1).map((l) => l.split(","));
  assert.equal(rows.length, 672);
  for (const f of rows) {
    const [system, armc, lat, eps, status] = [f[0], Number(f[1]), Number(f[2]), Number(f[3]), f[4]];
    if (status === "polar") {
      assert.throws(() => houses(armc, lat, eps, { system }), HouseError, f.join(","));
      continue;
    }
    assert.equal(status, "ok");
    const h = houses(armc, lat, eps, { system });
    const ours = [...h.cusps, h.ascendant, h.midheaven, h.vertex];
    ours.forEach((a, k) => {
      const b = Number(f[5 + k]);
      assert.ok(diff(a, b) <= TOL, `${f.slice(0, 4).join(",")}: value ${k}: ${a} vs ${b}`);
    });
  }
});
