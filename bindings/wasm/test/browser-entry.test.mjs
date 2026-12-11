// The browser entry point (dist/index.js, the package's "default" export):
// nothing is loaded until init(). This file must not import the Node entry
// point ("ephetron" in Node, or helpers.mjs), which loads the module.

import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { test } from "node:test";

import { Time, TimeScales, init, version } from "../dist/index.js";

test("calls before init() say what to do", () => {
  assert.throws(() => new TimeScales(), /call `await init\(\)` first/);
  assert.throws(() => new Time(2451545, { scale: "tt" }), /call `await init\(\)` first/);
});

test("init() accepts the module's bytes, once", async () => {
  const wasm = readFileSync(new URL("../dist/core/ephetron_wasm_bg.wasm", import.meta.url));
  await init(wasm);
  await init(); // later calls do nothing (no fetch)
  assert.match(version(), /^\d+\.\d+\.\d+/);
  assert.equal(new Time(2451545, { scale: "tt" }).jd2, 0.5);
});
