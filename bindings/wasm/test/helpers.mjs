// Shared by the tests: kernels, fixtures and small numeric helpers.

import { existsSync, readFileSync } from "node:fs";
import { homedir } from "node:os";
import { join } from "node:path";
import { fileURLToPath } from "node:url";

import { Time, subsetKernel } from "ephetron";

export const ROOT = fileURLToPath(new URL("../../../", import.meta.url));
export const FIXTURES = join(ROOT, "fixtures", "horizons");

export function load(relative) {
  return JSON.parse(readFileSync(join(FIXTURES, relative), "utf8"));
}

/** The directory the Python package downloads kernels to (ephetron.kernels.cache_dir). */
function cacheDir() {
  const override = process.env.EPHETRON_DATA_DIR;
  if (override) return override.startsWith("~") ? join(homedir(), override.slice(1)) : override;
  if (process.platform === "win32") {
    return join(process.env.LOCALAPPDATA ?? join(homedir(), "AppData", "Local"), "ephetron", "Cache");
  }
  if (process.platform === "darwin") return join(homedir(), "Library", "Caches", "ephetron");
  return join(process.env.XDG_CACHE_HOME ?? join(homedir(), ".cache"), "ephetron");
}

/**
 * Path of DE440s: EPHETRON_DE440S, or de440s.bsp in the cache directory.
 * Undefined if absent, unless EPHETRON_REQUIRE_KERNELS=1 (set in CI).
 */
export const DE440S = (() => {
  const path = process.env.EPHETRON_DE440S ?? join(cacheDir(), "de440s.bsp");
  if (existsSync(path)) return path;
  if (process.env.EPHETRON_REQUIRE_KERNELS === "1") {
    throw new Error(`EPHETRON_REQUIRE_KERNELS=1 but ${path} was not found`);
  }
  return undefined;
})();

/** Skip option for tests that need DE440s. */
export const needsKernel = DE440S === undefined ? "DE440s not found (see test/helpers.mjs)" : false;

const BODIES = ["sun", "moon", "mercury", "venus", "mars", "jupiter", "saturn", "uranus", "neptune", "pluto"];

let full;
let subset;

/** DE440s bytes. */
export function fullKernel() {
  full ??= readFileSync(DE440S);
  return full;
}

/**
 * The recommended web kernel: DE440s for 1899-2101 with the Sun, Moon and
 * planets. EPHETRON_SUBSET_KERNEL names one made by the ephetron-kernel
 * tool (CI does this); otherwise it is made here.
 */
export function subsetKernelBytes() {
  if (subset) return subset;
  const path = process.env.EPHETRON_SUBSET_KERNEL;
  if (path) {
    subset = readFileSync(path);
  } else {
    subset = subsetKernel(fullKernel(), {
      bodies: BODIES,
      start: Time.fromCalendar(1899, 1, 1, { scale: "tdb" }),
      end: Time.fromCalendar(2101, 1, 1, { scale: "tdb" }),
    });
  }
  return subset;
}

/** Both kernels the fixture tests run with. */
export const KERNELS = [
  ["DE440s", fullKernel],
  ["DE440s 1899-2101 subset", subsetKernelBytes],
];

/** Python's % (the result has the sign of the divisor). */
export function mod(a, b) {
  return ((a % b) + b) % b;
}

export const radians = (deg) => (deg * Math.PI) / 180;
export const degrees = (rad) => (rad * 180) / Math.PI;
