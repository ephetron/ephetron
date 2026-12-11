// Builds the npm package into dist/:
//
//   1. the Rust bindings (src/) for wasm32-unknown-unknown, profile "wasm";
//   2. wasm-bindgen's JavaScript glue and the .wasm file into dist/core/;
//   3. the TypeScript API (ts/) into dist/.
//
// Needs the Rust target (rustup target add wasm32-unknown-unknown), the
// wasm-bindgen CLI at the version in Cargo.lock
// (cargo install wasm-bindgen-cli --version <v> --locked) and npm ci.

import { execFileSync } from "node:child_process";
import { copyFileSync, mkdirSync, readFileSync, rmSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const pkg = dirname(dirname(fileURLToPath(import.meta.url)));
const root = join(pkg, "..", "..");
const run = (cmd, args, cwd = pkg) =>
  execFileSync(cmd, args, { cwd, stdio: ["ignore", "inherit", "inherit"] });

const lock = readFileSync(join(root, "Cargo.lock"), "utf8");
const wanted = /name = "wasm-bindgen"\nversion = "([^"]+)"/.exec(lock)?.[1];
let installed;
try {
  installed = execFileSync("wasm-bindgen", ["--version"], { encoding: "utf8" }).trim().split(" ")[1];
} catch {
  throw new Error(`wasm-bindgen CLI not found; cargo install wasm-bindgen-cli --version ${wanted} --locked`);
}
if (installed !== wanted) {
  throw new Error(`wasm-bindgen CLI is ${installed}, Cargo.lock has ${wanted}`);
}

run(
  "cargo",
  ["build", "--locked", "-p", "ephetron-wasm", "--target", "wasm32-unknown-unknown", "--profile", "wasm"],
  root,
);

const dist = join(pkg, "dist");
rmSync(dist, { recursive: true, force: true });
const wasm = join(root, "target", "wasm32-unknown-unknown", "wasm", "ephetron_wasm.wasm");
run("wasm-bindgen", ["--target", "web", "--out-dir", join(dist, "core"), wasm]);

// The TypeScript sources import the glue's declarations from ts/core/.
mkdirSync(join(pkg, "ts", "core"), { recursive: true });
copyFileSync(join(dist, "core", "ephetron_wasm.d.ts"), join(pkg, "ts", "core", "ephetron_wasm.d.ts"));

run(process.execPath, [join(pkg, "node_modules", "typescript", "bin", "tsc"), "-p", "tsconfig.json"]);
console.log("built", dist);
