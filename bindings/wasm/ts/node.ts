// The Node entry point: loads the WebAssembly module from the package when
// imported, so `init()` is not needed (but harmless).

import { readFileSync } from "node:fs";

import { initFromBytes } from "./core.js";

initFromBytes(readFileSync(new URL("./core/ephetron_wasm_bg.wasm", import.meta.url)));

export * from "./index.js";
