// Loading the WebAssembly module.

import initWasm, { initSync } from "./core/ephetron_wasm.js";
import * as wasm from "./core/ephetron_wasm.js";

let ready = false;

/**
 * Where to load the WebAssembly module from: a URL or path string, a `URL`,
 * a `Request`, a `Response` (or a promise of one), the module's bytes, or a
 * compiled `WebAssembly.Module`.
 */
export type InitInput =
  | string
  | URL
  | Request
  | Response
  | Promise<Response>
  | BufferSource
  | WebAssembly.Module;

/**
 * Loads the WebAssembly module. Call it once, before anything else, and
 * await it; later calls do nothing.
 *
 * In Node the module is loaded when the package is imported, so this is
 * not needed there (but harmless). In browsers and bundlers, with no
 * argument it fetches `ephetron_wasm_bg.wasm` from next to the package's
 * JavaScript (bundlers such as Vite and webpack handle this); pass
 * `source` to load it from elsewhere.
 */
export async function init(source?: InitInput): Promise<void> {
  if (ready) return;
  await initWasm(source === undefined ? undefined : { module_or_path: source });
  ready = true;
}

/** Loads the module synchronously from its bytes (the Node entry point). */
export function initFromBytes(bytes: BufferSource): void {
  if (ready) return;
  initSync({ module: bytes });
  ready = true;
}

/** The low-level bindings, once loaded. */
export function core(): typeof wasm {
  if (!ready) {
    throw new Error("ephetron: the WebAssembly module is not loaded; call `await init()` first");
  }
  return wasm;
}
