// JPL SPK kernels, loaded from bytes, and kernel subsets.

import { core } from "./core.js";
import type { CoreSpk } from "./core/ephetron_wasm.js";
import { call } from "./errors.js";
import type { Time } from "./time.js";
import { TimeScales } from "./time.js";

/** One segment of an SPK kernel. */
export interface SpkSegment {
  readonly name: string;
  /** NAIF ID of the target body. */
  readonly target: number;
  /** NAIF ID of the center body. */
  readonly center: number;
  /** NAIF ID of the reference frame (1 = ICRF/J2000). */
  readonly frame: number;
  /** SPK data type number. */
  readonly dataType: number;
  /** Start of coverage, TDB seconds past J2000. */
  readonly startEt: number;
  /** End of coverage, TDB seconds past J2000. */
  readonly endEt: number;
  /** Whether this library can evaluate the segment. */
  readonly supported: boolean;
}

/** Kernel bytes: an `ArrayBuffer`, or a view of one such as a `Uint8Array` or a Node `Buffer`. */
export type KernelBytes = ArrayBuffer | ArrayBufferView;

function bytes(data: KernelBytes): Uint8Array {
  if (data instanceof Uint8Array) return data;
  if (ArrayBuffer.isView(data)) return new Uint8Array(data.buffer, data.byteOffset, data.byteLength);
  if (data instanceof ArrayBuffer) return new Uint8Array(data);
  throw new TypeError("kernel data must be an ArrayBuffer or a Uint8Array");
}

/**
 * An SPK kernel, copied into WebAssembly memory.
 *
 * The library does no network or file access: fetch or read the kernel's
 * bytes and pass them to {@link SpkKernel.fromBytes} (or straight to
 * {@link Ephemeris}).
 */
export class SpkKernel {
  /** @internal */
  readonly _core: CoreSpk;

  private constructor(c: CoreSpk) {
    this._core = c;
    Object.freeze(this);
  }

  /**
   * Parses a kernel's bytes.
   *
   * @throws {KernelError} if they are not a valid SPK kernel.
   */
  static fromBytes(data: KernelBytes): SpkKernel {
    const c = core();
    return new SpkKernel(call(() => c.CoreSpk.fromBytes(bytes(data))));
  }

  /** All segments, in file order. */
  segments(): SpkSegment[] {
    const names = this._core.segmentNames();
    const d = this._core.segmentData();
    return names.map((name, i) => {
      const [target, center, frame, dataType, startEt, endEt, supported] = d.subarray(7 * i, 7 * i + 7) as unknown as number[];
      return Object.freeze({ name, target, center, frame, dataType, startEt, endEt, supported: supported === 1 }) as SpkSegment;
    });
  }

  /**
   * Position (km) and velocity (km/s) of `target` relative to `center` at
   * `et`, TDB seconds past J2000, from the segment for exactly that pair.
   *
   * @throws {KernelError} if the kernel does not cover the request.
   */
  state(target: number, center: number, et: number): [number[], number[]] {
    const s = call(() => this._core.state(target, center, et));
    return [Array.from(s.subarray(0, 3)), Array.from(s.subarray(3, 6))];
  }

  /**
   * The bytes of a new kernel with only `targets` (NAIF IDs; all bodies if
   * omitted) and the segments chaining them to the barycentre, over
   * `startEt` to `endEt` (TDB seconds past J2000). Chebyshev records are
   * copied unchanged, so results from the subset equal this kernel's
   * wherever the subset has data. See also {@link subsetKernel}.
   *
   * @throws {KernelError} if a body is missing or has no data in the span.
   */
  subset(targets: ArrayLike<number> | null = null, startEt = -Infinity, endEt = Infinity): Uint8Array {
    const t = targets === null ? undefined : Int32Array.from(targets);
    return call(() => this._core.subset(t, startEt, endEt));
  }
}

/** A kernel, or its bytes. */
export type KernelSource = SpkKernel | KernelBytes;

/** The kernel, parsing bytes if needed. */
export function kernelOf(source: KernelSource): SpkKernel {
  return source instanceof SpkKernel ? source : SpkKernel.fromBytes(source);
}

// The NAIF IDs Ephemeris reads for each body (planetCenter "barycenter").
const NAIF_IDS: Record<string, number> = {
  sun: 10,
  moon: 301,
  mercury: 199,
  venus: 299,
  mars: 4,
  jupiter: 5,
  saturn: 6,
  uranus: 7,
  neptune: 8,
  pluto: 9,
  earth: 399,
};

/** Options for {@link subsetKernel}. */
export interface SubsetOptions {
  /**
   * Body names (as for {@link Ephemeris.position}, or `"earth"`) or NAIF
   * IDs; every body by default. The Earth is always kept.
   */
  bodies?: ReadonlyArray<string | number>;
  /** First instant kept (any scale); the source's start by default. */
  start?: Time<number>;
  /** Last instant kept (any scale); the source's end by default. */
  end?: Time<number>;
}

function et(t: Time<number>): number {
  const tdb = new TimeScales().convert(t, "tdb");
  return (tdb.jd1 - 2451545.0 + tdb.jd2) * 86400.0;
}

/**
 * The bytes of a kernel with only some bodies and dates of `source` (the
 * Python `ephetron.kernels.subset`, returning bytes instead of writing a
 * file).
 *
 * The Earth is always kept, since positions are geocentric, and so are the
 * segments that chain each body to the solar-system barycentre. A position
 * needs the kernel up to a few hours before its time (light-time) and a
 * minute after (speeds), so leave a margin.
 *
 * @throws {KernelError} if a body is missing or has no data in the span.
 */
export function subsetKernel(source: KernelSource, { bodies, start, end }: SubsetOptions = {}): Uint8Array {
  let targets: number[] | null = null;
  if (bodies !== undefined) {
    targets = bodies.map((b) => {
      if (typeof b === "number") return b;
      const id = NAIF_IDS[b];
      if (id === undefined) throw new RangeError(`unknown body ${JSON.stringify(b)}`);
      return id;
    });
    if (!targets.includes(399)) targets.push(399);
  }
  return kernelOf(source).subset(
    targets,
    start === undefined ? -Infinity : et(start),
    end === undefined ? Infinity : et(end),
  );
}
