// Scalars and arrays: batch inputs are Float64Arrays (other array-likes of
// numbers are accepted too); a scalar is used for every element.

/** A number, or one number per element of a batch. */
export type Numbers = number | Float64Array;

/** `number` for scalar inputs, `Float64Array` for arrays. */
export type Out<J> = J extends number ? number : Float64Array;

/** Something that may be an array of numbers: anything but a number. */
function isArray(x: unknown): x is ArrayLike<number> {
  return typeof x === "object" && x !== null && typeof (x as ArrayLike<number>).length === "number";
}

/** The inputs as equal-length Float64Arrays; `scalar` if none was an array. */
export function flatten(...args: unknown[]): { scalar: boolean; n: number; arrays: Float64Array[] } {
  let n = -1;
  for (const a of args) {
    if (isArray(a)) {
      if (n >= 0 && a.length !== n) {
        throw new RangeError(`array arguments differ in length (${n} and ${a.length})`);
      }
      n = a.length;
    } else if (typeof a !== "number") {
      throw new TypeError(`expected a number or an array of numbers, got ${describe(a)}`);
    }
  }
  const scalar = n < 0;
  const len = scalar ? 1 : n;
  const arrays = args.map((a) => {
    if (typeof a === "number") return new Float64Array(len).fill(a);
    return a instanceof Float64Array ? a : Float64Array.from(a as ArrayLike<number>);
  });
  return { scalar, n: len, arrays };
}

function describe(x: unknown): string {
  return x === null ? "null" : typeof x === "object" ? (x.constructor?.name ?? "object") : typeof x;
}

/** Output `k` of a concatenated batch result: a number, or a view. */
export function part(out: Float64Array, k: number, n: number, scalar: boolean): number | Float64Array {
  return scalar ? (out[k] as number) : out.subarray(k * n, (k + 1) * n);
}

/** All `m` outputs of a concatenated batch result. */
export function parts(out: Float64Array, m: number, n: number, scalar: boolean): (number | Float64Array)[] {
  return Array.from({ length: m }, (_, k) => part(out, k, n, scalar));
}

/** Whether `x` is an options object (a plain object, not an array). */
export function isOptions(x: unknown): x is Record<string, unknown> {
  return typeof x === "object" && x !== null && !isArray(x);
}
