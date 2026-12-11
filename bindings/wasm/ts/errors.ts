// Error classes. As in Python, where these subclass ValueError, they all
// extend RangeError, which also reports invalid argument values.

/** A kernel is invalid, unsupported, or does not cover the request. */
export class KernelError extends RangeError {
  override name = "KernelError";
}

/** An invalid date, or a time outside the range of a time scale or model. */
export class TimeError extends RangeError {
  override name = "TimeError";
}

/** A UTC date before 1960 or beyond the leap-second table's expiry. */
export class UtcRangeError extends TimeError {
  override name = "UtcRangeError";
}

/** ΔT would be extrapolated (and that is not allowed), or a ΔT table does not cover the date. */
export class DeltaTRangeError extends TimeError {
  override name = "DeltaTRangeError";
}

/** A UT1 − UTC table does not cover the date. */
export class EopRangeError extends TimeError {
  override name = "EopRangeError";
}

/** A house system is undefined at this latitude and time. */
export class HouseError extends RangeError {
  override name = "HouseError";
}

const CLASSES: Record<string, new (message: string) => Error> = {
  KernelError,
  TimeError,
  UtcRangeError,
  DeltaTRangeError,
  EopRangeError,
  HouseError,
  RangeError,
};

/** Runs `f`, turning errors thrown by the WebAssembly layer into classes. */
export function call<T>(f: () => T): T {
  try {
    return f();
  } catch (e) {
    if (typeof e === "string") {
      const sep = e.indexOf("\u001f");
      const kind = sep < 0 ? "Error" : e.slice(0, sep);
      const message = sep < 0 ? e : e.slice(sep + 1);
      throw new (CLASSES[kind] ?? Error)(message);
    }
    throw e;
  }
}
