// Compile-only checks of the published types (npm run typecheck): what
// TypeScript infers for scalar and array inputs. Resolves "ephetron" to
// dist/index.d.ts, as users get it.

import {
  Ephemeris,
  KernelError,
  SpkKernel,
  Time,
  TimeScales,
  houses,
  init,
  subsetKernel,
  type AyanamsaValue,
  type CalendarDateTime,
  type Horizontal,
  type Houses,
  type Position,
  type RiseTransitSet,
} from "ephetron";

function expectType<T>(value: T): T {
  return value;
}

export async function check(bytes: Uint8Array): Promise<void> {
  await init();
  await init(new URL("https://example.org/ephetron_wasm_bg.wasm"));
  const eph = new Ephemeris(bytes, { timeScales: new TimeScales({ deltaT: 69 }) });
  const kernel = SpkKernel.fromBytes(bytes.buffer as ArrayBuffer);
  new Ephemeris([kernel, bytes]);

  const t = eph.timeScales.utc(2024, 3, 20, 3, 6);
  expectType<Time<number>>(t);
  const p = eph.position("sun", t, { frame: "icrf", corrections: "astrometric" });
  expectType<Position<number>>(p);
  expectType<number>(p.longitude);

  const ts = new Time(Float64Array.of(2451545, 2451546), { scale: "tt" });
  expectType<Time<Float64Array>>(ts);
  expectType<Float64Array>(eph.position("moon", ts).longitude);
  expectType<number>(eph.position("earth", t, { center: "heliocentric", frame: "mean-ecliptic-j2000" }).longitude);
  expectType<number>(eph.position("moon", t, { center: "topocentric", latitude: 0.9, longitude: 0.1 }).longitude);
  expectType<Float64Array>(eph.equationOfTime(ts));
  expectType<number>(eph.equationOfTime(t));
  expectType<AyanamsaValue<Float64Array>>(eph.ayanamsa("lahiri", ts));
  expectType<Position<number>>(eph.siderealPosition("moon", t, { ayanamsa: (x) => 0.4 + 0 * x.shape.length }));
  expectType<Houses<number>>(eph.houses(t, { latitude: 0.5, longitude: 1.3, system: "placidus" }));
  expectType<Houses<Float64Array>>(eph.houses(ts, { latitude: Float64Array.of(0.5, 0.6), longitude: 1.3, system: "koch" }));
  expectType<Horizontal<number>>(eph.horizontal("venus", t, { latitude: 0.5, longitude: 1.3 }));
  expectType<RiseTransitSet>(eph.riseTransitSet("moon", t, { latitude: 0.5, longitude: 1.3, refraction: null }));
  expectType<Float64Array>(houses(Float64Array.of(1, 2), 0.5, 0.41, { system: "equal" }).ascendant);
  expectType<CalendarDateTime<number>>(eph.timeScales.utcToCalendar(t));
  expectType<Time<number>>(Time.fromCalendar(2000, 1, 1, 12, { scale: "tt" }));
  expectType<Uint8Array>(subsetKernel(kernel, { bodies: ["sun", "moon", 399], start: t, end: t }));
  expectType<[number[], number[]]>(kernel.state(301, 3, 0));

  try {
    eph.position("pluto", t);
  } catch (e) {
    if (e instanceof KernelError) expectType<RangeError>(e);
  }

  // @ts-expect-error: unknown body
  eph.position("vulcan", t);
  // @ts-expect-error: the scale is required
  new Time(2451545, {});
  // @ts-expect-error: a single time takes a single latitude
  eph.houses(t, { latitude: Float64Array.of(0.5), longitude: 0, system: "placidus" });
  // @ts-expect-error: plain arrays are not batch inputs
  eph.position("sun", new Time([2451545], { scale: "tt" }));
}
