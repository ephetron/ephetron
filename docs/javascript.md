# JavaScript

The npm package `ephetron` is the Rust core compiled to WebAssembly. Its API
is the Python package's, with JavaScript names (`siderealPosition` for
`sidereal_position`) and options objects for keyword arguments. Results
agree with the native core to within rounding (see
[Models and accuracy](accuracy.md#limits)). It runs in Node 22 or later and
in current browsers, and ships TypeScript types.

```sh
npm install ephetron
```

## Kernels

The library never accesses the network: you give it a JPL kernel as bytes
(`Uint8Array` or `ArrayBuffer`). DE440s (1849–2150, 32.7 MB) is at
<https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp>;
download it once and keep it. In Node:

```js
import { readFile } from "node:fs/promises";
import { Ephemeris } from "ephetron";

const eph = new Ephemeris(await readFile("de440s.bsp"));
console.log(eph.describe().planetCenter);
```

```text
system barycentre for Mars to Pluto (NAIF 4-9)
```

For a web page, a subset is smaller: the recommended web kernel covers
1900–2100 for every body and is 22.1 MB (11.2 MB for 1950–2050). Make it
once, in Node or with the [command-line tool](kernels.md#smaller-kernels),
and serve it as a static file:

```js
import { writeFile } from "node:fs/promises";
import { Time, subsetKernel } from "ephetron";

const web = subsetKernel(await readFile("de440s.bsp"), {
  start: Time.fromCalendar(1899, 1, 1, { scale: "tdb" }),
  end: Time.fromCalendar(2101, 1, 1, { scale: "tdb" }),
});
await writeFile("de440s-web.bsp", web);
console.log((web.length / 1e6).toFixed(1), "MB");
```

```text
22.1 MB
```

The subset gives the same results as DE440s for instants in 1900–2100. A
`bodies` option (`["sun", "moon"]`) keeps fewer bodies; the Earth and the
Moon are always kept, because every position needs them.

## In a browser

In Node the package loads its WebAssembly module itself. In a browser, call
`init()` once before anything else: it fetches the module from next to the
package's JavaScript, which bundlers such as Vite and webpack serve. Then
fetch the kernel:

```js browser
import { Ephemeris, init } from "ephetron";

const [, response] = await Promise.all([init(), fetch("/kernels/de440s-web.bsp")]);
if (!response.ok) throw new Error(`kernel: HTTP ${response.status}`);
const eph = new Ephemeris(await response.arrayBuffer());
```

`init()` also accepts the module's URL, a `Response`, its bytes or a
compiled `WebAssembly.Module`, for pages that serve it from elsewhere. The
module is 457 KB (190 KB compressed); serve the kernel with HTTP caching,
since it does not change.

## A first position

```js
const ts = eph.timeScales;
const t = ts.utc(2024, 3, 20, 3, 6);
console.log(String(t));

const degrees = (x) => (x * 180) / Math.PI;
const radians = (x) => (x * Math.PI) / 180;

const sun = eph.position("sun", t);
console.log(degrees(sun.longitude).toFixed(4), degrees(sun.latitude).toFixed(4), sun.distance.toFixed(6));
```

```text
Time(jd1=2460389.5, jd2=0.12916666666666668, scale=utc)
359.9997 0.0001 0.995863
```

Angles are radians, distances au and speeds per day, as in Python. The
default position is apparent, in the ecliptic and true equinox of date;
`frame` and `corrections` choose others:

```js
// In equatorial frames, longitude and latitude are right ascension and declination.
const mars = eph.position("mars", t, { frame: "icrf", corrections: "astrometric" });
console.log(degrees(mars.longitude).toFixed(4), degrees(mars.longitudeSpeed).toFixed(4));
```

```text
330.0507 0.7524
```

`center` chooses where the body is seen from: `"geocentric"` (default),
`"topocentric"` (with `latitude`, `longitude` and `height`),
`"heliocentric"` or `"barycentric"`, as in
[Positions](positions.md#centres):

```js
const earth = eph.position("earth", t, { center: "heliocentric", frame: "mean-ecliptic-j2000" });
const here = { latitude: radians(51.4779), longitude: radians(-0.0015), height: 46 };
const moonHere = eph.position("moon", t, { center: "topocentric", ...here });
console.log(degrees(earth.longitude).toFixed(4), degrees(moonHere.longitude).toFixed(4));
```

```text
179.6627 123.4297
```

## Many times at once

Every calculation takes `Float64Array`s of times (and of places, where it
takes one), and then returns `Float64Array`s:

```js
const days = ts.utc(2024, 1, Float64Array.from({ length: 5 }, (_, i) => 1 + 7 * i));
const moon = eph.position("moon", days);
console.log(Array.from(moon.longitude, (x) => degrees(x).toFixed(2)).join(" "));
```

```text
155.99 241.58 342.60 78.39 164.24
```

Plain arrays are not accepted: use `Float64Array.from(array)`.

## Time

`Time` objects hold a two-part Julian date in a named scale. A
`TimeScales` holds the leap seconds and the ΔT model and converts between
scales; the ephemeris has one, and options choose the models:

```js
import { TimeScales } from "ephetron";

console.log(String(Time.fromCalendar(2000, 1, 1, 12, { scale: "tt" })));
console.log(String(ts.convert(t, "tdb")));
console.log(ts.deltaT(t).seconds.toFixed(3), ts.deltaT(t).regime);
const custom = new TimeScales({ deltaT: 69.2, nutation: "iau2000b" });
console.log(custom.describe().ut1);
```

```text
Time(jd1=2451544.5, jd2=0.5, scale=tt)
Time(jd1=2460389.5, jd2=0.12996742577751436, scale=tdb)
69.193 observed
TT - ΔT, ΔT model constant 69.2 s
```

An ephemeris takes one with `new Ephemeris(kernel, { timeScales: custom })`.

## Sidereal positions, houses and rising

```js
const lahiri = eph.siderealPosition("moon", t, { ayanamsa: "lahiri" });
console.log(degrees(lahiri.longitude).toFixed(4));

const delhi = { latitude: radians(28.61), longitude: radians(77.21) };
const houses = eph.houses(t, { ...delhi, system: "placidus" });
console.log(degrees(houses.ascendant).toFixed(4), Array.from(houses.cusps, (x) => degrees(x).toFixed(1)).join(" "));

// The next events after midnight in Delhi (UTC+5:30) on 21 June.
const day = eph.riseTransitSet("sun", ts.utc(2024, 6, 20, 18, 30), { ...delhi });
const utc = (time) => {
  const d = ts.utcToCalendar(time);
  const two = (n) => String(n).padStart(2, "0");
  return `${d.year}-${two(d.month)}-${two(d.day)} ${two(d.hour)}:${two(d.minute)} UTC`;
};
console.log("rise", utc(day.rise));
console.log("set ", utc(day.set));
```

```text
99.6211
43.1836 43.2 71.9 95.9 119.7 147.4 182.4 223.2 251.9 275.9 299.7 327.4 2.4
rise 2024-06-20 23:53 UTC
set  2024-06-21 13:52 UTC
```

## Errors

Errors are thrown, never hidden: dates outside the kernel, UTC beyond the
leap-second table, extrapolated ΔT and undefined house cusps each throw a
specific error. All are `RangeError`s (Python's are `ValueError`s):

```js
import { HouseError, KernelError } from "ephetron";

try {
  eph.position("sun", Time.fromCalendar(2200, 1, 1, { scale: "tt" }));
} catch (e) {
  console.log(e instanceof KernelError, e instanceof RangeError, e.name);
}
try {
  eph.houses(t, { latitude: radians(70), longitude: 0, system: "placidus" });
} catch (e) {
  console.log(e instanceof HouseError, e.message);
}
```

```text
true true KernelError
true placidus houses are undefined at latitude 70.0000° at this time: an ecliptic point they need is circumpolar
```

## Compared with Python

| Python | JavaScript |
| --- | --- |
| `Ephemeris()` downloads DE440s | `new Ephemeris(bytes)`: you give the kernel |
| `ephetron.kernels.subset(path, path)` | `subsetKernel(bytes, options)` returns bytes |
| keyword arguments | an options object: `{ frame: "icrf" }` |
| `sidereal_position`, `rise_transit_set` | `siderealPosition`, `riseTransitSet` |
| NumPy arrays, broadcast | `Float64Array`s, broadcast |
| `ValueError` subclasses | `RangeError` subclasses, same names |
| `Time.from_calendar(2000, 1, 1, scale="tt")` | `Time.fromCalendar(2000, 1, 1, { scale: "tt" })` |

The guide's other pages use Python, but every name, model and option is
the same.
