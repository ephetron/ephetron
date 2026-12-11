# Ephetron for JavaScript

A high-precision, open-source ephemeris library: planetary positions, time
scales, ayanamsas, house cusps and rise/set times, built on public-domain NASA
JPL ephemerides and validated against JPL Horizons.

This is the Rust core compiled to WebAssembly, with the same API as the
Python package (camelCase names, angles in radians) and TypeScript types. It
runs in Node 22+ and in browsers, and gives the same results as the native
core to within rounding.

```sh
npm install ephetron
```

## Quick start (Node)

The library does no network access. Give it a JPL kernel as bytes, for
example DE440s, downloaded once from
<https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp>
(32.7 MB):

```js
import { readFile } from "node:fs/promises";
import { Ephemeris } from "ephetron";

const degrees = (x) => ((x * 180) / Math.PI).toFixed(4);
const radians = (d) => (d * Math.PI) / 180;

const eph = new Ephemeris(await readFile("de440s.bsp"));
const t = eph.timeScales.utc(2024, 3, 20, 3, 6);

const sun = eph.position("sun", t); // apparent, ecliptic and true equinox of date
console.log(degrees(sun.longitude));

const moon = eph.siderealPosition("moon", t, { ayanamsa: "lahiri" });
console.log(degrees(moon.longitude));

const houses = eph.houses(t, { latitude: radians(28.61), longitude: radians(77.21), system: "placidus" });
console.log(degrees(houses.ascendant));
```

```text
359.9997
99.6211
43.1836
```

Every function also takes `Float64Array`s of times and returns
`Float64Array`s.

## Browsers

In a browser, call `init()` once before anything else; it fetches the
WebAssembly module next to the package's JavaScript (bundlers such as Vite
handle this). For the web, a subset of DE440s covering 1900–2100 is 22.1 MB;
see [Smaller kernels](https://github.com/ephetron/ephetron/blob/main/docs/kernels.md#smaller-kernels).

```js browser
import { Ephemeris, init } from "ephetron";

await init();
const kernel = new Uint8Array(await (await fetch("/kernels/de440s-web.bsp")).arrayBuffer());
const eph = new Ephemeris(kernel);
```

## Documentation

See [the JavaScript guide](https://github.com/ephetron/ephetron/blob/main/docs/javascript.md)
and [docs](https://github.com/ephetron/ephetron/blob/main/docs/index.md).

## Licence

Apache-2.0. See LICENSE and NOTICE; LICENSE-ERFA and LICENSE-THIRD-PARTY
cover the code compiled into the WebAssembly module.
