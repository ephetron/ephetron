# Ephetron

A high-precision, open-source ephemeris library: planetary positions, time
scales, ayanamsas, house cusps and rise/set times, built on public-domain NASA
JPL ephemerides and validated against JPL Horizons.

One Rust core, with packages for Python, JavaScript (WebAssembly) and Rust,
giving the same results in every language.

**Website:** [ephetron.org](https://ephetron.org): the documentation, a
[playground](https://ephetron.org/playground/) that draws charts in your browser, and the
[ayanamsa catalogue](https://ephetron.org/ayanamsa/).

**Status:** stable. The 0.1 API is frozen: 0.1.x releases add to it and
never break it.

```sh
pip install ephetron     # Python 3.11+, wheels for Linux, macOS, Windows
cargo add ephetron
npm install ephetron     # Node 22+ and browsers
```

## Quick start (Python)

```pycon
>>> import math
>>> import ephetron
>>> eph = ephetron.Ephemeris()  # downloads and verifies JPL DE440s on first use
>>> t = eph.time_scales.utc(2024, 3, 20, 3, 6)
>>> sun = eph.position("sun", t)  # apparent, ecliptic and true equinox of date
>>> round(math.degrees(sun.longitude), 4)
359.9997
>>> moon = eph.sidereal_position("moon", t, ayanamsa="lahiri")
>>> round(math.degrees(moon.longitude), 4)
99.6211
>>> houses = eph.houses(t, latitude=math.radians(28.61), longitude=math.radians(77.21), system="placidus")
>>> round(math.degrees(houses.ascendant), 4)
43.1836
```

Angles are radians; every function also takes NumPy arrays of times.

## Quick start (JavaScript)

The npm package runs in Node 22+ and browsers. It does no network access:
give it the kernel's bytes (see [the JavaScript guide](https://ephetron.org/docs/javascript)).

```js
import { readFile } from "node:fs/promises";
import { Ephemeris } from "ephetron";

const eph = new Ephemeris(await readFile("de440s.bsp"));
const t = eph.timeScales.utc(2024, 3, 20, 3, 6);
const moon = eph.siderealPosition("moon", t, { ayanamsa: "lahiri" });
console.log(((moon.longitude * 180) / Math.PI).toFixed(4));
```

```text
99.6211
```

## Features (0.1)

- Time scales UTC, TAI, TT, TDB, UT1; leap seconds; ΔT with a named,
  versioned model; Julian and Gregorian calendars; sidereal time.
- Apparent, astrometric and geometric positions of the Sun, Moon and
  planets in ecliptic or equatorial frames of date or the ICRF, with daily
  speeds; star places (Spica built in).
- Mean and true lunar nodes, mean and osculating apogee.
- Ayanamsas: Lahiri, Krishnamurti, New KP, Raman, Fagan-Bradley,
  Yukteshwar, True Chitra, and your own.
- Houses: Placidus, Koch, Porphyry, Regiomontanus, Campanus, Equal, Whole
  sign; Ascendant, Midheaven, Vertex.
- Rise, set and meridian transits with limb, refraction and horizon
  options; topocentric altitude and azimuth; the equation of time.

## Documentation

The documentation is at [ephetron.org/docs](https://ephetron.org/docs/); every example in it
runs in the test suite. How results are checked is in
[Models and accuracy](https://ephetron.org/docs/accuracy).
Complete programs are in [bindings/python/examples](https://github.com/ephetron/ephetron/blob/main/bindings/python/examples).

## Licence

Apache-2.0. See [LICENSE](https://github.com/ephetron/ephetron/blob/main/LICENSE) and [NOTICE](https://github.com/ephetron/ephetron/blob/main/NOTICE).

Changes are listed in the [changelog](https://ephetron.org/docs/changelog).
