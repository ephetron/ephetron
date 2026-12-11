# Ephetron

[![CI](https://github.com/ephetron/ephetron/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/ephetron/ephetron/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/ephetron?label=PyPI)](https://pypi.org/project/ephetron/)
[![npm](https://img.shields.io/npm/v/ephetron?label=npm)](https://www.npmjs.com/package/ephetron)
[![crates.io](https://img.shields.io/crates/v/ephetron?label=crates.io)](https://crates.io/crates/ephetron)
[![Licence](https://img.shields.io/badge/licence-Apache--2.0-blue)](https://github.com/ephetron/ephetron/blob/main/LICENSE)

A high-precision, open-source ephemeris library: planetary positions, time
scales, ayanamsas, house cusps and rise/set times, built on public-domain NASA
JPL ephemerides and validated against JPL Horizons.

- **Accurate.** Planet positions agree with JPL Horizons to 0.01
  milliarcseconds, and with an independent computation to 1 microarcsecond.
- **One core, three languages.** A Rust core with packages for Python,
  JavaScript (WebAssembly) and Rust that give the same results.
- **Tested documentation.** Every example in the documentation runs in CI.
- **Permissive.** Apache-2.0, with no dependencies in the core.

**Website:** [ephetron.org](https://ephetron.org): the documentation, a
[playground](https://ephetron.org/playground/) that draws charts in your
browser, and the [ayanamsa catalogue](https://ephetron.org/ayanamsa/).

**Status:** stable. The 0.1 API is frozen: 0.1.x releases add to it and
never break it.

## Install

```sh
pip install ephetron     # Python 3.11+, wheels for Linux, macOS, Windows
npm install ephetron     # Node 22+ and browsers
cargo add ephetron       # Rust
```

## Quick start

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

<details>
<summary><b>JavaScript</b></summary>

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

</details>

<details>
<summary><b>Rust</b></summary>

The crate does no network access: open a downloaded kernel by path (see
[the Rust guide](https://ephetron.org/docs/rust)).

```rust,no_run
use std::sync::Arc;

use ephetron::{Ayanamsa, Body, CalendarDate, Corrections, Ephemeris, Frame, Spk, TimeScales};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let kernel = Arc::new(Spk::open("de440s.bsp")?);
    let eph = Ephemeris::new(vec![kernel], TimeScales::new());

    let t = eph.time_scales().utc(CalendarDate::new(2024, 3, 20), 3, 6, 0.0)?;
    let moon = eph.position(Body::Moon, t, Corrections::APPARENT, Frame::TrueEclipticOfDate)?;
    let lahiri = eph.ayanamsa(&Ayanamsa::lahiri(), t)?;
    let sidereal = (moon.longitude - lahiri.true_equinox).to_degrees().rem_euclid(360.0);
    println!("{sidereal:.4}");
    Ok(())
}
```

```text
99.6211
```

</details>

## Features

| Area | Included in 0.1 |
|------|-----------------|
| Time | UTC, TAI, TT, TDB, UT1; leap seconds; ΔT with a named, versioned model; Julian and Gregorian calendars; mean and apparent sidereal time |
| Positions | Sun, Moon and planets: apparent, astrometric or geometric; ecliptic or equatorial of date, or ICRF; daily speeds; star places (Spica built in) |
| Lunar points | Mean and true nodes; mean and osculating apogee |
| Ayanamsas | Lahiri, Krishnamurti, New KP, Raman, Fagan-Bradley, Yukteshwar, True Chitra, and your own |
| Houses | Placidus, Koch, Porphyry, Regiomontanus, Campanus, Equal, Whole sign; Ascendant, Midheaven, ARMC, Vertex |
| Rising and setting | Rise, set and meridian transits with limb, refraction and horizon options; topocentric altitude and azimuth; equation of time |

## Accuracy

| Quantity | Checked against | Agreement |
|----------|-----------------|-----------|
| Planet positions | JPL Horizons; an independent `jplephem` + `pyerfa` computation | ≤ 0.01 mas; ≤ 1 µas |
| Moon positions | JPL Horizons; independent computation | ≤ 6 mas (DE441 vs DE440s); ≤ 20 µas |
| Spica apparent place | ERFA's star pipeline | ≤ 1 µas |
| Sidereal time, time scales | ERFA | to rounding |
| House cusps | Classical spherical-trigonometry formulas | ≤ 1e-12 rad |
| Rise and set | JPL Horizons altitude at our event times | ≤ 0.35″, ≤ 0.06 s |

The models, sources and every check are described in
[Models and accuracy](https://ephetron.org/docs/accuracy).

## Documentation

The documentation is at [ephetron.org/docs](https://ephetron.org/docs/).
Complete programs are in
[bindings/python/examples](https://github.com/ephetron/ephetron/blob/main/bindings/python/examples).
Changes are listed in the [changelog](https://ephetron.org/docs/changelog).

## Acknowledgements

Positions come from the [JPL planetary ephemerides](https://ssd.jpl.nasa.gov/planets/eph_export.html)
(DE440/DE440s), produced by NASA's Jet Propulsion Laboratory and in the
public domain. Precession, nutation and sidereal time are ported from
[ERFA](https://github.com/liberfa/erfa), which is derived from the IAU
[SOFA](https://www.iausofa.org/) library.

## Licence

Apache-2.0. See [LICENSE](https://github.com/ephetron/ephetron/blob/main/LICENSE)
and [NOTICE](https://github.com/ephetron/ephetron/blob/main/NOTICE); the
ERFA-derived code is under the BSD 3-Clause licence in
[LICENSE-ERFA](https://github.com/ephetron/ephetron/blob/main/LICENSE-ERFA).
