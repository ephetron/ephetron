# Getting started

## Install

```sh for-python
pip install ephetron
```

```sh for-rust
cargo add ephetron
```

```sh for-js
npm install ephetron
```

The Python package needs Python 3.11 or later. Its only dependencies are
NumPy and `truststore`. The Rust crate has no dependencies, and the npm
package runs in Node 22 or later and in current browsers (see
[JavaScript](javascript.md)).
To build the Python package from a checkout instead (this needs a Rust
toolchain and [uv](https://docs.astral.sh/uv/)):

```sh
cd bindings/python
uv sync
```

## The ephemeris

An `Ephemeris` reads JPL kernels. With no arguments it uses DE440s
(1849–2150), which it downloads from JPL on first use (32 MB), checks
against a pinned SHA-256 and keeps in a user cache directory (see
[Kernels](kernels.md)). The Rust crate and the npm package never use the
network: give them the file.

```pycon
>>> import math
>>> import ephetron
>>> eph = ephetron.Ephemeris()
```

```rust
# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let Some(path) = ephetron::doc_kernel() else { return Ok(()) };
use std::sync::Arc;

use ephetron::{Body, CalendarDate, Corrections, Ephemeris, Frame, Spk, TimeScales};

let kernel = Spk::open(path)?; // path to de440s.bsp
let eph = Ephemeris::new(vec![Arc::new(kernel)], TimeScales::new());
# Ok(())
# }
```

```js
import { readFile } from "node:fs/promises";
import { Ephemeris } from "ephetron";

const eph = new Ephemeris(await readFile("de440s.bsp"));
```

## A first position

Times are built by a `TimeScales`, which knows the leap seconds. The
ephemeris has one:

```pycon
>>> ts = eph.time_scales
>>> t = ts.utc(2024, 3, 20, 3, 6)
>>> t
Time(jd1=2460389.5, jd2=0.12916666666666668, scale='utc')
```

```rust
# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let Some(path) = ephetron::doc_kernel() else { return Ok(()) };
# use std::sync::Arc;
# use ephetron::*;
# let eph = Ephemeris::new(vec![Arc::new(Spk::open(path)?)], TimeScales::new());
let ts = eph.time_scales();
let t = ts.utc(CalendarDate::new(2024, 3, 20), 3, 6, 0.0)?;
assert_eq!(t.jd, JulianDate::new(2460389.5, 0.12916666666666668)?);
# Ok(())
# }
```

```js
const ts = eph.timeScales;
const t = ts.utc(2024, 3, 20, 3, 6);
console.log(String(t));
```

```text
Time(jd1=2460389.5, jd2=0.12916666666666668, scale=utc)
```

The apparent position of the Sun, in the ecliptic and true equinox of
date, at the March equinox:

```pycon
>>> sun = eph.position("sun", t)
>>> round(math.degrees(sun.longitude), 4)
359.9997
>>> round(math.degrees(sun.longitude_speed), 4)
0.9935
>>> round(sun.distance, 6)
0.995863
```

```rust
# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let Some(path) = ephetron::doc_kernel() else { return Ok(()) };
# use std::sync::Arc;
# use ephetron::*;
# let eph = Ephemeris::new(vec![Arc::new(Spk::open(path)?)], TimeScales::new());
# let ts = eph.time_scales();
# let t = ts.utc(CalendarDate::new(2024, 3, 20), 3, 6, 0.0)?;
let sun = eph.position(Body::Sun, t, Corrections::APPARENT, Frame::TrueEclipticOfDate)?;
assert_eq!(format!("{:.4}", sun.longitude.to_degrees()), "359.9997");
assert_eq!(format!("{:.4}", sun.longitude_speed.to_degrees()), "0.9935");
assert_eq!(format!("{:.6}", sun.distance), "0.995863");
# Ok(())
# }
```

```js
const degrees = (x) => (x * 180) / Math.PI;
const sun = eph.position("sun", t);
console.log(degrees(sun.longitude).toFixed(4), degrees(sun.longitudeSpeed).toFixed(4), sun.distance.toFixed(6));
```

```text
359.9997 0.9935 0.995863
```

Angles are radians and speeds are per day; the Sun moves about 0.99° a
day in March. The other bodies are `"moon"`, `"mercury"`, `"venus"`,
`"mars"`, `"jupiter"`, `"saturn"`, `"uranus"`, `"neptune"` and `"pluto"`.

## Many times at once

In Python and JavaScript, give arrays to compute many instants in one call;
in Rust, call once per instant. Here is the Moon's longitude at 0h UTC on
the first seven days of 2025:

```pycon
>>> import numpy as np
>>> week = ts.utc(2025, 1, np.arange(1, 8))
>>> week.shape
(7,)
>>> moon = eph.position("moon", week)
>>> np.degrees(moon.longitude).round(2)
array([293.91, 307.46, 321.16, 335.  , 348.92,   2.91,  16.96])
```

```rust
# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let Some(path) = ephetron::doc_kernel() else { return Ok(()) };
# use std::sync::Arc;
# use ephetron::*;
# let eph = Ephemeris::new(vec![Arc::new(Spk::open(path)?)], TimeScales::new());
# let ts = eph.time_scales();
let mut week = Vec::new();
for day in 1..=7 {
    let t = ts.utc(CalendarDate::new(2025, 1, day), 0, 0, 0.0)?;
    let moon = eph.position(Body::Moon, t, Corrections::APPARENT, Frame::TrueEclipticOfDate)?;
    week.push(format!("{:.2}", moon.longitude.to_degrees()));
}
assert_eq!(week, ["293.91", "307.46", "321.16", "335.00", "348.92", "2.91", "16.96"]);
# Ok(())
# }
```

```js
const week = ts.utc(2025, 1, Float64Array.from({ length: 7 }, (_, i) => i + 1));
const moon = eph.position("moon", week);
console.log(Array.from(moon.longitude, (x) => degrees(x).toFixed(2)).join(" "));
```

```text
293.91 307.46 321.16 335.00 348.92 2.91 16.96
```

## What produced the result

```pycon
>>> report = eph.describe()
>>> report.time.nutation
'IAU 2000A, with IAU 2006 adjustments'
>>> report.planet_center
'system barycentre for Mars to Pluto (NAIF 4-9)'
```

```rust
# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let Some(path) = ephetron::doc_kernel() else { return Ok(()) };
# use std::sync::Arc;
# use ephetron::*;
# let eph = Ephemeris::new(vec![Arc::new(Spk::open(path)?)], TimeScales::new());
let report = eph.describe();
assert_eq!(report.time.nutation, "IAU 2000A, with IAU 2006 adjustments");
assert_eq!(report.planet_center, "system barycentre for Mars to Pluto (NAIF 4-9)");
# Ok(())
# }
```

```js
const report = eph.describe();
console.log(report.time.nutation);
console.log(report.planetCenter);
```

```text
IAU 2000A, with IAU 2006 adjustments
system barycentre for Mars to Pluto (NAIF 4-9)
```

Next: [Time](time.md).
