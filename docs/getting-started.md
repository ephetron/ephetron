# Getting started

## Install

```sh
pip install --pre ephetron
```

The package needs Python 3.11 or later. Its only dependencies are NumPy and
`truststore`. `--pre` is needed while the only release is the
`0.1.0-alpha.1` preview. To build from a checkout instead (this needs a
Rust toolchain and [uv](https://docs.astral.sh/uv/)):

```sh
cd bindings/python
uv sync
```

## The ephemeris

An `Ephemeris` reads JPL kernels. With no arguments it uses DE440s
(1849–2150), which it downloads from JPL on first use (32 MB), checks
against a pinned SHA-256 and keeps in a user cache directory (see
[Kernels](kernels.md)).

```pycon
>>> import math
>>> import ephetron
>>> eph = ephetron.Ephemeris()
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

Angles are radians and speeds are per day; the Sun moves about 0.99° a
day in March. The other bodies are `"moon"`, `"mercury"`, `"venus"`,
`"mars"`, `"jupiter"`, `"saturn"`, `"uranus"`, `"neptune"` and `"pluto"`.

## Many times at once

Give arrays to compute many instants in one call. Here is the Moon's
longitude at 0h UTC on the first seven days of 2025:

```pycon
>>> import numpy as np
>>> week = ts.utc(2025, 1, np.arange(1, 8))
>>> week.shape
(7,)
>>> moon = eph.position("moon", week)
>>> np.degrees(moon.longitude).round(2)
array([293.91, 307.46, 321.16, 335.  , 348.92,   2.91,  16.96])
```

## What produced the result

```pycon
>>> report = eph.describe()
>>> report.time.nutation
'IAU 2000A, with IAU 2006 adjustments'
>>> report.planet_center
'system barycentre for Mars to Pluto (NAIF 4-9)'
```

Next: [Time](time.md).
