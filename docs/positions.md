# Positions

`Ephemeris.position(body, t)` gives the position of a body as a
`Position`: longitude, latitude and distance, and their rates of change
per day. It is geocentric unless `center` says otherwise (see
[Centres](#centres)).

```pycon
>>> import math
>>> import numpy as np
>>> import ephetron
>>> eph = ephetron.Ephemeris()
>>> ts = eph.time_scales
>>> t = ts.utc(2025, 6, 21, 12)
>>> mars = eph.position("mars", t)
>>> round(math.degrees(mars.longitude), 6), round(math.degrees(mars.latitude), 6)
(152.33008, 1.146257)
>>> round(mars.distance, 6)
1.856583
```

## Frames

The default frame is the ecliptic and true equinox of date, the usual
frame for astrology. The `frame` argument chooses another:

| `frame` | Coordinates |
|---------|-------------|
| `"true-ecliptic-of-date"` (default) | Ecliptic longitude and latitude from the true equinox of date (includes nutation). |
| `"mean-ecliptic-of-date"` | From the mean equinox of date. |
| `"true-equator-of-date"` | Right ascension and declination, true equator and equinox of date. |
| `"mean-equator-of-date"` | Mean equator and equinox of date. |
| `"icrf"` | Right ascension and declination in the ICRF (the GCRS axes; J2000-based catalogues). |
| `"mean-equator-j2000"` | Mean equator and equinox of J2000.0 (the dynamical "J2000" or EME2000 frame): the ICRF turned by the frame bias, about 23 mas. |
| `"mean-ecliptic-j2000"` | Ecliptic longitude and latitude from the mean equinox of J2000.0 (IAU 2006 ecliptic), the frame of most heliocentric tables. |

In the equatorial frames `longitude` is the right ascension and `latitude`
the declination:

```pycon
>>> eq = eph.position("mars", t, frame="true-equator-of-date")
>>> round(math.degrees(eq.longitude) / 15, 6), round(math.degrees(eq.latitude), 6)
(10.315226, 11.714115)
```

```pycon
>>> j2000 = eph.position("mars", t, frame="mean-equator-j2000")
>>> round(math.degrees(j2000.longitude) / 15, 6), round(math.degrees(j2000.latitude), 6)
(10.292559, 11.841343)
```

## Centres

`center` chooses where the body is seen from:

| `center` | Seen from |
|----------|-----------|
| `"geocentric"` (default) | The centre of the Earth. |
| `"topocentric"` | A place on the Earth: geodetic `latitude`, east `longitude` (radians) and `height` (metres, WGS 84). |
| `"heliocentric"` | The centre of the Sun. |
| `"barycentric"` | The solar-system barycentre. |

The corrections are those of an observer at the centre: light-time to it,
and aberration with its barycentric velocity (for a place on the Earth,
the Earth's velocity plus the diurnal rotation; the barycentre does not
move, so it has no aberration). Gravitational deflection by the Sun is
applied only from the Earth. Every frame applies to every centre; the
frames of date use the precession and nutation at `t`. `"earth"` is a body
for the heliocentric and barycentric centres:

```pycon
>>> earth = eph.position("earth", t, center="heliocentric", frame="mean-ecliptic-j2000")
>>> round(math.degrees(earth.longitude), 6), round(earth.distance, 6)
(270.013367, 1.016231)
```

The topocentric Moon differs from the geocentric one by up to about 1°,
the lunar parallax. Here, seen from Greenwich:

```pycon
>>> greenwich = dict(latitude=math.radians(51.4779), longitude=math.radians(-0.0015), height=46)
>>> topo = eph.position("moon", t, center="topocentric", **greenwich)
>>> geo = eph.position("moon", t)
>>> round(math.degrees(topo.longitude - geo.longitude) * 60, 1)
-43.3
```

The place on the Earth comes from the Earth's rotation (apparent sidereal
time from UT1); polar motion is left out, which moves the place by up to
about 15 m and the topocentric Moon by up to about 6 mas. `latitude`,
`longitude` and `height` broadcast with the times.

## Corrections

The apparent position (the default) applies three corrections, each in a
documented step: light-time, gravitational deflection of light by the Sun,
and aberration. `corrections` takes a preset or a `Corrections` object:

| `corrections` | light-time | deflection | aberration |
|---------------|:---:|:---:|:---:|
| `"apparent"` (default) | yes | yes | yes |
| `"astrometric"` | yes | | |
| `"geometric"` | | | |

```pycon
>>> geo = eph.position("mars", t, corrections="geometric")
>>> round(math.degrees(mars.longitude - geo.longitude) * 3600, 3)
-21.832
>>> custom = ephetron.Corrections(light_time=True, deflection=False, aberration=True)
>>> p = eph.position("mars", t, corrections=custom)
```

## Speeds and retrograde motion

The speeds are rates of change in the chosen frame, per day. A negative
longitude speed means the body is retrograde:

```pycon
>>> mercury = eph.position("mercury", ts.utc(2025, 3, 20))
>>> round(math.degrees(mercury.longitude_speed), 4)
-0.5898
```

Arrays of times make it easy to find events. Here are the dates in 2025
when Mercury turned retrograde (at 0h UTC its speed had just changed sign
from positive to negative):

```pycon
>>> jan1 = ts.utc(2025, 1, 1)
>>> days = ephetron.Time(jan1.jd1 + np.arange(365), scale="utc")
>>> speed = eph.position("mercury", days).longitude_speed
>>> turned = np.flatnonzero((speed[:-1] > 0) & (speed[1:] <= 0)) + 1
>>> cal = ts.utc_to_calendar(days)
>>> [f"{cal.month[i]:02d}-{cal.day[i]:02d}" for i in turned]
['03-16', '07-19', '11-10']
```

## Distance

Distances are au. For light-time corrected positions the distance is the
distance the light travelled.

```pycon
>>> moon = eph.position("moon", t)
>>> round(moon.distance * 149_597_870.7)
365015
```

## Planet centres

The JPL DE kernels give each outer planet's **system barycentre** (the
centre of mass of the planet and its moons), within 0.07″ of the planet's
centre as seen from the Earth. This is the default. To use the planets'
centres, pass `planet_center="body"` and load a JPL satellite kernel (for
example `jup365.bsp` for Jupiter) after DE440s:
`Ephemeris(["de440s.bsp", "path/to/jup365.bsp"], planet_center="body")`.
Without one, the library raises `KernelError` instead of falling back to
the barycentre:

```pycon
>>> centres = ephetron.Ephemeris("de440s.bsp", planet_center="body")
>>> centres.position("jupiter", t)
Traceback (most recent call last):
  ...
ephetron.KernelError: kernel has no segment for target 599 relative to center 0
```

## Dates outside the kernel

DE440s covers 1849 to 2150. Dates outside raise:

```pycon
>>> eph.position("sun", ephetron.Time.from_calendar(2200, 1, 1, scale="tt"))
Traceback (most recent call last):
  ...
ephetron.KernelError: time 6311390399.999799 s past J2000 TDB is outside the kernel's coverage for target 399 relative to center 0
```

For a longer span use DE440 (1550–2650): pass its path, or several kernels
(later ones take precedence where they overlap).

## Stars

`Ephemeris.star_position(star, t)` gives the place of a star from its
catalogue data: proper motion, parallax and radial velocity, then
deflection and aberration. `Star.spica()` is Spica from the Hipparcos new
reduction (van Leeuwen 2007):

```pycon
>>> spica = eph.star_position(ephetron.Star.spica(), t)
>>> round(math.degrees(spica.longitude), 6)
204.1997
```

Other stars are given by their catalogue data: ICRS position (radians),
proper motions (radians per Julian year), parallax (arcseconds), radial
velocity (km/s) and epoch (default J1991.25, the Hipparcos epoch). The
values below are for illustration:

```pycon
>>> mas = math.radians(1 / 3_600_000)
>>> regulus = ephetron.Star(
...     "Regulus",
...     ra=math.radians(152.09296244),
...     dec=math.radians(11.96720878),
...     pm_ra_cos_dec=-248.73 * mas,
...     pm_dec=5.59 * mas,
...     parallax=0.04109,
... )
>>> round(math.degrees(eph.star_position(regulus, t).longitude), 4)
150.1805
```

## Barycentric states

For other bodies in a kernel, `barycentric_state(naif_id, et)` gives the
raw barycentric position (km) and velocity (km/s) at TDB seconds past
J2000:

```pycon
>>> position, velocity = eph.barycentric_state(399, 0.0)
>>> round(math.hypot(*position) / 149_597_870.7, 6)
0.981892
```

Next: [Lunar points and ayanamsas](sidereal.md).
