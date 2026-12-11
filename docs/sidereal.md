# Lunar points and ayanamsas

```pycon
>>> import math
>>> import numpy as np
>>> import ephetron
>>> eph = ephetron.Ephemeris()
>>> ts = eph.time_scales
>>> t = ts.utc(2025, 6, 21, 12)
```

## Lunar nodes and apogee

`Ephemeris.lunar_point(point, t)` gives a point of the Moon's orbit in the
ecliptic of date (true equinox by default, or
`frame="mean-ecliptic-of-date"`):

| `point` | |
|---------|---|
| `"mean-node"` | Mean ascending node (Simon et al. 1994, as in the IERS Conventions). |
| `"true-node"` | Ascending node of the osculating orbit of the geometric geocentric Moon. |
| `"mean-apogee"` | Mean apogee: the point of the mean orbit opposite the mean perigee, reduced to the ecliptic (latitude up to ±5.15°). |
| `"osculating-apogee"` | Apogee of the osculating orbit, with its latitude and distance a(1 + e). |

```pycon
>>> node = eph.lunar_point("mean-node", t)
>>> round(math.degrees(node.longitude), 4), round(math.degrees(node.longitude_speed), 5)
(352.4163, -0.05294)
>>> true_node = eph.lunar_point("true-node", t)
>>> round(math.degrees(true_node.longitude), 4)
352.1814
>>> apogee = eph.lunar_point("osculating-apogee", t)
>>> round(math.degrees(apogee.longitude), 4), round(apogee.distance * 149_597_870.7)
(243.803, 401784)
```

The nodes have latitude 0 and no distance (`nan`); the descending node is
the ascending node + 180°.

## Ayanamsas

An ayanamsa is the longitude of the sidereal zodiac's origin, measured
from the equinox of date. `Ephemeris.ayanamsa(name, t)` gives it from the
mean and from the true equinox:

```pycon
>>> ay = eph.ayanamsa("lahiri", t)
>>> round(math.degrees(ay.mean), 6), round(math.degrees(ay.true_equinox), 6)
(24.212864, 24.213412)
```

Subtract `true_equinox` from true-ecliptic longitudes (the default frame)
and `mean` from mean-ecliptic longitudes.

The built-in ayanamsas:

| Name | Definition |
|------|------------|
| `"lahiri"` | 23°15′00.658″ from the true equinox on 1956-03-21 0h (Indian Astronomical Ephemeris; the Calendar Reform Committee, 1955, adopted 23°15′00″), carried with IAU 2006 precession. |
| `"krishnamurti"` | Zero on 291-03-23 (Julian), carried with IAU 2006 precession (KP). |
| `"new-kp"` | 22°22′30″ on 1900-04-15 + 50.2388475″ T + 0.000111″ T², T in Julian years (*KP & Astrology Year Book* 2003). |
| `"raman"` | Zero in 397, 50⅓″ a year (B. V. Raman). |
| `"fagan-bradley"` | 24°02′31.36″ at B1950.0, carried with IAU 2006 precession. |
| `"yukteshwar"` | 20°54′36″ at the 1894 vernal equinox, 54″ a year (*The Holy Science*). |
| `"true-chitra"` | Spica's apparent longitude minus 180°. |

```pycon
>>> for name in ("lahiri", "krishnamurti", "raman", "fagan-bradley", "true-chitra"):
...     print(f"{name:14} {math.degrees(eph.ayanamsa(name, t).true_equinox):.6f}")
lahiri         24.213412
krishnamurti   24.136589
raman          22.768974
fagan-bradley  25.096773
true-chitra    24.199700
```

Practitioners of the KP, Raman and Yukteshwar schools differ on their
exact definitions by up to several arcminutes; if yours differs, define it
yourself.

For KP in particular: `"krishnamurti"` follows the definition in
*Krishnamurti Padhdhati* (zero in 291, carried with precession). Some widely
used KP software uses an ayanamsa about 72″ (1.2′) smaller, a constant
offset from 1850 to 2150, so its sidereal longitudes are 72″ larger. That
is enough to change a sub-sub-lord near a boundary. To match such software,
define a `PrecessingAyanamsa` with its value.

## Your own ayanamsa

Four kinds of definition, all angles in radians:

```pycon
>>> mine = ephetron.PrecessingAyanamsa(
...     epoch_jd=2451545.0, value=math.radians(23.85), name="mine"
... )
>>> round(math.degrees(eph.ayanamsa(mine, t).mean), 6)
24.20581
>>> linear = ephetron.LinearAyanamsa(zero_year=285.0, rate=math.radians(50.27 / 3600))
>>> round(math.degrees(eph.ayanamsa(linear, t).mean), 6)
24.303733
>>> quadratic = ephetron.QuadraticAyanamsa(
...     epoch_jd=2415020.5,
...     value=math.radians(22.46),
...     rate=math.radians(50.26 / 3600),
...     acceleration=math.radians(0.000111 / 3600),
... )
>>> round(math.degrees(eph.ayanamsa(quadratic, t).mean), 6)
24.21217
>>> star = ephetron.StarAyanamsa(ephetron.Star.spica(), longitude=math.radians(180))
>>> round(math.degrees(eph.ayanamsa(star, t).true_equinox), 6)
24.1997
```

- `PrecessingAyanamsa`: a value at an epoch (TT Julian date), carried with
  the IAU 2006 general precession. The value is the mean ayanamsa unless
  `equinox="true"`, which takes it from the true equinox (as Lahiri's is).
  The mean value at the epoch is then the value less the nutation in
  longitude there.
- `LinearAyanamsa`: a rate times the Julian years since a zero year.
- `QuadraticAyanamsa`: value + rate·T + acceleration·T², T in Julian years
  from an epoch.
- `StarAyanamsa`: a star held at a sidereal longitude.

A function of the time, returning the mean ayanamsa in radians, works too:

```pycon
>>> def fixed(time):
...     return math.radians(24.0)
>>> round(math.degrees(eph.ayanamsa(fixed, t).mean), 6)
24.0
```

## Sidereal positions

`Ephemeris.sidereal_position(body, t, ayanamsa=...)` subtracts the
ayanamsa from the true-ecliptic longitude and from its speed:

```pycon
>>> moon = eph.sidereal_position("moon", t, ayanamsa="lahiri")
>>> round(math.degrees(moon.longitude), 4), round(math.degrees(moon.longitude_speed), 4)
(11.9111, 14.572)
```

Nakshatras, padas, divisional charts and similar belong in applications;
from the sidereal longitude they are simple arithmetic:

```pycon
>>> nakshatra = int(math.degrees(moon.longitude) // (360 / 27)) + 1
>>> nakshatra
1
```

For sidereal house cusps, subtract the same `true_equinox` value from the
cusps (see [Houses](houses.md)).

Next: [Houses](houses.md).
