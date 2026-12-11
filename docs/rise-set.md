# Rising and setting

Observers are given by geodetic latitude and east longitude (radians) and
height above the WGS 84 ellipsoid (metres).

```pycon
>>> import math
>>> import numpy as np
>>> import ephetron
>>> eph = ephetron.Ephemeris()
>>> ts = eph.time_scales
>>> lat, lon = math.radians(51.4779), math.radians(-0.0015)
```

## Rise, transit and set

`Ephemeris.rise_transit_set(body, start, ...)` finds the events in the 24
hours from `start`. Times come back in the scale of `start`:

```pycon
>>> day = eph.rise_transit_set("sun", ts.utc(2025, 6, 21), latitude=lat, longitude=lon)
>>> def hhmmss(t):
...     c = ts.utc_to_calendar(t)
...     return f"{c.hour:02d}:{c.minute:02d}:{c.second:04.1f}"
>>> hhmmss(day.rise), hhmmss(day.transit), hhmmss(day.set)
('03:42:45.8', '12:01:51.8', '20:20:56.9')
>>> hhmmss(day.lower_transit)
'00:01:45.2'
```

By default an event is when the **upper limb** reaches an apparent altitude
of 0 with standard refraction (Bennett 1982, at 1010 hPa and 10 °C, about
34.5′ at the horizon): the usual definition of sunrise and sunset. Each
part can be changed:

- `limb`: `"upper"` (default), `"center"` or `"lower"`.
- `refraction`: a `Refraction(pressure_hpa, temperature_c)`, or `None` for
  an airless horizon.
- `horizon`: the apparent altitude of the horizon, radians (negative for
  the dip seen from a height). Twilights are the Sun's centre at −6°,
  −12° and −18°, without refraction:

```pycon
>>> civil = eph.rise_transit_set(
...     "sun",
...     ts.utc(2025, 6, 21),
...     latitude=lat,
...     longitude=lon,
...     limb="center",
...     refraction=None,
...     horizon=math.radians(-6),
... )
>>> hhmmss(civil.rise), hhmmss(civil.set)
('02:55:05.3', '21:08:37.2')
```

## Days without a rising or setting

When the body stays up or down all day, the event is `None` and
`always_above` or `always_below` says why:

```pycon
>>> tromso = math.radians(69.65), math.radians(18.96)
>>> midsummer = eph.rise_transit_set(
...     "sun", ts.utc(2025, 6, 21), latitude=tromso[0], longitude=tromso[1]
... )
>>> midsummer.rise, midsummer.always_above
(None, True)
```

The day is searched in 10-minute steps, so a body that grazes the horizon
for less than that can be missed; this does not happen for the Sun and
planets within ±60° latitude.

## Moonrise

The Moon's parallax and changing distance are part of the topocentric
position; there is nothing extra to set:

```pycon
>>> moon = eph.rise_transit_set("moon", ts.utc(2025, 6, 21), latitude=lat, longitude=lon)
>>> hhmmss(moon.rise), hhmmss(moon.set)
('00:34:12.8', '15:53:00.2')
```

## Altitude and azimuth

`Ephemeris.horizontal(body, t, ...)` gives the topocentric azimuth (from
north through east) and altitude, without refraction. Times and places
broadcast:

```pycon
>>> hours = ts.utc(2025, 6, 21, np.arange(0, 24, 6))
>>> sky = eph.horizontal("sun", hours, latitude=lat, longitude=lon)
>>> np.degrees(sky.altitude).round(2)
array([-15.09,  17.86,  61.96,  18.42])
>>> np.degrees(sky.azimuth).round(2)
array([359.58,  74.56, 179.09, 284.76])
```

To compare with an observed altitude, add the refraction:

```pycon
>>> from ephetron.riseset import refraction
>>> round(math.degrees(refraction(math.radians(10.0))) * 60, 3)
5.392
```

## Equation of time

Apparent minus mean solar time, as an angle (multiply radians by 720/π
for minutes):

```pycon
>>> eot = eph.equation_of_time(ts.utc(2025, 11, 3))
>>> round(eot * 720 / math.pi, 3)
16.434
```

Next: [Kernels](kernels.md).
