# Time

## Time scales

A `Time` is an instant in one of five time scales:

| Scale | |
|-------|---|
| `"utc"` | Coordinated Universal Time: civil time, with leap seconds. Defined from 1960. |
| `"tai"` | International Atomic Time. |
| `"tt"`  | Terrestrial Time, TAI + 32.184 s: the time argument of geocentric ephemerides. |
| `"tdb"` | Barycentric Dynamical Time: TT plus a periodic term under 1.7 ms. JPL kernels use it. |
| `"ut1"` | Universal Time, which follows the Earth's rotation. It is what sidereal time, houses and rising and setting depend on. |

A `Time` holds a two-part Julian date: `jd1` is a midnight (it ends in .5)
and `jd2` the fraction of the day. This keeps the full precision of a
double, about 10 ps, for the time of day.

```pycon
>>> import math
>>> import numpy as np
>>> import ephetron
>>> from ephetron import Time, TimeScales
>>> t = Time(2451545.0, scale="tt")
>>> t
Time(jd1=2451544.5, jd2=0.5, scale='tt')
>>> t.jd
2451545.0
```

## Calendar dates

For the scales with 86 400 seconds in every day (TAI, TT, TDB, UT1),
`Time.from_calendar` takes a date and clock time. Dates before 15 October
1582 are in the Julian calendar by default (the "mixed" calendar); pass
`calendar="gregorian"` or `"julian"` for a proleptic calendar. Years are
astronomical: year 0 is 1 BC.

```pycon
>>> Time.from_calendar(2000, 1, 1, 12, scale="tt")
Time(jd1=2451544.5, jd2=0.5, scale='tt')
>>> Time.from_calendar(1582, 10, 4, scale="ut1").jd
2299159.5
>>> Time.from_calendar(1582, 10, 15, scale="ut1").jd
2299160.5
```

## UTC and leap seconds

UTC days can have 86 401 seconds, so UTC times are built by a
`TimeScales`, which holds the leap-second table:

```pycon
>>> ts = TimeScales()
>>> leap = ts.utc(2016, 12, 31, 23, 59, 60.5)
>>> ts.utc_to_calendar(leap)
CalendarDateTime(year=2016, month=12, day=31, hour=23, minute=59, second=60.5)
>>> tai = ts.convert(leap, "tai")
>>> round(ts.convert(ts.utc(2017, 1, 1), "tai").jd2 * 86400 - tai.jd2 * 86400, 6)
0.5
```

UTC is undefined before 1960 and raises `UtcRangeError`:

```pycon
>>> ts.utc(1955, 6, 1)
Traceback (most recent call last):
  ...
ephetron.UtcRangeError: UTC is not defined before 1960-01-01 (requested 1955-06-01); use UT1 or TT for earlier dates
```

The leap-second table expires (IERS publishes when it does). For later
UTC dates, such as future charts, the default assumes that no new leap
seconds are added (CGPM Resolution 4 of 2022 plans to stop them by 2035).
Load a newer `Leap_Second.dat` to stay current, or ask for an error
instead:

```pycon
>>> ts.describe().leap_seconds
'IERS Leap_Second.dat, Bulletin C 72 (July 2026); expires 2027-06-28'
>>> ts.utc(2030, 1, 1)
Time(jd1=2462502.5, jd2=0.0, scale='utc')
>>> TimeScales(utc_beyond_table="error").utc(2030, 1, 1)
Traceback (most recent call last):
  ...
ephetron.UtcRangeError: UTC 2030-01-01 is on or after the leap-second table's expiry 2027-06-28 (IERS Leap_Second.dat, Bulletin C 72 (July 2026)); load a newer table, or opt in to assuming no new leap seconds
```

**Civil times before 1960** (for example historical birth times kept in
Greenwich Mean Time) are UT, so build them in UT1:

```pycon
>>> Time.from_calendar(1900, 1, 1, 12, scale="ut1")
Time(jd1=2415020.5, jd2=0.5, scale='ut1')
```

## Local time

Ephetron does not handle time zones. Convert local times to UTC first, for
example with `datetime`:

```pycon
>>> from datetime import datetime, timedelta, timezone
>>> local = datetime(1990, 7, 15, 14, 30, tzinfo=timezone(timedelta(hours=5, minutes=30)))
>>> u = local.astimezone(timezone.utc)
>>> t = ts.utc(u.year, u.month, u.day, u.hour, u.minute, u.second)
>>> ts.utc_to_calendar(t)
CalendarDateTime(year=1990, month=7, day=15, hour=9, minute=0, second=0.0)
```

## Converting between scales

```pycon
>>> t = ts.utc(2024, 1, 1)
>>> tt = ts.convert(t, "tt")
>>> round((tt.jd2 - t.jd2) * 86400, 3)
69.184
>>> tdb = ts.convert(t, "tdb")
>>> round((tdb.jd2 - tt.jd2) * 86400 * 1e6, 1)
-119.2
```

Every function that takes a `Time` accepts any scale and converts it as
needed.

## ΔT and UT1

UT1 comes from ΔT = TT − UT1. The built-in model uses measurements from
1955 (half-yearly USNO values to 1962, the daily IERS EOP 20 C04 series to
its latest value, USNO's latest observations and predictions after that),
the reconstruction of Stephenson, Morrison and Hohenkerk (2016) with its
2020 addendum from −720 (blended into the measurements over 1954–1955), and
documented extrapolations outside. The C04 series is described by Bizouard
et al. (2019), *J. Geod.* 93, 621–633
([doi:10.1007/s00190-018-1186-3](https://doi.org/10.1007/s00190-018-1186-3)).
Each value says how it was obtained:

```pycon
>>> dt = ts.delta_t(ts.utc(2024, 1, 1))
>>> round(dt.seconds, 2), dt.regime
(69.18, 'observed')
>>> dt = ts.delta_t(Time.from_calendar(1800, 1, 1, scale="tt"))
>>> round(dt.seconds, 1), dt.regime
(18.4, 'reconstructed')
```

Before −720 and after USNO's predictions (about a year past the table's
build) ΔT is extrapolated. Future charts need it, so it is used by default
and labelled `extrapolated`; no one can measure future ΔT, and the guess
may be off by a few seconds within a decade and tens of seconds within a
century (1 s of ΔT moves the Moon by about 0.5″ and the Ascendant by about
15″). Ask for an error instead with `delta_t_extrapolation=False`:

```pycon
>>> far = Time.from_calendar(2100, 1, 1, scale="tt")
>>> dt = ts.delta_t(far)
>>> round(dt.seconds), dt.regime
(86, 'extrapolated')
>>> TimeScales(delta_t_extrapolation=False).delta_t(far)
Traceback (most recent call last):
  ...
ephetron.DeltaTRangeError: ΔT for year 2099.999 would be extrapolated beyond the data of model ephetron-2026-12-10; opt in to ΔT extrapolation, or supply UT1 - UTC or a ΔT value
```

Other choices: `TimeScales(delta_t="espenak-meeus-2006")`, a constant
(`delta_t=69.2`), a `DeltaTTable` of your own, or UT1 − UTC from IERS
(`ut1_minus_utc=0.1`, or an `EopTable` of daily values).

## Sidereal time

```pycon
>>> t = ts.utc(2024, 1, 1)
>>> round(math.degrees(ts.gmst(t)), 6)
100.152652
>>> round(math.degrees(ts.gast(t)), 6)
100.151287
```

The local sidereal time is the Greenwich value plus the east longitude.
`ts.earth_rotation_angle(t)` and `ts.equation_of_equinoxes(t)` give the
Earth rotation angle and GAST − GMST.

## Nutation

The nutation model is a `TimeScales` setting: `"iau2000a"` (the default,
with the IAU 2006 adjustments) or the faster, abridged `"iau2000b"`. The
`ephetron.earth.nutation` function gives the angles themselves.

```pycon
>>> from ephetron.earth import nutation
>>> dpsi, deps = nutation(2451545.0)
>>> round(math.degrees(dpsi) * 3600, 4), round(math.degrees(deps) * 3600, 4)
(-13.932, -5.7694)
```

Next: [Positions](positions.md).
