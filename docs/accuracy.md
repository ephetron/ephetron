# Models and accuracy

Every model is named, and `describe()` reports the ones in use:

```pycon
>>> import ephetron
>>> report = ephetron.Ephemeris().describe()
>>> report.time.precession
'IAU 2006 (P03)'
>>> report.time.tdb
'Fairhead & Bretagnon (1990), geocentric'
```

## Models

| Quantity | Model |
|----------|-------|
| Planetary and lunar ephemeris | JPL DE440s by default; DE440 or other SPK kernels can be loaded. Mars to Pluto are the system barycentres unless satellite kernels are loaded. |
| Time scales | IERS leap-second table; TT = TAI + 32.184 s; TDB − TT from Fairhead & Bretagnon (1990). |
| ΔT | Measured from 1955: USNO half-yearly values to 1962, then the IERS EOP 20 C04 series to its latest value (about a month before the table was built), then USNO's latest observations and predictions; Stephenson, Morrison & Hohenkerk (2016) with its 2020 addendum from −720 to 1955; their long-term parabola before; a documented continuation after the predictions. Espenak & Meeus (2006), constants and tables as alternatives. |
| Precession, frame bias | IAU 2006 (Capitaine et al. 2003). |
| Nutation | IAU 2000A with the IAU 2006 adjustments, or IAU 2000B. |
| Sidereal time | Earth rotation angle (IAU 2000); GMST (IAU 2006); GAST as ERA minus the equation of the origins. |
| Apparent place | Iterated light-time, gravitational deflection by the Sun, relativistic aberration, then frame bias, precession and nutation (*Explanatory Supplement*, 3rd ed., §7.2). |
| Other centres | Topocentric: the place on WGS 84 turned by the apparent sidereal time (no polar motion), with the diurnal velocity in the aberration. Heliocentric and barycentric: light-time to the centre and aberration with its barycentric velocity; no deflection. |
| Stars | Space motion and parallax from Hipparcos-style catalogue data, then deflection and aberration. Spica from the Hipparcos new reduction (van Leeuwen 2007). |
| Lunar nodes and apogee | Mean elements of Simon et al. (1994); true node and osculating apogee from the osculating orbit of the geometric geocentric Moon. |
| Houses | Intersections of the house circles with the ecliptic, from LAST and the true obliquity. |
| Rising and setting | Topocentric apparent place on WGS 84; Bennett (1982) refraction. |

The IAU routines are ported from ERFA (BSD-3 licence), not SOFA.

## Validation

Reference values are committed to the repository and checked by the test
suite in Rust, Python and JavaScript.

| Quantity | Checked against | Agreement |
|----------|-----------------|-----------|
| Planet ICRF positions | JPL Horizons; an independent `jplephem` + `pyerfa` computation | ≤ 0.01 mas; ≤ 1 µas |
| Moon ICRF positions | JPL Horizons (DE441 vs our DE440s); independent computation | ≤ 6 mas; ≤ 20 µas |
| Apparent declination | JPL Horizons | ≤ 1.5 mas |
| Heliocentric and barycentric positions | JPL Horizons, geometric and with light-time and aberration | Planets ≤ 0.01 mas, Moon ≤ 0.02 mas |
| Topocentric positions (two sites, 1980–2025) | JPL Horizons, light-time and aberration | Sun and planets ≤ 0.02 mas; Moon ≤ 6 mas (Horizons includes polar motion) |
| Spica apparent place | ERFA's star pipeline | ≤ 1 µas |
| Sidereal time, time scales | ERFA | to rounding |
| TDB − UTC | JPL Horizons | ≤ 9.9 µs (Horizons' stated truncation) |
| Built-in ΔT | Measured values in `fixtures/delta_t/measured.csv`: IERS EOP 20 C04 from 1962, USNO half-yearly 1955–1961 | ≤ 1.6 ms from 1962 (the 5-day sampling; ≤ 0.85 ms outside a few days of 1983–1989); USNO values reproduced |
| House cusps | Classical spherical-trigonometry formulas | ≤ 1e-12 rad, ±60° latitude |
| House cusps (all languages) | Regression fixture `fixtures/regression/houses.csv`, ±75° latitude | ≤ 1e-12 rad |
| Rise and set | JPL Horizons altitude at our event times | ≤ 0.35″ altitude, ≤ 0.06 s |
| Equation of time | Meeus, *Astronomical Algorithms*, example 28.a | ≤ 0.5 s |

Horizons gives apparent right ascension from its own (IAU 1976/1980-based)
equinox, which its documentation places 53 mas from the IAU 2006/2000A
equinox used here; comparisons of apparent right ascension allow for that
offset.

## Limits

- **Dates.** DE440s covers 1849–2150. UTC exists from 1960 and is known up
  to the leap-second table's expiry. The built-in ΔT is observed from 1955
  and reconstructed from historical records back to −720; outside that it
  is extrapolated, and those values raise unless allowed.
- **Polar motion** is neglected: it moves the zenith by at most about
  0.3″, which shifts a rising time by at most about 0.02 s at ±60°.
- **Planet centres.** The default barycentres differ from the planets'
  centres by up to 0.07″ (Jupiter, Pluto).
- **Rising and setting** are searched in 10-minute steps; very brief
  appearances above or below the horizon can be missed at high latitudes.
- **Placidus and Koch** are undefined beyond about ±66° latitude and raise
  `HouseError` there.

Results are identical on one platform for the same inputs, kernel and
library version. Between platforms they can differ in the last bits of a
double, far below the accuracies above. The JavaScript package (WebAssembly)
is checked in CI against the native core on a grid of about 40,000 values:
most are bit-identical, and the tolerances are

| Quantity | Tolerance | Largest measured |
| --- | --- | --- |
| Angles | 1e-13 rad (0.02 µas) | 5e-15 rad |
| Distances | 1e-13 au (1.5 cm) | 7e-15 au |
| Speeds (differences over ±1 minute) | 1e-10 per day | 1e-11 per day |
| Rise, transit and set times | 1e-9 day (86 µs) | 5e-15 day |
| Time scales, ΔT, sidereal time | 1e-12 | 0 |
