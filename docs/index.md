# Ephetron documentation

Ephetron computes positions of the Sun, Moon and planets, time scales,
lunar nodes and apogees, ayanamsas, house cusps, and rising and setting
times. It reads NASA JPL ephemerides (DE440s by default) and is validated
against JPL Horizons and independent implementations of the IAU models.

One Rust core does all the calculations; the Python and JavaScript
packages call it. The guide below uses Python; JavaScript users should
start with [the JavaScript guide](javascript.md) and Rust users with
[the Rust guide](rust.md).

## Guide

1. [Getting started](getting-started.md): install, first position, arrays.
2. [Time](time.md): calendars, UTC and leap seconds, UT1 and ΔT, sidereal
   time.
3. [Positions](positions.md): frames, corrections, speeds, stars.
4. [Lunar points and ayanamsas](sidereal.md): nodes, apogee, sidereal
   positions.
5. [Houses](houses.md): house systems, angles, polar latitudes.
6. [Rising and setting](rise-set.md): horizontal coordinates, rise, set,
   transit, the equation of time.
7. [Kernels](kernels.md): downloading, caching and working offline.
8. [Models and accuracy](accuracy.md): what is computed and how it is
   checked.
9. [JavaScript](javascript.md): the npm package, in Node and browsers.
10. [Rust](rust.md): the core crate.

The scripts in [`bindings/python/examples`](../bindings/python/examples)
show complete programs.

## Conventions

- **Angles are radians**, everywhere: arguments and results. Use
  `math.radians` and `math.degrees` (or the NumPy equivalents) at the
  edges of your program.
- **Distances are au**, speeds are per day, and heights are metres.
- **Instants are `Time` objects** in a named time scale (UTC, TAI, TT, TDB,
  UT1). Converting between scales needs models (leap seconds, ΔT); a
  `TimeScales` object holds them, and an `Ephemeris` holds one.
- **Arrays.** Every calculation accepts NumPy arrays of times (and of
  places, where it takes one) and broadcasts them. Scalars in give `float`
  results; arrays in give arrays of the broadcast shape.
- **Errors are raised, never hidden.** Dates outside the kernel, UTC beyond
  the leap-second table, extrapolated ΔT and undefined house cusps raise an
  exception rather than return an approximate value. Each policy can be
  relaxed explicitly.
- **Models are named.** `Ephemeris.describe()` and `TimeScales.describe()`
  report the models and versions that produced a result.

Every example in these pages runs in the test suite, so the outputs shown
are what the library returns.
