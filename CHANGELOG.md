# Changelog

All notable changes. The Rust crate, the Python package and the npm package
share one version number. A change to numeric output beyond the documented
tolerance is listed with its size.

## 0.1.1 (2026-12-11)

First stable release, on crates.io, PyPI and npm with one version. (0.1.0
is skipped: that version number cannot be used on PyPI.)

- Kernel subsets: `Spk::subset` (Rust), `SpkKernel.subset` and
  `ephetron.kernels.subset` (Python) and the `ephetron-kernel` command-line
  tool (`crates/kernel-tools`) write a kernel with fewer bodies and a
  shorter span. Records are copied unchanged, so results equal the
  original's. DE440s cut to 1899–2101 (every date 1900–2100) is 22.1 MB
  (32.7 MB in full).
- JavaScript: the npm package `ephetron`, the core compiled to
  WebAssembly, for Node 22+ and browsers, with TypeScript types. Same API as
  Python with JavaScript names (`siderealPosition`), options objects and
  `Float64Array` batches; kernels are given as bytes (no network access).
  Checked in CI against the Horizons fixtures with DE440s and with the web
  subset, and against the native core (most values bit-identical; tolerances
  in docs/accuracy.md). See docs/javascript.md.
- Houses: a regression fixture (`fixtures/regression/houses.csv`, every
  system on a grid of sidereal times and latitudes up to ±75°) checked by
  the Rust, Python and JavaScript tests. House results are unchanged from
  0.1.0-alpha.1.
- Docs: the KP ayanamsa in `"krishnamurti"` is the *Krishnamurti
  Padhdhati* definition; docs/sidereal.md notes that some KP software uses
  a value about 72″ smaller, and how to match it. Ayanamsa values are
  unchanged from 0.1.0-alpha.1.

## 0.1.0-alpha.1 (Python `0.1.0a1`)

First preview release. The 0.1 API is frozen (additions only within 0.1.x);
reference values for the KP ayanamsas and textbook house examples are still
being checked, so numbers may change before 0.1.0.

- Time scales UTC, TAI, TT, TDB, UT1 with the leap-second table; ΔT from a
  named, versioned model; Julian and Gregorian calendars; Earth rotation
  angle, GMST and GAST (IAU 2006/2000A).
- JPL SPK kernel reader; DE440s downloaded on first use and checked against
  a pinned SHA-256 (Python).
- Apparent, astrometric and geometric positions of the Sun, Moon and
  Mercury–Pluto in ecliptic and equatorial frames of date and the ICRF, with
  daily speeds; Spica's apparent place. Within 0.01″ of JPL Horizons.
- Mean and true lunar nodes; mean and osculating lunar apogee.
- Ayanamsas: Lahiri (23°15′00.658″ from the true equinox on 1956-03-21),
  Krishnamurti, New KP, Raman, Fagan-Bradley, Yukteshwar, True Chitra, and
  user definitions (precessing, linear, quadratic, star, or a Python callable).
- Houses: Placidus, Koch, Porphyry, Regiomontanus, Campanus, Equal, Whole
  sign; Ascendant, Midheaven, ARMC, Vertex.
- Rise, set and meridian transits with limb, refraction and horizon options;
  topocentric altitude and azimuth; the equation of time.
