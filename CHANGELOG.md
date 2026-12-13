# Changelog

All notable changes. The Rust crate, the Python package and the npm package
share one version number. A change to numeric output beyond the documented
tolerance is listed with its size.

## 0.2.0 (2026-12-13)

- **Changed defaults, so future dates work out of the box.** Extrapolated
  ΔT (after USNO's predictions, about a year past the table's build, and
  before −720) is now used by default and reported with regime
  `extrapolated`; UTC after the leap-second table's expiry now assumes no
  new leap seconds. Both used to raise. The strict behaviour stays
  available: `delta_t_extrapolation=False` and `utc_beyond_table="error"`
  (Python), `deltaTExtrapolation: false` and `utcBeyondTable: "error"`
  (JavaScript), `DeltaTPolicy::Strict` and `UtcPolicy::Strict` (Rust; the
  `Default` of both enums changed). No value changes; calls that raised
  now return.

- Positions from other centres: topocentric (a place on the Earth, WGS 84,
  with the diurnal aberration), heliocentric and barycentric.
  `Ephemeris::position_from` with `Center` (Rust); `center=`, `latitude=`,
  `longitude=`, `height=` in Python's `Ephemeris.position`; `center`,
  `latitude`, `longitude`, `height` options in JavaScript. The Earth is a
  body (`Body::Earth`, `"earth"`) for the heliocentric and barycentric
  centres. Checked against JPL Horizons (fixture
  `fixtures/horizons/positions/centers.json`): planets within 0.01 mas,
  the Moon within 0.02 mas from the Sun and barycentre and 6 mas
  topocentric (Horizons includes polar motion, which is left out here).
- Frames: the mean equator and the mean ecliptic of J2000.0
  (`"mean-equator-j2000"`, `"mean-ecliptic-j2000"`).
- Geocentric results are unchanged by the new centres. `Body::ALL`,
  `Frame::ALL` and Python's `BodyName` keep their 0.1 members; the new
  names are accepted where they apply (`Frame::J2000` lists the new
  frames).
- ΔT is measured from 1955 instead of 1973 (built-in model
  `ephetron-2026-12-10`; the model name now carries the date of the last
  observed value). 1955.0–1962: the US Naval Observatory's half-yearly
  values; from 1962: the daily IERS EOP 20 C04 series, to its latest value
  (USNO's `finals2000A` now supplies only the weeks after it and the
  predictions); the Morrison et al.
  (2021) spline ends at 1955.0, blended into the measurements over
  1954.0–1955.0. Numeric change: ΔT rises by up to 0.68 s over 1954–1972
  (it was always low there), which moves the Moon by up to 0.37″ and the
  planets by less for instants given in UT1 or UTC; the 0.22 s ramp over
  1972 that joined the spline to the 1973 data is gone. ΔT for 1955–1972
  is now reported as `observed`. After 1973 ΔT moves by up to 6 ms
  (1973–1990, where USNO's series differs from C04; < 1 ms after). The
  documented sampling error is now 1.6 ms (it was 0.85 ms; C04 varies more
  sharply on a few days of 1983–1989). Nothing changes before 1954. Checked against a new
  fixture of measured values, `fixtures/delta_t/measured.csv`.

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
