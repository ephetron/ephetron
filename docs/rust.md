# Rust

The `ephetron` crate is the core that every language package calls. It has
no dependencies. The API reference is in the crate documentation
(`cargo doc --open`); this page shows the main calls. Every example here
runs as a test.

```toml
[dependencies]
ephetron = "0.1"
```

The crate does not download kernels. Fetch `de440s.bsp` from
<https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/> (or let
the Python package's `ephetron.download()` do it, with hash checking) and
open it by path.

## An ephemeris

```rust
# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let Some(path) = ephetron::doc_kernel() else { return Ok(()) };
use std::sync::Arc;

use ephetron::{Body, CalendarDate, Center, Corrections, Ephemeris, Frame, Observer, Spk, TimeScales};

let kernel = Arc::new(Spk::open(path)?);
let eph = Ephemeris::new(vec![kernel], TimeScales::new());

let t = eph.time_scales().utc(CalendarDate::new(2025, 6, 21), 12, 0, 0.0)?;
let mars = eph.position(Body::Mars, t, Corrections::APPARENT, Frame::TrueEclipticOfDate)?;
assert!((mars.longitude.to_degrees() - 152.33008).abs() < 1e-5);

// Right ascension and declination of date, without corrections.
let geometric = eph.position(Body::Mars, t, Corrections::GEOMETRIC, Frame::TrueEquatorOfDate)?;
assert!(geometric.latitude > 0.0);

// Seen from the Sun, in the ecliptic of J2000.0; or from a place on the Earth.
let earth = eph.position_from(Body::Earth, t, &Center::Heliocentric, Corrections::APPARENT, Frame::MeanEclipticJ2000)?;
assert!((earth.longitude.to_degrees() - 270.0).abs() < 0.1);
let greenwich = Observer { latitude: 51.4779_f64.to_radians(), longitude: -0.0015_f64.to_radians(), height: 46.0 };
let moon = eph.position_from(Body::Moon, t, &Center::Topocentric(greenwich), Corrections::APPARENT, Frame::TrueEclipticOfDate)?;
assert!(moon.distance < eph.position(Body::Moon, t, Corrections::APPARENT, Frame::TrueEclipticOfDate)?.distance);
# Ok(())
# }
```

`Ephemeris` is cheap to clone (kernels are shared through `Arc`) and is
`Send + Sync`. Several kernels can be given; where they overlap, the later
one is used.

## Time

A `Time` is a `JulianDate` (two parts) in a `Scale`. UTC instants come from
a `TimeScales`, which holds the leap seconds; the other scales can be built
from a calendar date directly:

```rust
use ephetron::{Calendar, CalendarDate, JulianDate, Scale, Time, TimeError, TimeScales};

let ts = TimeScales::new();
let utc = ts.utc(CalendarDate::new(2016, 12, 31), 23, 59, 60.5)?; // a leap second
let tai = ts.convert(utc, Scale::Tai)?;
assert_eq!(tai.scale, Scale::Tai);

// Before 1960 there is no UTC: use UT1 (or TT).
assert!(matches!(
    ts.utc(CalendarDate::new(1900, 1, 1), 0, 0, 0.0),
    Err(TimeError::UtcBefore1960 { .. })
));
let ut1 = Time::from_calendar(Scale::Ut1, Calendar::MIXED_1582, CalendarDate::new(1900, 1, 1), 12, 0, 0.0)?;
assert_eq!(ut1.jd, JulianDate::new(2415021.0, 0.0)?);

let dt = ts.delta_t(ut1)?;
assert_eq!(dt.regime.name(), "reconstructed");
# Ok::<(), TimeError>(())
```

## Houses and rising

```rust
# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let Some(path) = ephetron::doc_kernel() else { return Ok(()) };
# use std::sync::Arc;
# use ephetron::{Spk, TimeScales};
# let eph = ephetron::Ephemeris::new(vec![Arc::new(Spk::open(path)?)], TimeScales::new());
use ephetron::{Body, CalendarDate, EphemerisError, HouseError, HouseSystem, Limb, Observer, RiseSetOptions};

let greenwich = Observer { latitude: 51.4779_f64.to_radians(), longitude: 0.0, height: 0.0 };
let t = eph.time_scales().utc(CalendarDate::new(2025, 6, 21), 12, 0, 0.0)?;

let h = eph.houses(t, &greenwich, HouseSystem::Placidus)?;
assert!((h.midheaven.to_degrees() - 89.94).abs() < 0.01);

// Placidus is undefined beyond the polar circle at this time.
let tromso = Observer { latitude: 69.65_f64.to_radians(), longitude: 18.96_f64.to_radians(), height: 0.0 };
assert!(matches!(
    eph.houses(t, &tromso, HouseSystem::Placidus),
    Err(EphemerisError::Houses(HouseError::PolarLatitude { .. }))
));

let midnight = eph.time_scales().utc(CalendarDate::new(2025, 6, 21), 0, 0, 0.0)?;
let day = eph.rise_transit_set(Body::Sun, midnight, &greenwich, &RiseSetOptions::default())?;
let rise = day.rise.expect("the Sun rises in London");
let (_, hour, minute, _) = eph.time_scales().utc_to_calendar(rise)?;
assert_eq!((hour, minute), (3, 42));

let mut centre = RiseSetOptions::default();
centre.limb = Limb::Center;
let day = eph.rise_transit_set(Body::Sun, midnight, &tromso, &centre)?;
assert!(day.always_above);
# Ok(())
# }
```

## Lunar points and ayanamsas

```rust
# fn main() -> Result<(), Box<dyn std::error::Error>> {
# let Some(path) = ephetron::doc_kernel() else { return Ok(()) };
# use std::sync::Arc;
# use ephetron::{Spk, TimeScales};
# let eph = ephetron::Ephemeris::new(vec![Arc::new(Spk::open(path)?)], TimeScales::new());
use ephetron::{Ayanamsa, AyanamsaDefinition, CalendarDate, Frame, LunarPoint};

let t = eph.time_scales().utc(CalendarDate::new(2025, 6, 21), 12, 0, 0.0)?;
let node = eph.lunar_point(LunarPoint::MeanNode, t, Frame::TrueEclipticOfDate)?;
assert!(node.longitude_speed < 0.0); // the nodes regress

let lahiri = eph.ayanamsa(&Ayanamsa::lahiri(), t)?;
assert!((lahiri.true_equinox.to_degrees() - 24.213412).abs() < 1e-5);

let mine = Ayanamsa {
    name: "mine".to_owned(),
    definition: AyanamsaDefinition::Precessing { epoch_jd: 2451545.0, value: 23.85_f64.to_radians() },
};
assert!(eph.ayanamsa(&mine, t)?.mean > 23.85_f64.to_radians());
# Ok(())
# }
```

## Errors

Every fallible call returns a `Result`. `EphemerisError` wraps time errors
(`TimeError`), kernel errors (`SpkError`) and house errors (`HouseError`);
all implement `std::error::Error`. Nothing is clamped or approximated
silently.

## Batches

The language packages evaluate arrays through `ephetron::batch::try_map`,
which reports the index of the first element that fails. Rust callers can
use it, or simply iterate.
