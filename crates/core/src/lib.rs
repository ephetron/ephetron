//! Ephetron: a high-precision ephemeris library.
//!
//! Planetary positions, time scales, ayanamsas, house cusps and rise/set
//! times, computed from public-domain NASA JPL ephemerides.
//!
//! This crate is the shared core. Language bindings (Python, JavaScript,
//! C) call it and add nothing to the numerics.
//!
//! # Example
//!
//! The apparent position of the Sun at the March equinox of 2024, from the
//! JPL DE440s kernel (download `de440s.bsp` from NASA's NAIF server; the
//! Python package's `ephetron.download()` stores a verified copy):
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let Some(path) = ephetron::doc_kernel() else { return Ok(()) };
//! use std::sync::Arc;
//!
//! use ephetron::{Body, CalendarDate, Corrections, Ephemeris, Frame, Spk, TimeScales};
//!
//! let kernel = Spk::open(path)?; // path to de440s.bsp
//! let eph = Ephemeris::new(vec![Arc::new(kernel)], TimeScales::new());
//!
//! let t = eph.time_scales().utc(CalendarDate::new(2024, 3, 20), 3, 6, 0.0)?;
//! let sun = eph.position(Body::Sun, t, Corrections::APPARENT, Frame::TrueEclipticOfDate)?;
//! // The equinox is the moment the longitude passes 0°.
//! let lon = sun.longitude.to_degrees();
//! assert!(lon < 0.01 || lon > 359.99);
//! # Ok(())
//! # }
//! ```
//!
//! # Conventions
//!
//! - Angles are radians; distances are au; speeds are per day.
//! - Instants are [`Time`] values: a two-part Julian date in a time scale.
//!   Conversions between scales go through an explicit [`TimeScales`]
//!   (leap seconds, ΔT, TDB), never global state.
//! - Errors are values: out-of-range dates, missing kernel coverage and
//!   undefined house cusps are reported, never silently approximated.
//!
//! The types used most are re-exported here; the modules hold the rest.

pub mod astrometry;
pub mod ayanamsa;
pub mod batch;
pub mod earth;
pub mod ephemeris;
pub mod houses;
pub mod lunar;
pub mod riseset;
pub mod spk;
pub mod stars;
pub mod time;

pub use ayanamsa::{Ayanamsa, AyanamsaDefinition, AyanamsaValue};
pub use earth::NutationModel;
pub use ephemeris::{
    Body, Center, Corrections, Ephemeris, EphemerisError, EphemerisReport, Frame, PlanetCenter,
    Position,
};
pub use houses::{HouseError, HouseSystem, Houses};
pub use lunar::LunarPoint;
pub use riseset::{Horizontal, Limb, Observer, Refraction, RiseSetOptions, RiseTransitSet};
pub use spk::{Spk, SpkError};
pub use stars::Star;
pub use time::{
    Calendar, CalendarDate, JulianDate, ModelReport, Scale, Time, TimeError, TimeScales,
};

/// The library version, as published.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// The DE440s kernel for the documentation examples, or `None` to skip an
/// example that needs it.
///
/// Looks for `EPHETRON_DE440S`, then `de440s.bsp` in the directory the
/// Python package downloads to (`EPHETRON_DATA_DIR`, or the user cache
/// directory). With `EPHETRON_REQUIRE_KERNELS=1` (set in CI) a missing
/// kernel panics instead, so no example is skipped there.
#[doc(hidden)]
#[must_use]
pub fn doc_kernel() -> Option<std::path::PathBuf> {
    use std::env::var_os;
    use std::path::PathBuf;
    // As Python's Path.home() and Path.expanduser().
    let home = || {
        var_os(if cfg!(target_os = "windows") {
            "USERPROFILE"
        } else {
            "HOME"
        })
        .map(PathBuf::from)
    };
    let dir = || -> Option<PathBuf> {
        if let Some(d) = var_os("EPHETRON_DATA_DIR") {
            let d = PathBuf::from(d);
            return match d.strip_prefix("~") {
                Ok(rest) => Some(home()?.join(rest)),
                Err(_) => Some(d),
            };
        }
        let home = home()?;
        Some(if cfg!(target_os = "windows") {
            var_os("LOCALAPPDATA")
                .map_or_else(|| home.join("AppData").join("Local"), PathBuf::from)
                .join("ephetron")
                .join("Cache")
        } else if cfg!(target_os = "macos") {
            home.join("Library").join("Caches").join("ephetron")
        } else {
            var_os("XDG_CACHE_HOME")
                .map_or_else(|| home.join(".cache"), PathBuf::from)
                .join("ephetron")
        })
    };
    let path = var_os("EPHETRON_DE440S")
        .map(PathBuf::from)
        .or_else(|| dir().map(|d| d.join("de440s.bsp")))
        .filter(|p| p.is_file());
    let required = var_os("EPHETRON_REQUIRE_KERNELS").is_some_and(|v| v == "1");
    assert!(
        path.is_some() || !required,
        "EPHETRON_REQUIRE_KERNELS=1 but de440s.bsp was not found"
    );
    path
}

/// The Rust guide's examples, run as doctests.
#[cfg(doctest)]
#[doc = include_str!("../../../docs/rust.md")]
struct RustGuide;

/// Getting started's Rust examples, run as doctests (its pycon and js
/// examples run in the Python and npm tests).
#[cfg(doctest)]
#[doc = include_str!("../../../docs/getting-started.md")]
struct GettingStarted;

/// The README's Rust example, compiled as a doctest (`no_run`: it opens a
/// kernel by relative path).
#[cfg(doctest)]
#[doc = include_str!("../../../README.md")]
struct Readme;

#[cfg(test)]
mod tests {
    use super::VERSION;

    #[test]
    fn version_is_set() {
        assert_ne!(VERSION, "");
    }
}
