//! Ephetron: a high-precision ephemeris library.
//!
//! Planetary positions, time scales, ayanamsas, house cusps and rise/set
//! times, computed from public-domain NASA JPL ephemerides.
//!
//! This crate is the shared core. Language bindings (Python, JavaScript,
//! C) call it and add nothing to the numerics.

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

/// The library version, as published.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod tests {
    use super::VERSION;

    #[test]
    fn version_is_set() {
        assert_ne!(VERSION, "");
    }
}
