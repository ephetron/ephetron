//! Earth orientation: fundamental arguments, nutation, and (with
//! precession) the Earth's rotation angle and sidereal time.
//!
//! Angles are in radians. Dates are TT unless stated otherwise.

pub mod cio;
mod cio_tables;
pub mod fundamental;
pub mod matrix;
pub mod nutation;
mod nutation_tables;
pub mod precession;
pub mod sidereal;

pub use matrix::Matrix3;

pub use nutation::{Nutation, NutationModel};

/// Constants as defined by ERFA (`erfam.h`), so that ported routines parse
/// the same decimal text to the same doubles.
pub(crate) mod consts {
    /// 2π (ERFA's literal 6.283185307179586476925287 is this same double).
    pub const D2PI: f64 = std::f64::consts::TAU;
    /// Arcseconds to radians.
    pub const DAS2R: f64 = 4.848136811095359935899141e-6;
    /// Milliarcseconds to radians.
    pub const DMAS2R: f64 = DAS2R / 1e3;
    /// Arcseconds in a full circle.
    pub const TURNAS: f64 = 1296000.0;
    /// Days per Julian century.
    pub const DJC: f64 = 36525.0;
    /// Reference epoch J2000.0, Julian date.
    pub const DJ00: f64 = 2451545.0;
}

/// Julian centuries of TT since J2000.0, as the IAU models use it.
#[must_use]
pub fn centuries_since_j2000(tt: crate::time::JulianDate) -> f64 {
    ((tt.jd1() - consts::DJ00) + tt.jd2()) / consts::DJC
}
