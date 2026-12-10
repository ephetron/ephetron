//! TDB − TT: the periodic difference between Barycentric Dynamical Time
//! and Terrestrial Time.
//!
//! Derived from ERFA (BSD-3-Clause; see LICENSE-ERFA) routines `eraDtdb`,
//! `eraTttdb` and `eraTdbtt`.
//!
//! Model: the full series of L. Fairhead & P. Bretagnon, *Astron.
//! Astrophys.* 229, 240–247 (1990), with the adjustments for JPL planetary
//! masses; topocentric terms from T. D. Moyer, *Cel. Mech.* 23, 33 (1981)
//! and C. A. Murray, *Vectorial Astrometry* (1983), with fundamental
//! arguments from Simon et al., *Astron. Astrophys.* 282, 663 (1994). TDB is
//! defined by IAU 2006 Resolution B3. Over 1950–2050 the series agrees with
//! numerical integration (JPL DE405) to ±3 ns. Numeric literals are
//! written as in ERFA, to ease comparison. The main term is annual, with
//! an amplitude of 1.66 ms.

use std::f64::consts::TAU;

use super::julian::{J2000, JulianDate};
use super::tdb_table::FAIRHD;

/// Days in a Julian millennium.
const DAYS_PER_JULIAN_MILLENNIUM: f64 = 365_250.0;
/// Degrees to radians, ERFA's `ERFA_DD2R`.
const DEG_TO_RAD: f64 = 1.745329251994329576923691e-2;

/// The model for TDB − TT.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum TdbModel {
    /// Fairhead & Bretagnon (1990), full series, at the geocentre.
    #[default]
    FairheadBretagnon1990,
}

impl TdbModel {
    /// A one-line description of the model.
    #[must_use]
    pub fn describe(self) -> &'static str {
        match self {
            TdbModel::FairheadBretagnon1990 => "Fairhead & Bretagnon (1990), geocentric",
        }
    }

    /// TDB − TT in seconds at the geocentre, for a date in TT (or TDB; the
    /// difference has no practical effect).
    #[must_use]
    pub fn tdb_minus_tt(self, date: JulianDate) -> f64 {
        match self {
            TdbModel::FairheadBretagnon1990 => tdb_minus_tt(date, 0.0, 0.0, 0.0, 0.0),
        }
    }
}

/// TDB − TT in seconds for an observer on the Earth.
///
/// - `date`: TDB (TT can be used with no practical effect).
/// - `ut`: UT1 as a fraction of a day (only the topocentric terms use it).
/// - `elong`: the observer's east longitude, radians.
/// - `u`: the observer's distance from the Earth's spin axis, km.
/// - `v`: the observer's distance north of the equatorial plane, km.
///
/// With `u = v = 0` this is the geocentric Fairhead & Bretagnon value.
#[must_use]
pub fn tdb_minus_tt(date: JulianDate, ut: f64, elong: f64, u: f64, v: f64) -> f64 {
    // Time since J2000.0 in Julian millennia.
    let t = ((date.jd1() - J2000) + date.jd2()) / DAYS_PER_JULIAN_MILLENNIUM;

    // Topocentric terms. Local solar time in radians.
    let tsol = (ut % 1.0) * TAU + elong;
    // Fundamental arguments (Simon et al. 1994); w combines the time
    // argument with the conversion from arcseconds to degrees.
    let w = t / 3600.0;
    let elsun = (280.46645683 + 1296027711.03429 * w) % 360.0 * DEG_TO_RAD;
    let emsun = (357.52910918 + 1295965810.481 * w) % 360.0 * DEG_TO_RAD;
    let d = (297.85019547 + 16029616012.090 * w) % 360.0 * DEG_TO_RAD;
    let elj = (34.35151874 + 109306899.89453 * w) % 360.0 * DEG_TO_RAD;
    let els = (50.07744430 + 44046398.47038 * w) % 360.0 * DEG_TO_RAD;
    let wt = 0.00029e-10 * u * (tsol + elsun - els).sin()
        + 0.00100e-10 * u * (tsol - 2.0 * emsun).sin()
        + 0.00133e-10 * u * (tsol - d).sin()
        + 0.00133e-10 * u * (tsol + elsun - elj).sin()
        - 0.00229e-10 * u * (tsol + 2.0 * elsun + emsun).sin()
        - 0.02200e-10 * v * (elsun + emsun).cos()
        + 0.05312e-10 * u * (tsol - emsun).sin()
        - 0.13677e-10 * u * (tsol + 2.0 * elsun).sin()
        - 1.31840e-10 * v * elsun.cos()
        + 3.17679e-10 * u * tsol.sin();

    // Fairhead & Bretagnon series, summed smallest terms first as in ERFA.
    let sum = |rows: std::ops::RangeInclusive<usize>| {
        rows.rev().fold(0.0, |acc, j| {
            let [a, f, p] = FAIRHD[j];
            acc + a * (f * t + p).sin()
        })
    };
    let w0 = sum(0..=473);
    let w1 = sum(474..=678);
    let w2 = sum(679..=763);
    let w3 = sum(764..=783);
    let w4 = sum(784..=786);
    let wf = t * (t * (t * (t * w4 + w3) + w2) + w1) + w0;

    // Adjustments to use JPL planetary masses instead of IAU.
    let wj = 0.00065e-6 * (6069.776754 * t + 4.021194).sin()
        + 0.00033e-6 * (213.299095 * t + 5.543132).sin()
        + (-0.00196e-6 * (6208.294251 * t + 5.696701).sin())
        + (-0.00173e-6 * (74.781599 * t + 2.435900).sin())
        + 0.03638e-6 * t * t;

    wt + wf + wj
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn erfa_test_value() {
        // ERFA t_erfa_c.c, t_dtdb: date 2448939.5 + 0.123, ut 0.76543,
        // elong 5.0123, u 5525.242, v 3190.0 → -0.1280368005936998991e-2 s
        // (tolerance 1e-15).
        let date = JulianDate::new(2_448_939.5, 0.123).unwrap();
        let dt = tdb_minus_tt(date, 0.76543, 5.0123, 5525.242, 3190.0);
        assert!((dt - -0.1280368005936998991e-2).abs() < 1e-15, "{dt}");
    }

    #[test]
    fn geocentric_size() {
        // The annual term dominates: |TDB − TT| < 1.7 ms near the present.
        for k in 0..400 {
            let date = JulianDate::new(J2000, f64::from(k) * 9.13).unwrap();
            assert!(TdbModel::FairheadBretagnon1990.tdb_minus_tt(date).abs() < 1.7e-3);
        }
    }
}
