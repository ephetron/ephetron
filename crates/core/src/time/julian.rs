//! Two-part Julian dates.
//!
//! A single `f64` Julian date near the present resolves only about 40 µs.
//! Splitting it in two parts, as ERFA does, keeps the full precision of a
//! double for the fraction of the day. Here the split is normalised: `jd1` is
//! the Julian date of a midnight (it always ends in .5) and `jd2` is the
//! fraction of that day, in [0, 1). The fraction then resolves about 10 ps,
//! equal instants have bitwise-equal representations, and the civil day of a
//! date is simply `jd1`.
//!
//! Source for the conventions: *Explanatory Supplement to the Astronomical
//! Almanac*, 3rd ed. (Urban & Seidelmann 2013), §15.

use super::TimeError;

/// Julian date of the J2000.0 epoch, 2000-01-01 12:00 (in any scale).
pub const J2000: f64 = 2_451_545.0;
/// Julian date of the Modified Julian Date zero point, 1858-11-17 00:00.
pub const MJD_ZERO: f64 = 2_400_000.5;
/// Seconds in a day of 86 400 SI seconds.
pub const SECONDS_PER_DAY: f64 = 86_400.0;
/// Days in a Julian century.
pub const DAYS_PER_JULIAN_CENTURY: f64 = 36_525.0;

/// Largest accepted magnitude of a Julian date, in days (about ±2.7 million
/// years). Far beyond any model's validity, but small enough that whole days
/// and half days are represented exactly with room to spare.
pub const MAX_ABS_JD: f64 = 1.0e9;

/// A Julian date held in two parts, `jd1 + jd2`, normalised so that `jd1`
/// is the Julian date of a midnight and `jd2` lies in [0, 1).
///
/// The time scale is not part of this type; see [`crate::time::Time`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JulianDate {
    jd1: f64,
    jd2: f64,
}

impl JulianDate {
    /// Builds a Julian date from any split `a + b` (for example
    /// `(2451545.0, 0.25)` or `(2451545.25, 0.0)`) and normalises it.
    ///
    /// Each part is split into whole days and a fraction in [0, 1), and the
    /// two fractions are added. The absolute error of the result is below
    /// 2.3e-16 days (20 ps).
    ///
    /// # Errors
    ///
    /// [`TimeError::InvalidInput`] if either part is not finite or the date
    /// exceeds [`MAX_ABS_JD`].
    pub fn new(a: f64, b: f64) -> Result<Self, TimeError> {
        if !a.is_finite() || !b.is_finite() {
            return Err(TimeError::InvalidInput(format!(
                "Julian date parts must be finite, got ({a}, {b})"
            )));
        }
        if a.abs() > MAX_ABS_JD || b.abs() > MAX_ABS_JD || (a + b).abs() > MAX_ABS_JD {
            return Err(TimeError::InvalidInput(format!(
                "Julian date {} is outside ±{MAX_ABS_JD:e} days",
                a + b
            )));
        }
        // Both parts are split exactly into whole days and a fraction in
        // [0, 1): subtracting 0.5 and the floor are exact for |a| < 2^51.
        let am = a - 0.5;
        let ad = am.floor();
        let af = am - ad;
        let bd = b.floor();
        let bf = b - bd;
        let mut day = ad + bd;
        let mut frac = af + bf; // the one rounding; in [0, 2]
        if frac >= 1.0 {
            frac -= 1.0; // exact for frac in [1, 2]
            day += 1.0;
        }
        Ok(JulianDate {
            jd1: day + 0.5,
            jd2: frac,
        })
    }

    /// J2000.0 (2451545.0), split as [`JulianDate::new`] splits it.
    pub(crate) const J2000: JulianDate = JulianDate {
        jd1: 2_451_544.5,
        jd2: 0.5,
    };

    /// Builds a Julian date from a single value.
    ///
    /// # Errors
    ///
    /// As [`JulianDate::new`].
    pub fn from_jd(jd: f64) -> Result<Self, TimeError> {
        Self::new(jd, 0.0)
    }

    /// Builds a Julian date from a Modified Julian Date, without losing the
    /// precision of `mjd`.
    ///
    /// # Errors
    ///
    /// As [`JulianDate::new`].
    pub fn from_mjd(mjd: f64) -> Result<Self, TimeError> {
        Self::new(MJD_ZERO, mjd)
    }

    /// The midnight part (always ends in .5).
    #[must_use]
    pub fn jd1(self) -> f64 {
        self.jd1
    }

    /// The fraction of the day since `jd1`, in [0, 1).
    #[must_use]
    pub fn jd2(self) -> f64 {
        self.jd2
    }

    /// The Julian date as one `f64` (loses precision).
    #[must_use]
    pub fn jd(self) -> f64 {
        self.jd1 + self.jd2
    }

    /// The Modified Julian Date as one `f64` (loses some precision).
    #[must_use]
    pub fn mjd(self) -> f64 {
        (self.jd1 - MJD_ZERO) + self.jd2
    }

    /// Days elapsed from `other` to `self`.
    #[must_use]
    pub fn days_since(self, other: JulianDate) -> f64 {
        (self.jd1 - other.jd1) + (self.jd2 - other.jd2)
    }

    /// Julian centuries elapsed since J2000.0, as used by the IAU models.
    #[must_use]
    pub fn centuries_since_j2000(self) -> f64 {
        ((self.jd1 - J2000) + self.jd2) / DAYS_PER_JULIAN_CENTURY
    }

    /// This date shifted by `days`.
    ///
    /// # Errors
    ///
    /// As [`JulianDate::new`].
    pub fn add_days(self, days: f64) -> Result<Self, TimeError> {
        let shifted = JulianDate::new(self.jd1, days)?;
        JulianDate::new(shifted.jd1, shifted.jd2 + self.jd2)
    }

    /// This date shifted by `seconds` (of 86 400 per day).
    ///
    /// # Errors
    ///
    /// As [`JulianDate::new`].
    pub fn add_seconds(self, seconds: f64) -> Result<Self, TimeError> {
        self.add_days(seconds / SECONDS_PER_DAY)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn jd(a: f64, b: f64) -> JulianDate {
        JulianDate::new(a, b).unwrap()
    }

    #[test]
    fn normalises_any_split() {
        let expect = (2_451_544.5, 0.75);
        for (a, b) in [
            (2_451_545.25, 0.0),
            (0.0, 2_451_545.25),
            (2_451_545.0, 0.25),
            (2_451_544.5, 0.75),
            (2_451_546.5, -1.25),
            (2_400_000.5, 51_544.75),
        ] {
            let j = jd(a, b);
            assert_eq!((j.jd1(), j.jd2()), expect, "split ({a}, {b})");
        }
    }

    #[test]
    fn fraction_is_in_unit_interval() {
        // A fraction that rounds up to exactly 1 moves to the next day.
        let j = jd(2_451_544.5, 1.0 - f64::EPSILON / 4.0);
        assert!(j.jd2() >= 0.0 && j.jd2() < 1.0);
        let j = jd(2_451_544.5, 1.0);
        assert_eq!((j.jd1(), j.jd2()), (2_451_545.5, 0.0));
        let j = jd(-1_000_000.2, -0.1);
        assert!(j.jd2() >= 0.0 && j.jd2() < 1.0);
        assert!((j.jd() - -1_000_000.3).abs() < 1e-9);
        assert_eq!(j.jd1().fract().abs(), 0.5);
    }

    #[test]
    fn keeps_precision() {
        // One nanosecond is kept exactly to ~1e-16 days.
        let ns = 1e-9 / SECONDS_PER_DAY;
        let j = jd(2_461_020.5, ns);
        assert_eq!(j.jd2(), ns);
        let k = j.add_seconds(1e-9).unwrap();
        assert!((k.days_since(j) - ns).abs() < 1e-22);
    }

    #[test]
    fn mjd_round_trip() {
        let j = JulianDate::from_mjd(60_000.125).unwrap();
        assert_eq!((j.jd1(), j.jd2()), (2_460_000.5, 0.125));
        assert_eq!(j.mjd(), 60_000.125);
        assert_eq!(jd(J2000, 0.0).centuries_since_j2000(), 0.0);
        assert_eq!(JulianDate::J2000, jd(J2000, 0.0));
    }

    #[test]
    fn rejects_bad_input() {
        assert!(JulianDate::new(f64::NAN, 0.0).is_err());
        assert!(JulianDate::new(0.0, f64::INFINITY).is_err());
        assert!(JulianDate::new(2.0e9, 0.0).is_err());
    }
}
