//! Time scales, calendars and Earth rotation angles.
//!
//! Dates are two-part Julian dates ([`JulianDate`]) tagged with a time
//! scale ([`Time`]). Conversions between scales need models (the
//! leap-second table, and later ΔT and the TDB series); these are held
//! explicitly by a [`TimeScales`] value, never in global state.
//!
//! Time scales (IERS Conventions 2010, ch. 10; *Explanatory Supplement*,
//! 3rd ed., ch. 3):
//! - **TAI**, International Atomic Time.
//! - **TT** = TAI + 32.184 s exactly.
//! - **UTC**: TAI minus a whole number of leap seconds since 1972, and a
//!   rate-adjusted offset from 1960 to 1971 (see [`leap`]).

pub mod calendar;
pub mod julian;
pub mod leap;

use std::fmt;
use std::sync::Arc;

pub use calendar::{Calendar, CalendarDate, hms, seconds_of_day, weekday};
pub use julian::JulianDate;
pub use leap::{LeapSecondTable, UtcPolicy};

use julian::SECONDS_PER_DAY;

/// TT − TAI in seconds (IAU 1991 Resolution A4; IERS Conventions 2010,
/// eq. 10.1).
pub const TT_MINUS_TAI: f64 = 32.184;

/// Errors from time-scale conversions and calendar functions.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TimeError {
    /// An argument is invalid: not finite, out of range, or not a date.
    InvalidInput(String),
    /// UTC is not defined before 1960-01-01.
    UtcBefore1960 {
        /// The requested UTC date.
        date: CalendarDate,
    },
    /// The UTC date is on or after the leap-second table's expiry.
    UtcBeyondTable {
        /// The requested UTC date.
        date: CalendarDate,
        /// The table's expiry date.
        expires: CalendarDate,
        /// Where the table comes from.
        source: String,
    },
}

impl fmt::Display for TimeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            TimeError::InvalidInput(msg) => f.write_str(msg),
            TimeError::UtcBefore1960 { date } => write!(
                f,
                "UTC is not defined before 1960-01-01 (requested {date}); use UT1 or TT for \
                 earlier dates"
            ),
            TimeError::UtcBeyondTable {
                date,
                expires,
                source,
            } => write!(
                f,
                "UTC {date} is on or after the leap-second table's expiry {expires} ({source}); \
                 load a newer table, or opt in to assuming no new leap seconds"
            ),
        }
    }
}

impl std::error::Error for TimeError {}

/// A time scale.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Scale {
    /// Coordinated Universal Time.
    Utc,
    /// International Atomic Time.
    Tai,
    /// Terrestrial Time.
    Tt,
}

impl Scale {
    /// The scale's lower-case abbreviation, for example `"tt"`.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Scale::Utc => "utc",
            Scale::Tai => "tai",
            Scale::Tt => "tt",
        }
    }

    /// The scale with abbreviation `name` (case-insensitive).
    ///
    /// # Errors
    ///
    /// [`TimeError::InvalidInput`] for an unknown name.
    pub fn from_name(name: &str) -> Result<Self, TimeError> {
        match name.to_ascii_lowercase().as_str() {
            "utc" => Ok(Scale::Utc),
            "tai" => Ok(Scale::Tai),
            "tt" => Ok(Scale::Tt),
            _ => Err(TimeError::InvalidInput(format!(
                "unknown time scale {name:?}"
            ))),
        }
    }
}

impl fmt::Display for Scale {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.name().to_ascii_uppercase())
    }
}

/// An instant: a two-part Julian date in a time scale. For UTC the date is
/// a quasi Julian date (see [`leap`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Time {
    /// The time scale.
    pub scale: Scale,
    /// The Julian date in that scale.
    pub jd: JulianDate,
}

impl Time {
    /// An instant in `scale`.
    #[must_use]
    pub fn new(scale: Scale, jd: JulianDate) -> Self {
        Time { scale, jd }
    }
}

/// The names of the models a [`TimeScales`] uses, for reporting with
/// results.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct ModelReport {
    /// The leap-second table and its expiry.
    pub leap_seconds: String,
    /// The policy for UTC beyond the table.
    pub utc_policy: String,
}

/// The models and policies for converting between time scales.
///
/// Cheap to clone: tables are shared.
#[derive(Debug, Clone)]
pub struct TimeScales {
    leap_seconds: Arc<LeapSecondTable>,
    utc_policy: UtcPolicy,
}

impl Default for TimeScales {
    /// The built-in tables with strict policies.
    fn default() -> Self {
        TimeScales {
            leap_seconds: Arc::new(LeapSecondTable::builtin()),
            utc_policy: UtcPolicy::Strict,
        }
    }
}

impl TimeScales {
    /// The built-in tables with strict policies.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Uses `table` for UTC.
    #[must_use]
    pub fn with_leap_seconds(mut self, table: Arc<LeapSecondTable>) -> Self {
        self.leap_seconds = table;
        self
    }

    /// Sets the policy for UTC beyond the leap-second table.
    #[must_use]
    pub fn with_utc_policy(mut self, policy: UtcPolicy) -> Self {
        self.utc_policy = policy;
        self
    }

    /// The leap-second table.
    #[must_use]
    pub fn leap_seconds(&self) -> &LeapSecondTable {
        &self.leap_seconds
    }

    /// The policy for UTC beyond the leap-second table.
    #[must_use]
    pub fn utc_policy(&self) -> UtcPolicy {
        self.utc_policy
    }

    /// The models in use.
    #[must_use]
    pub fn describe(&self) -> ModelReport {
        ModelReport {
            leap_seconds: self.leap_seconds.describe(),
            utc_policy: self.utc_policy.to_string(),
        }
    }

    /// The UTC instant of a Gregorian date and clock time; `second` may
    /// reach 60.x during a leap second.
    ///
    /// # Errors
    ///
    /// [`TimeError::UtcBefore1960`], [`TimeError::UtcBeyondTable`] (under
    /// the strict policy), or [`TimeError::InvalidInput`].
    pub fn utc(
        &self,
        date: CalendarDate,
        hour: u8,
        minute: u8,
        second: f64,
    ) -> Result<Time, TimeError> {
        let jd =
            self.leap_seconds
                .utc_from_calendar(date, hour, minute, second, self.utc_policy)?;
        Ok(Time::new(Scale::Utc, jd))
    }

    /// The Gregorian date and clock time of a UTC instant.
    ///
    /// # Errors
    ///
    /// As [`TimeScales::utc`]; [`TimeError::InvalidInput`] if `t` is not
    /// UTC.
    pub fn utc_to_calendar(&self, t: Time) -> Result<(CalendarDate, u8, u8, f64), TimeError> {
        if t.scale != Scale::Utc {
            return Err(TimeError::InvalidInput(format!(
                "expected a UTC time, got {}",
                t.scale
            )));
        }
        self.leap_seconds.utc_to_calendar(t.jd, self.utc_policy)
    }

    /// `t` converted to scale `to`.
    ///
    /// # Errors
    ///
    /// Any error of the models involved, for example
    /// [`TimeError::UtcBeyondTable`].
    pub fn convert(&self, t: Time, to: Scale) -> Result<Time, TimeError> {
        let mut cur = t;
        while cur.scale != to {
            cur = self.step(cur, to)?;
        }
        Ok(cur)
    }

    /// One step towards `to` along the chain UTC — TAI — TT.
    fn step(&self, t: Time, to: Scale) -> Result<Time, TimeError> {
        let rank = |s: Scale| match s {
            Scale::Utc => 0,
            Scale::Tai => 1,
            Scale::Tt => 2,
        };
        let up = rank(to) > rank(t.scale);
        let jd = t.jd;
        Ok(match (t.scale, up) {
            (Scale::Utc, _) => Time::new(
                Scale::Tai,
                self.leap_seconds.utc_to_tai(jd, self.utc_policy)?,
            ),
            (Scale::Tai, true) => {
                Time::new(Scale::Tt, jd.add_days(TT_MINUS_TAI / SECONDS_PER_DAY)?)
            }
            (Scale::Tai, false) => Time::new(
                Scale::Utc,
                self.leap_seconds.tai_to_utc(jd, self.utc_policy)?,
            ),
            (Scale::Tt, _) => Time::new(Scale::Tai, jd.add_days(-TT_MINUS_TAI / SECONDS_PER_DAY)?),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn convert_chain() {
        let ts = TimeScales::new();
        let utc = ts.utc(CalendarDate::new(2020, 6, 1), 12, 0, 0.0).unwrap();
        let tt = ts.convert(utc, Scale::Tt).unwrap();
        assert_eq!(tt.scale, Scale::Tt);
        let expect = JulianDate::new(2_459_001.5, 0.5 + (37.0 + 32.184) / 86_400.0).unwrap();
        assert!((tt.jd.days_since(expect) * 86_400.0).abs() < 1e-9);
        let back = ts.convert(tt, Scale::Utc).unwrap();
        assert!((back.jd.days_since(utc.jd) * 86_400.0).abs() < 1e-9);
        assert_eq!(ts.convert(tt, Scale::Tt).unwrap(), tt);
    }

    #[test]
    fn policies_and_report() {
        let late = CalendarDate::new(2030, 1, 1);
        let strict = TimeScales::new();
        assert!(matches!(
            strict.utc(late, 0, 0, 0.0),
            Err(TimeError::UtcBeyondTable { .. })
        ));
        let lenient = TimeScales::new().with_utc_policy(UtcPolicy::AssumeNoNewLeapSeconds);
        let t = lenient.utc(late, 0, 0, 0.0).unwrap();
        let tai = lenient.convert(t, Scale::Tai).unwrap();
        assert!((tai.jd.days_since(t.jd) * 86_400.0 - 37.0).abs() < 1e-9);
        let report = lenient.describe();
        assert!(
            report.leap_seconds.contains("expires 2027-06-28"),
            "{report:?}"
        );
        assert_eq!(report.utc_policy, "assume no new leap seconds");
    }

    #[test]
    fn scale_names() {
        for s in [Scale::Utc, Scale::Tai, Scale::Tt] {
            assert_eq!(Scale::from_name(s.name()).unwrap(), s);
        }
        assert_eq!(Scale::from_name("TT").unwrap(), Scale::Tt);
        assert!(Scale::from_name("gps").is_err());
    }
}
