//! UTC: the leap-second table and conversions between UTC and TAI.
//!
//! Derived from ERFA (BSD-3-Clause; see LICENSE-ERFA) routines `eraDat`,
//! `eraUtctai`, `eraTaiutc`, `eraDtf2d` and `eraD2dtf`.
//!
//! UTC began on 1960-01-01. From then to the end of 1971, TAI − UTC was a
//! linear function of time within each of 14 segments, with small jumps
//! between them; from 1972 on it is a whole number of seconds that changes
//! only at leap seconds. Sources: the TAI − UTC history published by the US
//! Naval Observatory (`tai-utc.dat`), IERS Bulletin C, and *Explanatory
//! Supplement to the Astronomical Almanac* (1992), §2.58.1 (the 5 ms step on
//! 1961-01-01).
//!
//! A UTC date is a "quasi Julian date", following ERFA's convention: each
//! UTC day spans one unit of Julian date, whether it lasts 86 399, 86 400 or
//! 86 401 SI seconds. During a day that ends in a leap second the fraction
//! of the day therefore advances slightly slower than in TAI. The same holds
//! for the pre-1972 rate offsets and jumps.

use std::fmt;

use super::TimeError;
use super::calendar::{Calendar, CalendarDate, hms};
use super::julian::{JulianDate, MJD_ZERO, SECONDS_PER_DAY};

/// MJD of 1960-01-01, the start of UTC.
pub const UTC_START_MJD: i64 = 36_934;

/// What to do with a UTC date on or after the leap-second table's expiry.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum UtcPolicy {
    /// Raise [`TimeError::UtcBeyondTable`].
    Strict,
    /// Assume no leap seconds after the last one in the table (the
    /// default). (CGPM Resolution 4 of 2022 plans to stop inserting leap
    /// seconds by 2035.)
    #[default]
    AssumeNoNewLeapSeconds,
}

impl fmt::Display for UtcPolicy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            UtcPolicy::Strict => "strict",
            UtcPolicy::AssumeNoNewLeapSeconds => "assume no new leap seconds",
        })
    }
}

/// One TAI − UTC expression, valid from the start of UTC day `mjd`:
/// `offset + (MJD − drift_mjd) × drift_rate` seconds.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Entry {
    mjd: i64,
    offset: f64,
    drift_mjd: f64,
    drift_rate: f64,
}

/// The TAI − UTC expressions before leap seconds (1960–1971):
/// (year, month, offset s, drift reference MJD, drift rate s/day).
const PRE_1972: [(i64, u8, f64, f64, f64); 14] = [
    (1960, 1, 1.417_818_0, 37_300.0, 0.001_296_0),
    (1961, 1, 1.422_818_0, 37_300.0, 0.001_296_0),
    (1961, 8, 1.372_818_0, 37_300.0, 0.001_296_0),
    (1962, 1, 1.845_858_0, 37_665.0, 0.001_123_2),
    (1963, 11, 1.945_858_0, 37_665.0, 0.001_123_2),
    (1964, 1, 3.240_130_0, 38_761.0, 0.001_296_0),
    (1964, 4, 3.340_130_0, 38_761.0, 0.001_296_0),
    (1964, 9, 3.440_130_0, 38_761.0, 0.001_296_0),
    (1965, 1, 3.540_130_0, 38_761.0, 0.001_296_0),
    (1965, 3, 3.640_130_0, 38_761.0, 0.001_296_0),
    (1965, 7, 3.740_130_0, 38_761.0, 0.001_296_0),
    (1965, 9, 3.840_130_0, 38_761.0, 0.001_296_0),
    (1966, 1, 4.313_170_0, 39_126.0, 0.002_592_0),
    (1968, 2, 4.213_170_0, 39_126.0, 0.002_592_0),
];

/// Leap seconds since 1972 as (MJD, TAI − UTC in seconds), from IERS
/// `Leap_Second.dat`, updated through IERS Bulletin C 72 (July 2026).
const SINCE_1972: [(i64, f64); 28] = [
    (41_317, 10.0),
    (41_499, 11.0),
    (41_683, 12.0),
    (42_048, 13.0),
    (42_413, 14.0),
    (42_778, 15.0),
    (43_144, 16.0),
    (43_509, 17.0),
    (43_874, 18.0),
    (44_239, 19.0),
    (44_786, 20.0),
    (45_151, 21.0),
    (45_516, 22.0),
    (46_247, 23.0),
    (47_161, 24.0),
    (47_892, 25.0),
    (48_257, 26.0),
    (48_804, 27.0),
    (49_169, 28.0),
    (49_534, 29.0),
    (50_083, 30.0),
    (50_630, 31.0),
    (51_179, 32.0),
    (53_736, 33.0),
    (54_832, 34.0),
    (56_109, 35.0),
    (57_204, 36.0),
    (57_754, 37.0),
];

/// Expiry of the built-in table: 2027-06-28 (MJD), from `Leap_Second.dat`.
const BUILTIN_EXPIRES_MJD: i64 = 61_584;
const BUILTIN_SOURCE: &str = "IERS Leap_Second.dat, Bulletin C 72 (July 2026)";

/// The TAI − UTC history and the date until which it is known.
#[derive(Debug, Clone, PartialEq)]
pub struct LeapSecondTable {
    entries: Vec<Entry>,
    expires_mjd: i64,
    source: String,
}

impl LeapSecondTable {
    /// The table built into this version of the library.
    ///
    /// # Panics
    ///
    /// Never: the built-in data is checked by the tests.
    #[must_use]
    pub fn builtin() -> Self {
        Self::from_parts(
            SINCE_1972.iter().copied(),
            BUILTIN_EXPIRES_MJD,
            BUILTIN_SOURCE.to_owned(),
        )
        .expect("the built-in leap-second table is valid")
    }

    /// Parses an IERS `Leap_Second.dat` file (published with each Bulletin
    /// C at <https://hpiers.obspm.fr/iers/bul/bulc/Leap_Second.dat>). The
    /// pre-1972 expressions, which the file does not contain, are added.
    ///
    /// # Errors
    ///
    /// [`TimeError::InvalidInput`] if the file is malformed, has no expiry
    /// date, or its entries are not a valid leap-second history.
    pub fn from_iers_file(text: &str) -> Result<Self, TimeError> {
        let bad = |msg: String| TimeError::InvalidInput(format!("Leap_Second.dat: {msg}"));
        let mut leaps = Vec::new();
        let mut expires = None;
        let mut bulletin = None;
        for line in text.lines() {
            let line = line.trim();
            if let Some(comment) = line.strip_prefix('#') {
                let words: Vec<&str> = comment.split_whitespace().collect();
                if let Some(i) = words.iter().position(|w| *w == "expires") {
                    let date = words
                        .get(i + 2..i + 5)
                        .ok_or_else(|| bad("bad expiry line".into()))?;
                    expires = Some(parse_day_month_year(date).ok_or_else(|| {
                        bad(format!("cannot read expiry date {:?}", date.join(" ")))
                    })?);
                }
                if let Some(i) = words.iter().position(|w| *w == "Bulletin") {
                    bulletin = Some(words[i..].join(" "));
                }
                continue;
            }
            if line.is_empty() {
                continue;
            }
            let fields: Vec<&str> = line.split_whitespace().collect();
            let [mjd, day, month, year, offset] = fields[..] else {
                return Err(bad(format!("unexpected line {line:?}")));
            };
            let num = |s: &str| {
                s.parse::<f64>()
                    .map_err(|_| bad(format!("bad number in {line:?}")))
            };
            let (mjd, offset) = (num(mjd)?, num(offset)?);
            let date = parse_day_month_year(&[day, month, year])
                .ok_or_else(|| bad(format!("bad date in {line:?}")))?;
            if mjd.fract() != 0.0 || offset.fract() != 0.0 || mjd_f64(date) != mjd {
                return Err(bad(format!("inconsistent line {line:?}")));
            }
            #[allow(clippy::cast_possible_truncation)]
            leaps.push((mjd as i64, offset));
        }
        let expires = expires.ok_or_else(|| bad("no \"File expires on\" line".into()))?;
        let source = match bulletin {
            Some(b) => format!("IERS Leap_Second.dat, {b}"),
            None => "IERS Leap_Second.dat".to_owned(),
        };
        #[allow(clippy::cast_possible_truncation)]
        Self::from_parts(leaps, mjd_f64(expires) as i64, source)
    }

    /// Builds a table from the leap seconds since 1972, as (MJD of the
    /// first day with the new offset, TAI − UTC), and an expiry MJD. The
    /// pre-1972 expressions are prepended.
    ///
    /// # Errors
    ///
    /// [`TimeError::InvalidInput`] unless the list starts with 1972-01-01
    /// at 10 s, increases in date, and changes by one second at a time, and
    /// the expiry follows the last leap second.
    pub fn from_parts(
        leaps: impl IntoIterator<Item = (i64, f64)>,
        expires_mjd: i64,
        source: String,
    ) -> Result<Self, TimeError> {
        let bad = |msg: &str| TimeError::InvalidInput(format!("leap-second table: {msg}"));
        let mut entries: Vec<Entry> = PRE_1972
            .iter()
            .map(|&(y, m, offset, drift_mjd, drift_rate)| Entry {
                #[allow(clippy::cast_possible_truncation)]
                mjd: mjd_f64(CalendarDate::new(y, m, 1)) as i64,
                offset,
                drift_mjd,
                drift_rate,
            })
            .collect();
        let mut prev: Option<(i64, f64)> = None;
        for (mjd, offset) in leaps {
            match prev {
                None if (mjd, offset) != (41_317, 10.0) => {
                    return Err(bad("must start with 1972-01-01 (MJD 41317) at 10 s"));
                }
                Some((pm, po)) if mjd <= pm || (offset - po).abs() != 1.0 => {
                    return Err(bad("leap seconds must increase in date and step by 1 s"));
                }
                _ => {}
            }
            prev = Some((mjd, offset));
            entries.push(Entry {
                mjd,
                offset,
                drift_mjd: 0.0,
                drift_rate: 0.0,
            });
        }
        let Some((last, _)) = prev else {
            return Err(bad("no leap seconds"));
        };
        if expires_mjd <= last {
            return Err(bad("expiry must follow the last leap second"));
        }
        Ok(LeapSecondTable {
            entries,
            expires_mjd,
            source,
        })
    }

    /// MJD of the expiry date: UTC from this day on is not covered.
    #[must_use]
    pub fn expires_mjd(&self) -> i64 {
        self.expires_mjd
    }

    /// Where the table comes from.
    #[must_use]
    pub fn source(&self) -> &str {
        &self.source
    }

    /// A one-line description, including the expiry date.
    #[must_use]
    pub fn describe(&self) -> String {
        format!("{}; expires {}", self.source, mjd_date(self.expires_mjd))
    }

    /// TAI − UTC in seconds at `fd` (fraction of day) into UTC day `mjd`,
    /// without range checks. Before 1960 it returns the first expression.
    fn offset(&self, mjd: i64, fd: f64) -> f64 {
        let i = self.entries.partition_point(|e| e.mjd <= mjd).max(1) - 1;
        let e = &self.entries[i];
        if e.drift_rate == 0.0 {
            e.offset
        } else {
            #[allow(clippy::cast_precision_loss)]
            let t = mjd as f64;
            e.offset + (t + fd - e.drift_mjd) * e.drift_rate
        }
    }

    /// TAI − UTC in seconds at a UTC MJD, without range checks.
    pub(crate) fn offset_at_mjd(&self, mjd: f64) -> f64 {
        let day = mjd.floor();
        // Bounded by the callers' validation, so the conversion is exact.
        #[allow(clippy::cast_possible_truncation)]
        self.offset(day as i64, mjd - day)
    }

    fn check(&self, mjd: i64, policy: UtcPolicy) -> Result<(), TimeError> {
        if mjd < UTC_START_MJD {
            return Err(TimeError::UtcBefore1960 {
                date: mjd_date(mjd),
            });
        }
        if mjd >= self.expires_mjd && policy == UtcPolicy::Strict {
            return Err(TimeError::UtcBeyondTable {
                date: mjd_date(mjd),
                expires: mjd_date(self.expires_mjd),
                source: self.source.clone(),
            });
        }
        Ok(())
    }

    /// TAI − UTC in seconds at a UTC instant.
    ///
    /// # Errors
    ///
    /// [`TimeError::UtcBefore1960`], or [`TimeError::UtcBeyondTable`] under
    /// [`UtcPolicy::Strict`].
    pub fn tai_minus_utc(&self, utc: JulianDate, policy: UtcPolicy) -> Result<f64, TimeError> {
        let mjd = day_mjd(utc);
        self.check(mjd, policy)?;
        Ok(self.offset(mjd, utc.jd2()))
    }

    /// Changes in TAI − UTC over UTC day `mjd`: the drift per day and the
    /// jump at its end (a leap second, or a pre-1972 step).
    fn day_changes(&self, mjd: i64) -> (f64, f64, f64) {
        let dat0 = self.offset(mjd, 0.0);
        let dat12 = self.offset(mjd, 0.5);
        let dat24 = self.offset(mjd + 1, 0.0);
        let dlod = 2.0 * (dat12 - dat0);
        let dleap = dat24 - (dat0 + dlod);
        (dat0, dlod, dleap)
    }

    fn utc_to_tai_unchecked(&self, utc: JulianDate) -> Result<JulianDate, TimeError> {
        let (dat0, dlod, dleap) = self.day_changes(day_mjd(utc));
        // The fraction of a UTC day, in that day's length of SI seconds.
        let mut fd = utc.jd2();
        fd *= (SECONDS_PER_DAY + dleap) / SECONDS_PER_DAY;
        fd *= (SECONDS_PER_DAY + dlod) / SECONDS_PER_DAY;
        JulianDate::new(utc.jd1(), fd + dat0 / SECONDS_PER_DAY)
    }

    /// UTC (quasi Julian date) to TAI.
    ///
    /// # Errors
    ///
    /// As [`LeapSecondTable::tai_minus_utc`].
    pub fn utc_to_tai(&self, utc: JulianDate, policy: UtcPolicy) -> Result<JulianDate, TimeError> {
        self.check(day_mjd(utc), policy)?;
        self.utc_to_tai_unchecked(utc)
    }

    /// TAI to UTC (quasi Julian date), by iterating [`Self::utc_to_tai`].
    ///
    /// # Errors
    ///
    /// As [`LeapSecondTable::tai_minus_utc`], for the resulting UTC date.
    pub fn tai_to_utc(&self, tai: JulianDate, policy: UtcPolicy) -> Result<JulianDate, TimeError> {
        // Three iterations, as ERFA; one is usually enough.
        let mut utc = tai;
        for _ in 0..3 {
            let guess = self.utc_to_tai_unchecked(utc)?;
            utc = JulianDate::new(utc.jd1(), utc.jd2() + tai.days_since(guess))?;
        }
        self.check(day_mjd(utc), policy)?;
        Ok(utc)
    }

    /// The UTC quasi Julian date of a Gregorian date and clock time. On a
    /// day ending in a leap second the last minute has 61 seconds, so
    /// `second` may be up to 61 (exclusive) at 23:59.
    ///
    /// # Errors
    ///
    /// As [`LeapSecondTable::tai_minus_utc`]; [`TimeError::InvalidInput`]
    /// for an invalid date or time.
    pub fn utc_from_calendar(
        &self,
        date: CalendarDate,
        hour: u8,
        minute: u8,
        second: f64,
        policy: UtcPolicy,
    ) -> Result<JulianDate, TimeError> {
        let jdn = Calendar::Gregorian.jdn(date)?;
        let mjd = jdn - 2_400_001;
        self.check(mjd, policy)?;
        let (_, _, dleap) = self.day_changes(mjd);
        let day = SECONDS_PER_DAY + dleap;
        let seclim = if hour == 23 && minute == 59 {
            60.0 + dleap
        } else {
            60.0
        };
        if hour > 23 || minute > 59 || !(second >= 0.0 && second < seclim) {
            return Err(TimeError::InvalidInput(format!(
                "invalid UTC time {hour:02}:{minute:02}:{second} on {date}"
            )));
        }
        let time = (60.0 * f64::from(60 * u16::from(hour) + u16::from(minute)) + second) / day;
        #[allow(clippy::cast_precision_loss)]
        JulianDate::new(mjd as f64 + MJD_ZERO, time)
    }

    /// The Gregorian date and clock time of a UTC quasi Julian date. During
    /// a leap second the time is 23:59:60.x.
    ///
    /// # Errors
    ///
    /// As [`LeapSecondTable::tai_minus_utc`].
    pub fn utc_to_calendar(
        &self,
        utc: JulianDate,
        policy: UtcPolicy,
    ) -> Result<(CalendarDate, u8, u8, f64), TimeError> {
        let mjd = day_mjd(utc);
        self.check(mjd, policy)?;
        let (_, _, dleap) = self.day_changes(mjd);
        let date = mjd_date(mjd);
        let fd = utc.jd2();
        // Clock seconds into the UTC day; up to 86 401 on a leap-second day.
        // The day is always scaled by its length, including the pre-1972
        // fractional jumps, consistently with `utc_from_calendar` and
        // `utc_to_tai`. (ERFA's eraD2dtf scales only for whole leap seconds,
        // so it differs from this by up to 0.11 s × fd on the pre-1972 days
        // that end in a fractional jump.)
        let sod = fd * (SECONDS_PER_DAY + dleap);
        if sod >= 86_340.0 {
            return Ok((date, 23, 59, sod - 86_340.0));
        }
        let (h, m, s) = hms(sod)?;
        Ok((date, h, m, s))
    }
}

/// MJD of the UTC day of a normalised Julian date.
fn day_mjd(jd: JulianDate) -> i64 {
    // jd1 ends in .5 and is bounded, so the difference is an exact integer.
    #[allow(clippy::cast_possible_truncation)]
    let mjd = (jd.jd1() - MJD_ZERO) as i64;
    mjd
}

fn mjd_f64(date: CalendarDate) -> f64 {
    // Only called with valid Gregorian dates near the present.
    let jdn = Calendar::Gregorian.jdn(date).unwrap_or(0);
    #[allow(clippy::cast_precision_loss)]
    let mjd = (jdn - 2_400_001) as f64;
    mjd
}

fn mjd_date(mjd: i64) -> CalendarDate {
    Calendar::Gregorian
        .date(mjd + 2_400_001)
        .unwrap_or(CalendarDate::new(0, 1, 1))
}

fn parse_day_month_year(words: &[&str]) -> Option<CalendarDate> {
    const MONTHS: [&str; 12] = [
        "january",
        "february",
        "march",
        "april",
        "may",
        "june",
        "july",
        "august",
        "september",
        "october",
        "november",
        "december",
    ];
    let [d, m, y] = words else { return None };
    let day: u8 = d.parse().ok()?;
    let year: i64 = y.parse().ok()?;
    let month: u8 = if let Ok(n) = m.parse::<u8>() {
        n
    } else {
        let lower = m.to_ascii_lowercase();
        u8::try_from(MONTHS.iter().position(|name| *name == lower)? + 1).ok()?
    };
    let date = CalendarDate::new(year, month, day);
    Calendar::Gregorian.jdn(date).ok()?;
    Some(date)
}

#[cfg(test)]
mod tests {
    use super::*;

    const LEAP_SECOND_DAT: &str = "\
#  Value of TAI-UTC in second valid beetween the initial value until
#  Updated through IERS Bulletin 72 issued in July 2026
#
#  File expires on 28 June 2027
#
#    MJD        Date        TAI-UTC (s)
#           day month year
    41317.0    1  1 1972       10
    41499.0    1  7 1972       11
    41683.0    1  1 1973       12
    42048.0    1  1 1974       13
    42413.0    1  1 1975       14
    42778.0    1  1 1976       15
    43144.0    1  1 1977       16
    43509.0    1  1 1978       17
    43874.0    1  1 1979       18
    44239.0    1  1 1980       19
    44786.0    1  7 1981       20
    45151.0    1  7 1982       21
    45516.0    1  7 1983       22
    46247.0    1  7 1985       23
    47161.0    1  1 1988       24
    47892.0    1  1 1990       25
    48257.0    1  1 1991       26
    48804.0    1  7 1992       27
    49169.0    1  7 1993       28
    49534.0    1  7 1994       29
    50083.0    1  1 1996       30
    50630.0    1  7 1997       31
    51179.0    1  1 1999       32
    53736.0    1  1 2006       33
    54832.0    1  1 2009       34
    56109.0    1  7 2012       35
    57204.0    1  7 2015       36
    57754.0    1  1 2017       37
";

    fn jd(mjd: f64, frac: f64) -> JulianDate {
        JulianDate::new(MJD_ZERO + mjd, frac).unwrap()
    }

    #[test]
    fn builtin_matches_the_iers_file() {
        let parsed = LeapSecondTable::from_iers_file(LEAP_SECOND_DAT).unwrap();
        let builtin = LeapSecondTable::builtin();
        assert_eq!(parsed.entries, builtin.entries);
        assert_eq!(parsed.expires_mjd, builtin.expires_mjd);
        assert_eq!(
            mjd_date(builtin.expires_mjd),
            CalendarDate::new(2027, 6, 28)
        );
        assert_eq!(
            parsed.source(),
            "IERS Leap_Second.dat, Bulletin 72 issued in July 2026"
        );
    }

    #[test]
    fn rejects_bad_files() {
        assert!(LeapSecondTable::from_iers_file("    41317.0 1 1 1972 10\n").is_err());
        let no_expiry: String = LEAP_SECOND_DAT
            .lines()
            .filter(|l| !l.contains("expires"))
            .map(|l| l.to_owned() + "\n")
            .collect();
        assert!(LeapSecondTable::from_iers_file(&no_expiry).is_err());
        let wrong_mjd = LEAP_SECOND_DAT.replace("41499.0", "41498.0");
        assert!(LeapSecondTable::from_iers_file(&wrong_mjd).is_err());
        let skipped = LEAP_SECOND_DAT.replace("41683.0    1  1 1973       12\n", "");
        assert!(LeapSecondTable::from_iers_file(&skipped).is_err());
    }

    #[test]
    fn tai_minus_utc_values() {
        // ERFA t_erfa_c.c, t_dat: 2003-06-01 → 32.0; 2008-01-17 → 33.0;
        // 2017-09-01 → 37.0; 1970-01-01 → 8.000082.
        let t = LeapSecondTable::builtin();
        let s = UtcPolicy::Strict;
        assert_eq!(t.tai_minus_utc(jd(52_791.0, 0.0), s).unwrap(), 32.0);
        assert_eq!(t.tai_minus_utc(jd(54_482.0, 0.0), s).unwrap(), 33.0);
        assert_eq!(t.tai_minus_utc(jd(57_997.0, 0.0), s).unwrap(), 37.0);
        let v = t.tai_minus_utc(jd(40_587.0, 0.0), s).unwrap();
        assert!((v - 8.000_082).abs() < 1e-6, "{v}");
    }

    #[test]
    fn range_policy() {
        let t = LeapSecondTable::builtin();
        assert!(matches!(
            t.tai_minus_utc(jd(36_933.0, 0.9), UtcPolicy::Strict),
            Err(TimeError::UtcBefore1960 { .. })
        ));
        assert!(matches!(
            t.tai_minus_utc(jd(36_933.0, 0.9), UtcPolicy::AssumeNoNewLeapSeconds),
            Err(TimeError::UtcBefore1960 { .. })
        ));
        let late = jd(61_584.0, 0.0);
        let err = t.tai_minus_utc(late, UtcPolicy::Strict).unwrap_err();
        assert!(matches!(err, TimeError::UtcBeyondTable { .. }));
        assert!(err.to_string().contains("2027-06-28"), "{err}");
        assert_eq!(
            t.tai_minus_utc(late, UtcPolicy::AssumeNoNewLeapSeconds)
                .unwrap(),
            37.0
        );
        assert_eq!(
            t.tai_minus_utc(jd(61_583.0, 0.99), UtcPolicy::Strict)
                .unwrap(),
            37.0
        );
    }

    #[test]
    fn utc_tai_examples() {
        // ERFA t_utctai: UTC 2453750.5 + 0.892100694 → TAI ... + 0.8924826384444444444.
        let t = LeapSecondTable::builtin();
        let s = UtcPolicy::Strict;
        let utc = JulianDate::new(2_453_750.5, 0.892_100_694).unwrap();
        let tai = t.utc_to_tai(utc, s).unwrap();
        assert_eq!(tai.jd1(), 2_453_750.5);
        assert!((tai.jd2() - 0.892_482_638_444_444_4).abs() < 1e-12);
        // ERFA t_taiutc: the inverse.
        let back = t.tai_to_utc(tai, s).unwrap();
        assert_eq!(back.jd1(), 2_453_750.5);
        assert!((back.jd2() - 0.892_100_694).abs() < 1e-12);
    }

    #[test]
    fn leap_second_day() {
        // 2016-12-31 ended with 23:59:60; TAI − UTC went from 36 to 37 s.
        let t = LeapSecondTable::builtin();
        let s = UtcPolicy::Strict;
        let date = CalendarDate::new(2016, 12, 31);
        let leap = t.utc_from_calendar(date, 23, 59, 60.5, s).unwrap();
        assert_eq!(t.utc_to_calendar(leap, s).unwrap(), (date, 23, 59, 60.5));
        assert!(t.utc_from_calendar(date, 23, 59, 61.0, s).is_err());
        assert!(
            t.utc_from_calendar(CalendarDate::new(2016, 12, 30), 23, 59, 60.0, s)
                .is_err()
        );
        // TAI of 23:59:60.5 is 2017-01-01 00:00:36.5 TAI.
        let tai = t.utc_to_tai(leap, s).unwrap();
        let expect = JulianDate::new(2_457_754.5, 36.5 / 86_400.0).unwrap();
        assert!((tai.days_since(expect) * 86_400.0).abs() < 1e-9);
        // And back: the leap second is recovered from TAI.
        let back = t.tai_to_utc(tai, s).unwrap();
        let (d, h, m, sec) = t.utc_to_calendar(back, s).unwrap();
        assert_eq!((d, h, m), (date, 23, 59));
        assert!((sec - 60.5).abs() < 1e-9, "{sec}");
        // 00:00:00 on 2017-01-01 is 37 s behind TAI.
        let next = t
            .utc_from_calendar(CalendarDate::new(2017, 1, 1), 0, 0, 0.0, s)
            .unwrap();
        assert_eq!(
            t.utc_to_tai(next, s).unwrap(),
            JulianDate::new(2_457_754.5, 37.0 / 86_400.0).unwrap()
        );
    }
}
