//! Gregorian and Julian calendars.
//!
//! Proleptic calendars with astronomical year numbering: year 0 is 1 BC,
//! year −1 is 2 BC, and so on. [`Calendar::Mixed`] uses the Julian calendar
//! before a switch date and the Gregorian calendar from it on; the default
//! switch is the 1582 reform, where Thursday 1582-10-04 (Julian) was followed
//! by Friday 1582-10-15 (Gregorian).
//!
//! Method: the day count from a March-based year, with exact floor division
//! so that it is valid for every year in range without offsets. Sources:
//! *Explanatory Supplement to the Astronomical Almanac*, 3rd ed. (Urban &
//! Seidelmann 2013), §15.11; E. G. Richards, *Mapping Time* (Oxford, 1998),
//! ch. 25. These are integer algorithms, so results are exact.

use super::TimeError;
use super::julian::{JulianDate, SECONDS_PER_DAY};

/// Julian day number of 1582-10-15 (Gregorian), the first day of the
/// Gregorian calendar in the 1582 reform.
pub const GREGORIAN_REFORM_JDN: i64 = 2_299_161;

/// Largest accepted magnitude of a calendar year.
pub const MAX_ABS_YEAR: i64 = 1_000_000;

/// Day count offsets: JDN = days + offset, where days counts from
/// 0000-03-01 of the March-based year 0 in each calendar.
const GREGORIAN_OFFSET: i64 = 1_721_120;
const JULIAN_OFFSET: i64 = 1_721_118;

const DAYS_PER_400_YEARS: i64 = 146_097;
const DAYS_PER_100_YEARS: i64 = 36_524;
const DAYS_PER_4_YEARS: i64 = 1_461;

/// A calendar for converting between dates and Julian day numbers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Calendar {
    /// The proleptic Gregorian calendar.
    Gregorian,
    /// The proleptic Julian calendar.
    Julian,
    /// Julian before `first_gregorian_jdn`, Gregorian from it on.
    Mixed {
        /// Julian day number of the first Gregorian day.
        first_gregorian_jdn: i64,
    },
}

impl Default for Calendar {
    /// The mixed calendar with the 1582 switch.
    fn default() -> Self {
        Calendar::MIXED_1582
    }
}

/// A calendar date: astronomical year, month 1–12, day 1–31.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct CalendarDate {
    /// Astronomical year (0 = 1 BC).
    pub year: i64,
    /// Month, 1–12.
    pub month: u8,
    /// Day of the month, 1–31.
    pub day: u8,
}

impl CalendarDate {
    /// A date. Validity is checked when it is used with a calendar.
    #[must_use]
    pub fn new(year: i64, month: u8, day: u8) -> Self {
        CalendarDate { year, month, day }
    }
}

impl std::fmt::Display for CalendarDate {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{:04}-{:02}-{:02}", self.year, self.month, self.day)
    }
}

impl Calendar {
    /// The mixed calendar with the 1582 Gregorian reform.
    pub const MIXED_1582: Calendar = Calendar::Mixed {
        first_gregorian_jdn: GREGORIAN_REFORM_JDN,
    };

    /// The Julian day number (the integer JD of noon) of `date`.
    ///
    /// # Errors
    ///
    /// [`TimeError::InvalidInput`] if the date does not exist in this
    /// calendar (including the days skipped at a mixed calendar's switch) or
    /// the year exceeds [`MAX_ABS_YEAR`].
    pub fn jdn(self, date: CalendarDate) -> Result<i64, TimeError> {
        check_year(date.year)?;
        let invalid = || {
            TimeError::InvalidInput(format!(
                "{date} does not exist in the {} calendar",
                self.name()
            ))
        };
        match self {
            Calendar::Gregorian => {
                if !is_valid(date, true) {
                    return Err(invalid());
                }
                Ok(gregorian_jdn(date))
            }
            Calendar::Julian => {
                if !is_valid(date, false) {
                    return Err(invalid());
                }
                Ok(julian_jdn(date))
            }
            Calendar::Mixed {
                first_gregorian_jdn,
            } => {
                if is_valid(date, false) {
                    let j = julian_jdn(date);
                    if j < first_gregorian_jdn {
                        return Ok(j);
                    }
                }
                if is_valid(date, true) {
                    let g = gregorian_jdn(date);
                    if g >= first_gregorian_jdn {
                        return Ok(g);
                    }
                }
                Err(invalid())
            }
        }
    }

    /// The calendar date of Julian day number `jdn`.
    ///
    /// # Errors
    ///
    /// [`TimeError::InvalidInput`] if the resulting year would exceed
    /// [`MAX_ABS_YEAR`].
    pub fn date(self, jdn: i64) -> Result<CalendarDate, TimeError> {
        let gregorian = match self {
            Calendar::Gregorian => true,
            Calendar::Julian => false,
            Calendar::Mixed {
                first_gregorian_jdn,
            } => jdn >= first_gregorian_jdn,
        };
        // Bound the input first so the arithmetic below cannot overflow.
        if jdn.abs() > 400 * MAX_ABS_YEAR {
            return Err(TimeError::InvalidInput(format!(
                "Julian day number {jdn} is outside the supported range"
            )));
        }
        let date = if gregorian {
            gregorian_date(jdn)
        } else {
            julian_date(jdn)
        };
        check_year(date.year)?;
        Ok(date)
    }

    /// Whether `year` has a 29 February in this calendar.
    #[must_use]
    pub fn is_leap_year(self, year: i64) -> bool {
        match self {
            Calendar::Gregorian => is_gregorian_leap(year),
            Calendar::Julian => year.rem_euclid(4) == 0,
            Calendar::Mixed { .. } => self.jdn(CalendarDate::new(year, 2, 29)).is_ok(),
        }
    }

    /// The Julian date of `date` at `seconds` past its midnight, in a
    /// scale with 86 400 s per day (that is, any scale but UTC).
    ///
    /// # Errors
    ///
    /// [`TimeError::InvalidInput`] if the date is invalid (see
    /// [`Calendar::jdn`]) or `seconds` is not in [0, 86 400).
    pub fn to_julian_date(self, date: CalendarDate, seconds: f64) -> Result<JulianDate, TimeError> {
        if !(0.0..SECONDS_PER_DAY).contains(&seconds) {
            return Err(TimeError::InvalidInput(format!(
                "seconds of day must be in [0, 86400), got {seconds}"
            )));
        }
        let jdn = self.jdn(date)?;
        // jdn is far below 2^53, so the conversion is exact.
        #[allow(clippy::cast_precision_loss)]
        JulianDate::new(jdn as f64 - 0.5, seconds / SECONDS_PER_DAY)
    }

    /// The calendar date of `jd` and the seconds past its midnight, in a
    /// scale with 86 400 s per day.
    ///
    /// # Errors
    ///
    /// As [`Calendar::date`].
    pub fn from_julian_date(self, jd: JulianDate) -> Result<(CalendarDate, f64), TimeError> {
        // jd1 ends in .5 and is bounded by MAX_ABS_JD, so this is exact.
        #[allow(clippy::cast_possible_truncation)]
        let jdn = (jd.jd1() + 0.5) as i64;
        Ok((self.date(jdn)?, jd.jd2() * SECONDS_PER_DAY))
    }

    fn name(self) -> &'static str {
        match self {
            Calendar::Gregorian => "Gregorian",
            Calendar::Julian => "Julian",
            Calendar::Mixed { .. } => "mixed Julian/Gregorian",
        }
    }
}

/// Day of the week of Julian day number `jdn`: 0 = Monday … 6 = Sunday.
#[must_use]
pub fn weekday(jdn: i64) -> u8 {
    // JDN 0 (noon, 1 January 4713 BC, Julian) was a Monday.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let w = jdn.rem_euclid(7) as u8;
    w
}

/// Seconds past midnight of `hour:minute:second`, for a day of 86 400 s.
///
/// # Errors
///
/// [`TimeError::InvalidInput`] unless hour is in 0–23, minute in 0–59 and
/// second in [0, 60).
pub fn seconds_of_day(hour: u8, minute: u8, second: f64) -> Result<f64, TimeError> {
    if hour > 23 || minute > 59 || !(0.0..60.0).contains(&second) {
        return Err(TimeError::InvalidInput(format!(
            "invalid time of day {hour:02}:{minute:02}:{second}"
        )));
    }
    Ok(f64::from(hour) * 3600.0 + f64::from(minute) * 60.0 + second)
}

/// Splits seconds past midnight into hour, minute and second. The second is
/// exact: whole minutes are subtracted without rounding.
///
/// # Errors
///
/// [`TimeError::InvalidInput`] unless `seconds` is in [0, 86 400).
pub fn hms(seconds: f64) -> Result<(u8, u8, f64), TimeError> {
    if !(0.0..SECONDS_PER_DAY).contains(&seconds) {
        return Err(TimeError::InvalidInput(format!(
            "seconds of day must be in [0, 86400), got {seconds}"
        )));
    }
    let minutes = (seconds / 60.0).floor();
    // Guard against seconds / 60 rounding up across a minute boundary.
    let minutes = if minutes * 60.0 > seconds {
        minutes - 1.0
    } else {
        minutes
    };
    // 0 <= minutes < 1440, so these conversions are exact.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let m = minutes as u16;
    #[allow(clippy::cast_possible_truncation)]
    Ok(((m / 60) as u8, (m % 60) as u8, seconds - minutes * 60.0))
}

fn check_year(year: i64) -> Result<(), TimeError> {
    if year.abs() > MAX_ABS_YEAR {
        return Err(TimeError::InvalidInput(format!(
            "year {year} is outside ±{MAX_ABS_YEAR}"
        )));
    }
    Ok(())
}

fn is_gregorian_leap(year: i64) -> bool {
    year.rem_euclid(4) == 0 && (year.rem_euclid(100) != 0 || year.rem_euclid(400) == 0)
}

fn is_valid(date: CalendarDate, gregorian: bool) -> bool {
    let leap = if gregorian {
        is_gregorian_leap(date.year)
    } else {
        date.year.rem_euclid(4) == 0
    };
    let days = match date.month {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 if leap => 29,
        2 => 28,
        _ => return false,
    };
    (1..=days).contains(&date.day)
}

/// March-based year and month: March is month 0 and January and February
/// belong to the previous year, so the leap day ends the year.
fn march_based(date: CalendarDate) -> (i64, i64) {
    let m = i64::from(date.month);
    if m <= 2 {
        (date.year - 1, m + 9)
    } else {
        (date.year, m - 3)
    }
}

/// Days from the start of the March-based year to the first of month `m`
/// (0 = March): the month lengths 31, 30, 31, 30, 31 repeat from March.
fn days_before_month(m: i64) -> i64 {
    (153 * m + 2) / 5
}

fn gregorian_jdn(date: CalendarDate) -> i64 {
    let (y, m) = march_based(date);
    let days = 365 * y + y.div_euclid(4) - y.div_euclid(100) + y.div_euclid(400);
    days + days_before_month(m) + i64::from(date.day) - 1 + GREGORIAN_OFFSET
}

fn julian_jdn(date: CalendarDate) -> i64 {
    let (y, m) = march_based(date);
    365 * y + y.div_euclid(4) + days_before_month(m) + i64::from(date.day) - 1 + JULIAN_OFFSET
}

/// The date `day_of_year` days (0 = 1 March) into March-based year `y`.
fn from_march_based(y: i64, day_of_year: i64) -> CalendarDate {
    let m = (5 * day_of_year + 2) / 153;
    let day = day_of_year - days_before_month(m) + 1;
    let (year, month) = if m < 10 { (y, m + 3) } else { (y + 1, m - 9) };
    // Month is 1–12 and day 1–31 by construction.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    CalendarDate {
        year,
        month: month as u8,
        day: day as u8,
    }
}

fn gregorian_date(jdn: i64) -> CalendarDate {
    let z = jdn - GREGORIAN_OFFSET;
    let n400 = z.div_euclid(DAYS_PER_400_YEARS);
    let mut r = z.rem_euclid(DAYS_PER_400_YEARS);
    // Of the four centuries in a cycle only the last has 36 525 days.
    let n100 = (r / DAYS_PER_100_YEARS).min(3);
    r -= n100 * DAYS_PER_100_YEARS;
    let n4 = r / DAYS_PER_4_YEARS;
    r -= n4 * DAYS_PER_4_YEARS;
    // Of the four years in a cycle only the last has 366 days.
    let n1 = (r / 365).min(3);
    r -= n1 * 365;
    from_march_based(400 * n400 + 100 * n100 + 4 * n4 + n1, r)
}

fn julian_date(jdn: i64) -> CalendarDate {
    let z = jdn - JULIAN_OFFSET;
    let n4 = z.div_euclid(DAYS_PER_4_YEARS);
    let mut r = z.rem_euclid(DAYS_PER_4_YEARS);
    let n1 = (r / 365).min(3);
    r -= n1 * 365;
    from_march_based(4 * n4 + n1, r)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn d(year: i64, month: u8, day: u8) -> CalendarDate {
        CalendarDate::new(year, month, day)
    }

    #[test]
    fn known_dates() {
        // Explanatory Supplement 3rd ed. §15 and Meeus, Astronomical
        // Algorithms (2nd ed.), ch. 7.
        let g = Calendar::Gregorian;
        let j = Calendar::Julian;
        let m = Calendar::default();
        assert_eq!(g.jdn(d(2000, 1, 1)).unwrap(), 2_451_545);
        assert_eq!(g.jdn(d(1858, 11, 17)).unwrap(), 2_400_001); // MJD 0 at noon
        assert_eq!(m.jdn(d(1582, 10, 15)).unwrap(), 2_299_161);
        assert_eq!(m.jdn(d(1582, 10, 4)).unwrap(), 2_299_160);
        assert_eq!(j.jdn(d(-4712, 1, 1)).unwrap(), 0);
        assert_eq!(g.jdn(d(-4713, 11, 24)).unwrap(), 0);
        // Meeus examples 7.a–7.c (at noon): 1957-10-04.81 → 2436116.31;
        // 333-01-27.5 (Julian) → 1842713.0; -1000-07-12.5 → 1356001.0.
        assert_eq!(m.jdn(d(1957, 10, 4)).unwrap(), 2_436_116);
        assert_eq!(m.jdn(d(333, 1, 27)).unwrap(), 1_842_713);
        assert_eq!(m.jdn(d(-1000, 7, 12)).unwrap(), 1_356_001);
        assert_eq!(m.jdn(d(-4712, 1, 1)).unwrap(), 0);
    }

    #[test]
    fn switch_gap_and_invalid_dates() {
        let m = Calendar::default();
        for day in 5..=14 {
            assert!(m.jdn(d(1582, 10, day)).is_err());
        }
        assert!(Calendar::Gregorian.jdn(d(1900, 2, 29)).is_err());
        assert!(Calendar::Julian.jdn(d(1900, 2, 29)).is_ok());
        assert!(Calendar::Gregorian.jdn(d(2000, 2, 29)).is_ok());
        assert!(Calendar::Gregorian.jdn(d(2001, 13, 1)).is_err());
        assert!(Calendar::Gregorian.jdn(d(2001, 4, 31)).is_err());
        assert!(Calendar::Gregorian.jdn(d(2001, 4, 0)).is_err());
        assert!(Calendar::Gregorian.jdn(d(MAX_ABS_YEAR + 1, 1, 1)).is_err());
        assert!(m.is_leap_year(1500)); // Julian rule before the switch
        assert!(!m.is_leap_year(1700));
        assert!(Calendar::Julian.is_leap_year(0)); // 1 BC
        assert!(!Calendar::Julian.is_leap_year(-1)); // 2 BC
        assert!(Calendar::Julian.is_leap_year(-4)); // 5 BC
    }

    #[test]
    fn round_trips_every_day_over_many_cycles() {
        for cal in [Calendar::Gregorian, Calendar::Julian, Calendar::default()] {
            let mut prev: Option<CalendarDate> = None;
            for jdn in -1_000_000..1_000_000 {
                let date = cal.date(jdn).unwrap();
                assert_eq!(cal.jdn(date).unwrap(), jdn, "{cal:?} {date}");
                if let Some(p) = prev {
                    assert!(date > p, "{cal:?} dates must increase: {p} then {date}");
                }
                prev = Some(date);
            }
        }
    }

    #[test]
    fn extreme_years() {
        for cal in [Calendar::Gregorian, Calendar::Julian] {
            for year in [-MAX_ABS_YEAR, MAX_ABS_YEAR] {
                for (month, day) in [(1, 1), (12, 31)] {
                    let date = d(year, month, day);
                    let jdn = cal.jdn(date).unwrap();
                    assert_eq!(cal.date(jdn).unwrap(), date);
                }
            }
        }
    }

    #[test]
    fn weekdays() {
        let g = Calendar::Gregorian;
        assert_eq!(weekday(g.jdn(d(2000, 1, 1)).unwrap()), 5); // Saturday
        assert_eq!(weekday(2_299_160), 3); // Thursday 1582-10-04
        assert_eq!(weekday(2_299_161), 4); // Friday 1582-10-15
        assert_eq!(weekday(-1), 6);
    }

    #[test]
    fn hours_minutes_seconds() {
        assert_eq!(seconds_of_day(12, 30, 15.5).unwrap(), 45_015.5);
        assert!(seconds_of_day(24, 0, 0.0).is_err());
        assert!(seconds_of_day(0, 60, 0.0).is_err());
        assert!(seconds_of_day(0, 0, 60.0).is_err());
        assert_eq!(hms(45_015.5).unwrap(), (12, 30, 15.5));
        assert_eq!(hms(0.0).unwrap(), (0, 0, 0.0));
        let (h, m, s) = hms(86_399.999_999).unwrap();
        assert_eq!((h, m), (23, 59));
        assert!((s - 59.999_999).abs() < 1e-9);
        assert!(hms(86_400.0).is_err());
    }

    #[test]
    fn julian_dates_with_time() {
        let g = Calendar::Gregorian;
        let jd = g.to_julian_date(d(2000, 1, 1), 43_200.0).unwrap();
        assert_eq!((jd.jd1(), jd.jd2()), (2_451_544.5, 0.5));
        let (date, s) = g.from_julian_date(jd).unwrap();
        assert_eq!((date, s), (d(2000, 1, 1), 43_200.0));
        assert!(g.to_julian_date(d(2000, 1, 1), 86_400.0).is_err());
        assert!(g.to_julian_date(d(2000, 1, 1), -1.0).is_err());
    }
}
