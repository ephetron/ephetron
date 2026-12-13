//! Time scales, calendars and Earth rotation angles.
//!
//! Dates are two-part Julian dates ([`JulianDate`]) tagged with a time
//! scale ([`Time`]). Conversions between scales need models (the
//! leap-second table, ΔT or UT1 − UTC, and the TDB series); these are held
//! explicitly by a [`TimeScales`] value, never in global state.
//!
//! Time scales (IERS Conventions 2010, ch. 10; *Explanatory Supplement*,
//! 3rd ed., ch. 3):
//! - **TAI**, International Atomic Time.
//! - **TT** = TAI + 32.184 s exactly.
//! - **UTC**: TAI minus a whole number of leap seconds since 1972, and a
//!   rate-adjusted offset from 1960 to 1971 (see [`leap`]).
//! - **TDB**, Barycentric Dynamical Time: TT plus a periodic difference of
//!   at most about 1.7 ms (see [`tdb`]). JPL ephemerides use TDB.
//! - **UT1**, Universal Time, which follows the Earth's rotation: from
//!   ΔT = TT − UT1 ([`delta_t`]) or from UT1 − UTC ([`ut1`]).

pub mod calendar;
pub mod delta_t;
mod delta_t_data;
pub mod julian;
pub mod leap;
pub mod tdb;
mod tdb_table;
pub mod ut1;

use std::fmt;
use std::sync::Arc;

pub use calendar::{Calendar, CalendarDate, hms, seconds_of_day, weekday};
pub use delta_t::{DeltaT, DeltaTModel, DeltaTPolicy, DeltaTRegime, DeltaTTable};
pub use julian::JulianDate;
pub use leap::{LeapSecondTable, UtcPolicy};
pub use tdb::TdbModel;
pub use ut1::{EopTable, Ut1Source};

use julian::{MJD_ZERO, SECONDS_PER_DAY};

use crate::earth::{NutationModel, sidereal};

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
    /// ΔT would be extrapolated and the policy is strict.
    DeltaTExtrapolated {
        /// Julian epoch of the date.
        year: f64,
        /// The ΔT model.
        model: String,
    },
    /// The date is outside a user-supplied ΔT table.
    DeltaTOutOfTable {
        /// Julian epoch of the date.
        year: f64,
        /// First year of the table.
        first: f64,
        /// Last year of the table.
        last: f64,
    },
    /// The date is outside a user-supplied UT1 − UTC table.
    EopOutOfTable {
        /// The date, as a TAI MJD.
        mjd: f64,
        /// First date of the table (TAI MJD).
        first: f64,
        /// Last date of the table (TAI MJD).
        last: f64,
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
            TimeError::DeltaTExtrapolated { year, model } => write!(
                f,
                "ΔT for year {year:.3} would be extrapolated beyond the data of model {model}; \
                 opt in to ΔT extrapolation, or supply UT1 - UTC or a ΔT value"
            ),
            TimeError::DeltaTOutOfTable { year, first, last } => write!(
                f,
                "year {year:.3} is outside the ΔT table ({first} to {last})"
            ),
            TimeError::EopOutOfTable { mjd, first, last } => write!(
                f,
                "MJD {mjd:.5} (TAI) is outside the UT1 - UTC table (MJD {first:.5} to {last:.5})"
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
    /// Barycentric Dynamical Time.
    Tdb,
    /// Universal Time.
    Ut1,
}

impl Scale {
    /// The scale's lower-case abbreviation, for example `"tt"`.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Scale::Utc => "utc",
            Scale::Tai => "tai",
            Scale::Tt => "tt",
            Scale::Tdb => "tdb",
            Scale::Ut1 => "ut1",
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
            "tdb" => Ok(Scale::Tdb),
            "ut1" => Ok(Scale::Ut1),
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

    /// The instant of a calendar date and clock time in `scale`, for the
    /// scales with 86 400 s per day (TAI, TT, TDB, UT1). UTC dates need
    /// [`TimeScales::utc`], which knows the leap seconds.
    ///
    /// ```
    /// use ephetron::{Calendar, CalendarDate, Scale, Time};
    ///
    /// let date = CalendarDate::new(2000, 1, 1);
    /// let t = Time::from_calendar(Scale::Tt, Calendar::MIXED_1582, date, 12, 0, 0.0)?;
    /// assert_eq!(t.jd.jd(), 2451545.0);
    /// # Ok::<(), ephetron::TimeError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`TimeError::InvalidInput`] for UTC, a date that does not exist in
    /// `calendar`, or a clock time outside 00:00:00 to 23:59:59.999….
    pub fn from_calendar(
        scale: Scale,
        calendar: Calendar,
        date: CalendarDate,
        hour: u8,
        minute: u8,
        second: f64,
    ) -> Result<Self, TimeError> {
        if scale == Scale::Utc {
            return Err(TimeError::InvalidInput(
                "UTC days can have a leap second; use TimeScales::utc for UTC dates".to_owned(),
            ));
        }
        let seconds = seconds_of_day(hour, minute, second)?;
        Ok(Time::new(scale, calendar.to_julian_date(date, seconds)?))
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
    /// The TDB − TT model.
    pub tdb: String,
    /// The source of UT1 (ΔT model, or UT1 − UTC).
    pub ut1: String,
    /// The policy for extrapolated ΔT.
    pub delta_t_policy: String,
    /// The precession model.
    pub precession: String,
    /// The nutation model.
    pub nutation: String,
}

/// The models and policies for converting between time scales.
///
/// Cheap to clone: tables are shared.
#[derive(Debug, Clone)]
pub struct TimeScales {
    leap_seconds: Arc<LeapSecondTable>,
    utc_policy: UtcPolicy,
    tdb: TdbModel,
    ut1: Ut1Source,
    delta_t_policy: DeltaTPolicy,
    nutation: NutationModel,
}

impl Default for TimeScales {
    /// The built-in tables. UTC after the leap-second table assumes no new
    /// leap seconds, and extrapolated ΔT is used (reported as
    /// [`DeltaTRegime::Extrapolated`]), so future dates work; set
    /// [`UtcPolicy::Strict`] or [`DeltaTPolicy::Strict`] to refuse them.
    fn default() -> Self {
        TimeScales {
            leap_seconds: Arc::new(LeapSecondTable::builtin()),
            utc_policy: UtcPolicy::default(),
            tdb: TdbModel::default(),
            ut1: Ut1Source::default(),
            delta_t_policy: DeltaTPolicy::default(),
            nutation: NutationModel::default(),
        }
    }
}

impl TimeScales {
    /// The built-in tables and the default policies (see [`Default`]).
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

    /// Sets the TDB − TT model.
    #[must_use]
    pub fn with_tdb_model(mut self, model: TdbModel) -> Self {
        self.tdb = model;
        self
    }

    /// The TDB − TT model.
    #[must_use]
    pub fn tdb_model(&self) -> TdbModel {
        self.tdb
    }

    /// Sets the source of UT1.
    #[must_use]
    pub fn with_ut1_source(mut self, source: Ut1Source) -> Self {
        self.ut1 = source;
        self
    }

    /// The source of UT1.
    #[must_use]
    pub fn ut1_source(&self) -> &Ut1Source {
        &self.ut1
    }

    /// Sets the policy for extrapolated ΔT.
    #[must_use]
    pub fn with_delta_t_policy(mut self, policy: DeltaTPolicy) -> Self {
        self.delta_t_policy = policy;
        self
    }

    /// The policy for extrapolated ΔT.
    #[must_use]
    pub fn delta_t_policy(&self) -> DeltaTPolicy {
        self.delta_t_policy
    }

    /// Sets the nutation model (used for apparent sidereal time).
    #[must_use]
    pub fn with_nutation(mut self, model: NutationModel) -> Self {
        self.nutation = model;
        self
    }

    /// The nutation model.
    #[must_use]
    pub fn nutation(&self) -> NutationModel {
        self.nutation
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
            tdb: self.tdb.describe().to_owned(),
            ut1: self.ut1.describe(),
            delta_t_policy: match self.delta_t_policy {
                DeltaTPolicy::Strict => "strict".to_owned(),
                DeltaTPolicy::AllowExtrapolation => "allow extrapolation".to_owned(),
            },
            precession: "IAU 2006 (P03)".to_owned(),
            nutation: self.nutation.describe().to_owned(),
        }
    }

    /// The UTC instant of a Gregorian date and clock time; `second` may
    /// reach 60.x during a leap second.
    ///
    /// # Errors
    ///
    /// [`TimeError::UtcBefore1960`], [`TimeError::UtcBeyondTable`] (under
    /// [`UtcPolicy::Strict`]), or [`TimeError::InvalidInput`].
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
    /// Conversions among UTC, TAI and (when it comes from UT1 − UTC) UT1
    /// pass through TAI; all others pass through TT.
    ///
    /// # Errors
    ///
    /// Any error of the models involved, for example
    /// [`TimeError::UtcBeyondTable`] or [`TimeError::DeltaTExtrapolated`].
    pub fn convert(&self, t: Time, to: Scale) -> Result<Time, TimeError> {
        if t.scale == to {
            return Ok(t);
        }
        if self.near_tai(t.scale) && self.near_tai(to) {
            let tai = self.tai_of(t)?;
            return self.tai_to(tai, to);
        }
        let tt = self.tt_of(t)?;
        self.tt_to(tt, to)
    }

    /// ΔT = TT − UT1 at `t`, and how it was obtained. With UT1 from
    /// UT1 − UTC the regime is [`DeltaTRegime::UserSupplied`].
    ///
    /// # Errors
    ///
    /// As [`TimeScales::convert`].
    pub fn delta_t(&self, t: Time) -> Result<DeltaT, TimeError> {
        let tt = self.convert(t, Scale::Tt)?;
        if let Ut1Source::DeltaT(model) = &self.ut1 {
            return model.eval_with_policy(tt.jd, self.delta_t_policy);
        }
        let ut1 = self.convert(tt, Scale::Ut1)?;
        Ok(DeltaT {
            seconds: tt.jd.days_since(ut1.jd) * SECONDS_PER_DAY,
            regime: DeltaTRegime::UserSupplied,
        })
    }

    /// Earth rotation angle (IAU 2000), radians in [0, 2π), at `t`.
    ///
    /// # Errors
    ///
    /// As [`TimeScales::convert`] to UT1.
    pub fn earth_rotation_angle(&self, t: Time) -> Result<f64, TimeError> {
        Ok(sidereal::earth_rotation_angle(
            self.convert(t, Scale::Ut1)?.jd,
        ))
    }

    /// Greenwich mean sidereal time (IAU 2006), radians in [0, 2π), at `t`.
    ///
    /// # Errors
    ///
    /// As [`TimeScales::convert`] to UT1 and TT.
    pub fn gmst(&self, t: Time) -> Result<f64, TimeError> {
        let (ut1, tt) = self.ut1_and_tt(t)?;
        Ok(sidereal::gmst(ut1, tt))
    }

    /// Greenwich apparent sidereal time (IAU 2006 precession and this
    /// value's nutation model), radians in [0, 2π), at `t`.
    ///
    /// # Errors
    ///
    /// As [`TimeScales::convert`] to UT1 and TT.
    pub fn gast(&self, t: Time) -> Result<f64, TimeError> {
        let (ut1, tt) = self.ut1_and_tt(t)?;
        Ok(sidereal::gast(ut1, tt, self.nutation))
    }

    /// The equation of the equinoxes, GAST − GMST, radians in [−π, π).
    ///
    /// # Errors
    ///
    /// As [`TimeScales::convert`] to UT1 and TT.
    pub fn equation_of_equinoxes(&self, t: Time) -> Result<f64, TimeError> {
        let (ut1, tt) = self.ut1_and_tt(t)?;
        Ok(sidereal::equation_of_equinoxes(ut1, tt, self.nutation))
    }

    fn ut1_and_tt(&self, t: Time) -> Result<(JulianDate, JulianDate), TimeError> {
        Ok((
            self.convert(t, Scale::Ut1)?.jd,
            self.convert(t, Scale::Tt)?.jd,
        ))
    }

    /// Whether `scale` converts to and from TAI without passing through TT.
    fn near_tai(&self, scale: Scale) -> bool {
        match scale {
            Scale::Utc | Scale::Tai => true,
            Scale::Ut1 => !matches!(self.ut1, Ut1Source::DeltaT(_)),
            Scale::Tt | Scale::Tdb => false,
        }
    }

    fn tai_of(&self, t: Time) -> Result<JulianDate, TimeError> {
        match t.scale {
            Scale::Utc => self.leap_seconds.utc_to_tai(t.jd, self.utc_policy),
            Scale::Tai => Ok(t.jd),
            Scale::Ut1 if self.near_tai(Scale::Ut1) => self.ut1_to_tai(t.jd),
            _ => self.tt_of(t)?.add_days(-TT_MINUS_TAI / SECONDS_PER_DAY),
        }
    }

    fn tai_to(&self, tai: JulianDate, to: Scale) -> Result<Time, TimeError> {
        let jd = match to {
            Scale::Utc => self.leap_seconds.tai_to_utc(tai, self.utc_policy)?,
            Scale::Tai => tai,
            Scale::Ut1 if self.near_tai(Scale::Ut1) => {
                tai.add_days(self.ut1_minus_tai(tai)? / SECONDS_PER_DAY)?
            }
            _ => return self.tt_to(tai.add_days(TT_MINUS_TAI / SECONDS_PER_DAY)?, to),
        };
        Ok(Time::new(to, jd))
    }

    fn tt_of(&self, t: Time) -> Result<JulianDate, TimeError> {
        let jd = t.jd;
        match t.scale {
            Scale::Tt => Ok(jd),
            Scale::Tdb => {
                // Solve TT + (TDB − TT)(TT) = TDB: the second evaluation
                // leaves an error far below 1e-15 s, so round trips are
                // exact to rounding.
                let tt0 = jd.add_days(-self.tdb.tdb_minus_tt(jd) / SECONDS_PER_DAY)?;
                jd.add_days(-self.tdb.tdb_minus_tt(tt0) / SECONDS_PER_DAY)
            }
            Scale::Ut1 if !self.near_tai(Scale::Ut1) => self.ut1_to_tt_via_delta_t(jd),
            _ => self.tai_of(t)?.add_days(TT_MINUS_TAI / SECONDS_PER_DAY),
        }
    }

    fn tt_to(&self, tt: JulianDate, to: Scale) -> Result<Time, TimeError> {
        let jd = match to {
            Scale::Tt => tt,
            Scale::Tdb => tt.add_days(self.tdb.tdb_minus_tt(tt) / SECONDS_PER_DAY)?,
            Scale::Ut1 if !self.near_tai(Scale::Ut1) => {
                let dt = self
                    .delta_t_model()
                    .eval_with_policy(tt, self.delta_t_policy)?;
                tt.add_days(-dt.seconds / SECONDS_PER_DAY)?
            }
            _ => return self.tai_to(tt.add_days(-TT_MINUS_TAI / SECONDS_PER_DAY)?, to),
        };
        Ok(Time::new(to, jd))
    }

    fn delta_t_model(&self) -> &DeltaTModel {
        match &self.ut1 {
            Ut1Source::DeltaT(m) => m,
            _ => unreachable!("only called when UT1 comes from ΔT"),
        }
    }

    /// Solves UT1 + ΔT(TT) = TT by fixed-point iteration. ΔT changes by
    /// less than 1e-6 s per second, so each step shrinks the error by a
    /// factor of 1e6; four steps reach rounding level even where ΔT is
    /// several hours. The policy is applied to the final TT only.
    fn ut1_to_tt_via_delta_t(&self, ut1: JulianDate) -> Result<JulianDate, TimeError> {
        let model = self.delta_t_model();
        let mut tt = ut1;
        for _ in 0..4 {
            tt = ut1.add_days(model.eval(tt)?.seconds / SECONDS_PER_DAY)?;
        }
        let dt = model.eval_with_policy(tt, self.delta_t_policy)?;
        ut1.add_days(dt.seconds / SECONDS_PER_DAY)
    }

    /// UT1 − TAI in seconds at TAI date `tai`, for UT1 from UT1 − UTC.
    fn ut1_minus_tai(&self, tai: JulianDate) -> Result<f64, TimeError> {
        match &self.ut1 {
            Ut1Source::Dut1(dut1) => {
                let utc = self.leap_seconds.tai_to_utc(tai, self.utc_policy)?;
                Ok(dut1 - self.leap_seconds.tai_minus_utc(utc, self.utc_policy)?)
            }
            Ut1Source::Eop(table) => {
                let mjd = (tai.jd1() - MJD_ZERO) + tai.jd2();
                table.ut1_minus_tai(mjd, &self.leap_seconds)
            }
            Ut1Source::DeltaT(_) => unreachable!("only called when UT1 comes from UT1 - UTC"),
        }
    }

    /// Solves TAI + (UT1 − TAI)(TAI) = UT1; UT1 − TAI changes by less than
    /// 1e-8 s per second (apart from leap seconds with a constant DUT1), so
    /// three steps reach rounding level.
    fn ut1_to_tai(&self, ut1: JulianDate) -> Result<JulianDate, TimeError> {
        let mut tai = ut1;
        for _ in 0..3 {
            tai = ut1.add_days(-self.ut1_minus_tai(tai)? / SECONDS_PER_DAY)?;
        }
        Ok(tai)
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
        let tdb = ts.convert(utc, Scale::Tdb).unwrap();
        let dt = tdb.jd.days_since(tt.jd) * 86_400.0;
        assert!(dt.abs() < 1.7e-3 && dt != 0.0);
        let back = ts.convert(tdb, Scale::Utc).unwrap();
        assert!((back.jd.days_since(utc.jd) * 86_400.0).abs() < 1e-9);
    }

    #[test]
    fn policies_and_report() {
        let late = CalendarDate::new(2030, 1, 1);
        let strict = TimeScales::new().with_utc_policy(UtcPolicy::Strict);
        assert!(matches!(
            strict.utc(late, 0, 0, 0.0),
            Err(TimeError::UtcBeyondTable { .. })
        ));
        assert_eq!(strict.describe().utc_policy, "strict");
        let lenient = TimeScales::new(); // the default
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
    fn ut1_sources() {
        let date = CalendarDate::new(2020, 6, 1);
        // ΔT (default): UT1 = TT − ΔT.
        let ts = TimeScales::new();
        let utc = ts.utc(date, 12, 0, 0.0).unwrap();
        let tt = ts.convert(utc, Scale::Tt).unwrap();
        let ut1 = ts.convert(utc, Scale::Ut1).unwrap();
        let dt = ts.delta_t(utc).unwrap();
        assert_eq!(dt.regime, DeltaTRegime::Observed);
        assert!((tt.jd.days_since(ut1.jd) * 86_400.0 - dt.seconds).abs() < 1e-9);
        // USNO finals2000A: UT1 − UTC = −0.2546335 s on 2020-06-01 and
        // −0.2552518 s on 06-02, so −0.25494 s at noon; the built-in table
        // reproduces daily values within 0.85 ms.
        let dut1 = ut1.jd.days_since(utc.jd) * 86_400.0;
        assert!((dut1 - -0.254_942_7).abs() < 0.85e-3, "{dut1}");
        let back = ts.convert(ut1, Scale::Utc).unwrap();
        assert!((back.jd.days_since(utc.jd) * 86_400.0).abs() < 1e-9);

        // Constant DUT1: UT1 = UTC + DUT1.
        let ts = TimeScales::new().with_ut1_source(Ut1Source::Dut1(-0.25));
        let ut1 = ts.convert(utc, Scale::Ut1).unwrap();
        assert!((ut1.jd.days_since(utc.jd) * 86_400.0 - -0.25).abs() < 1e-9);
        let back = ts.convert(ut1, Scale::Tdb).unwrap();
        let direct = ts.convert(utc, Scale::Tdb).unwrap();
        assert!((back.jd.days_since(direct.jd) * 86_400.0).abs() < 1e-9);
        let dt = ts.delta_t(utc).unwrap();
        assert_eq!(dt.regime, DeltaTRegime::UserSupplied);
        assert!((dt.seconds - (37.0 + 32.184 + 0.25)).abs() < 1e-9);

        // Extrapolated ΔT is used by default and refused under the strict
        // policy, also for UT1 → TT.
        let far = Time::new(Scale::Ut1, JulianDate::new(2_488_069.5, 0.0).unwrap()); // 2100
        let strict = TimeScales::new().with_delta_t_policy(DeltaTPolicy::Strict);
        assert!(matches!(
            strict.convert(far, Scale::Tt),
            Err(TimeError::DeltaTExtrapolated { .. })
        ));
        let lenient = TimeScales::new();
        assert_eq!(lenient.delta_t_policy(), DeltaTPolicy::AllowExtrapolation);
        let tt = lenient.convert(far, Scale::Tt).unwrap();
        let again = lenient.convert(tt, Scale::Ut1).unwrap();
        assert!((again.jd.days_since(far.jd) * 86_400.0).abs() < 1e-9);
        // Deep past: ΔT of hours, still exact round trips.
        let old = Time::new(Scale::Tt, JulianDate::new(1_000_000.5, 0.25).unwrap());
        let ut1 = lenient.convert(old, Scale::Ut1).unwrap();
        let back = lenient.convert(ut1, Scale::Tt).unwrap();
        assert!((back.jd.days_since(old.jd) * 86_400.0).abs() < 1e-9);
        assert!(lenient.describe().ut1.contains("ephetron-"));
    }

    #[test]
    fn sidereal_time() {
        // ERFA t_gst06a: UT1 = TT = MJD 53736.0 → 1.754166137675019159.
        let ts = TimeScales::new().with_ut1_source(Ut1Source::DeltaT(DeltaTModel::Constant(0.0)));
        let t = Time::new(Scale::Tt, JulianDate::new(2_400_000.5, 53_736.0).unwrap());
        assert!((ts.gast(t).unwrap() - 1.754166137675019159).abs() < 1e-12);
        assert!((ts.gmst(t).unwrap() - 1.754174971870091203).abs() < 1e-12);
        let ee = ts.equation_of_equinoxes(t).unwrap();
        assert!((ee - -0.8834195072043790156e-5).abs() < 1e-15);
        let b = ts
            .clone()
            .with_nutation(NutationModel::Iau2000B)
            .gast(t)
            .unwrap();
        // GAST from 2000B differs from 2000A by Δ(Δψ) cos ε: a few mas.
        assert!((b - ts.gast(t).unwrap()).abs() < 1e-8);
        assert_eq!(
            ts.describe().nutation,
            "IAU 2000A, with IAU 2006 adjustments"
        );
    }

    #[test]
    fn scale_names() {
        for s in [Scale::Utc, Scale::Tai, Scale::Tt, Scale::Tdb, Scale::Ut1] {
            assert_eq!(Scale::from_name(s.name()).unwrap(), s);
        }
        assert_eq!(Scale::from_name("TT").unwrap(), Scale::Tt);
        assert!(Scale::from_name("gps").is_err());
    }
}
