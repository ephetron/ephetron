//! Bindings for `ephetron::time` and the time functions of `ephetron::earth`.

use std::sync::Arc;

use ephetron::earth::NutationModel;
use ephetron::time::{
    Calendar, CalendarDate, DeltaTModel, DeltaTPolicy, DeltaTRegime, DeltaTTable, EopTable,
    JulianDate, LeapSecondTable, Scale, Time, TimeError, TimeScales, Ut1Source, UtcPolicy, hms,
    seconds_of_day,
};
use wasm_bindgen::prelude::*;

use crate::{err, run, single};

pub(crate) fn scale(name: &str) -> Result<Scale, JsValue> {
    Scale::from_name(name).map_err(|e| err("RangeError", e))
}

pub(crate) fn nutation_model(name: &str) -> Result<NutationModel, JsValue> {
    match name {
        "iau2000a" => Ok(NutationModel::Iau2000A),
        "iau2000b" => Ok(NutationModel::Iau2000B),
        _ => Err(err(
            "RangeError",
            format!("nutation must be 'iau2000a' or 'iau2000b', got {name:?}"),
        )),
    }
}

fn calendar(kind: &str, first_gregorian_jdn: f64) -> Result<Calendar, JsValue> {
    match kind {
        "gregorian" => Ok(Calendar::Gregorian),
        "julian" => Ok(Calendar::Julian),
        "mixed" => Ok(Calendar::Mixed {
            first_gregorian_jdn: integer(first_gregorian_jdn, "first_gregorian_jdn")
                .map_err(|e| single(&e))?,
        }),
        _ => Err(err("RangeError", format!("unknown calendar {kind:?}"))),
    }
}

fn integer<T: TryFrom<i64>>(x: f64, what: &str) -> Result<T, TimeError> {
    // Integral values within ±2^53 convert to i64 exactly.
    if x.fract() != 0.0 || x.abs() > 9.007_199_254_740_992e15 {
        return Err(TimeError::InvalidInput(format!(
            "{what} must be an integer, got {x}"
        )));
    }
    #[allow(clippy::cast_possible_truncation)]
    let i = x as i64;
    T::try_from(i).map_err(|_| TimeError::InvalidInput(format!("{what} {x} is out of range")))
}

fn date_row(date: CalendarDate, h: u8, m: u8, s: f64) -> [f64; 6] {
    // Years are bounded by ±10^6, so the conversion is exact.
    #[allow(clippy::cast_precision_loss)]
    let year = date.year as f64;
    [
        year,
        date.month.into(),
        date.day.into(),
        h.into(),
        m.into(),
        s,
    ]
}

/// Calendar date and time of day → two-part Julian date: 2 outputs.
///
/// # Errors
/// `TimeError` for dates that do not exist.
#[wasm_bindgen(js_name = jdFromCalendar)]
#[allow(clippy::too_many_arguments)]
pub fn jd_from_calendar(
    year: &[f64],
    month: &[f64],
    day: &[f64],
    hour: &[f64],
    minute: &[f64],
    second: &[f64],
    calendar_kind: &str,
    first_gregorian_jdn: f64,
) -> Result<Vec<f64>, JsValue> {
    let cal = calendar(calendar_kind, first_gregorian_jdn)?;
    run(
        [year, month, day, hour, minute, second],
        |[y, mo, d, h, mi, s]| {
            let date = CalendarDate::new(
                integer(y, "year")?,
                integer(mo, "month")?,
                integer(d, "day")?,
            );
            let sod = seconds_of_day(integer(h, "hour")?, integer(mi, "minute")?, s)?;
            let jd = cal.to_julian_date(date, sod)?;
            Ok::<_, TimeError>([jd.jd1(), jd.jd2()])
        },
    )
}

/// Two-part Julian date → calendar date and time of day: 6 outputs.
///
/// # Errors
/// `TimeError` for invalid dates.
#[wasm_bindgen(js_name = calendarFromJd)]
pub fn calendar_from_jd(
    jd1: &[f64],
    jd2: &[f64],
    calendar_kind: &str,
    first_gregorian_jdn: f64,
) -> Result<Vec<f64>, JsValue> {
    let cal = calendar(calendar_kind, first_gregorian_jdn)?;
    run([jd1, jd2], |[a, b]| {
        let (date, sod) = cal.from_julian_date(JulianDate::new(a, b)?)?;
        let (h, m, s) = hms(sod)?;
        Ok::<_, TimeError>(date_row(date, h, m, s))
    })
}

/// Normalised two-part Julian dates: 2 outputs.
///
/// # Errors
/// `TimeError` for non-finite or out-of-range dates.
#[wasm_bindgen(js_name = normalizeJd)]
pub fn normalize_jd(jd1: &[f64], jd2: &[f64]) -> Result<Vec<f64>, JsValue> {
    run([jd1, jd2], |[a, b]| {
        let jd = JulianDate::new(a, b)?;
        Ok::<_, TimeError>([jd.jd1(), jd.jd2()])
    })
}

/// TDB − TT in seconds (Fairhead & Bretagnon 1990, with topocentric terms).
///
/// # Errors
/// `TimeError` for invalid dates.
#[wasm_bindgen(js_name = tdbMinusTt)]
pub fn tdb_minus_tt(
    jd1: &[f64],
    jd2: &[f64],
    ut: &[f64],
    elong: &[f64],
    u: &[f64],
    v: &[f64],
) -> Result<Vec<f64>, JsValue> {
    run([jd1, jd2, ut, elong, u, v], |[a, b, ut, elong, u, v]| {
        let jd = JulianDate::new(a, b)?;
        Ok::<_, TimeError>([ephetron::time::tdb::tdb_minus_tt(jd, ut, elong, u, v)])
    })
}

/// The Gregorian reform's first day, as a Julian day number.
#[wasm_bindgen(js_name = gregorianReformJdn)]
#[must_use]
pub fn gregorian_reform_jdn() -> f64 {
    // A small integer: exact.
    #[allow(clippy::cast_precision_loss)]
    let jdn = ephetron::time::calendar::GREGORIAN_REFORM_JDN as f64;
    jdn
}

fn regime_code(r: DeltaTRegime) -> f64 {
    match r {
        DeltaTRegime::Observed => 0.0,
        DeltaTRegime::Predicted => 1.0,
        DeltaTRegime::Reconstructed => 2.0,
        DeltaTRegime::Extrapolated => 3.0,
        DeltaTRegime::UserSupplied => 4.0,
    }
}

/// The models and policies for converting between time scales.
#[wasm_bindgen]
pub struct CoreTimeScales {
    pub(crate) inner: TimeScales,
}

#[wasm_bindgen]
impl CoreTimeScales {
    /// See the Python `_core.TimeScales`: the ΔT model is a name, a
    /// constant or a table (years, seconds, name); UT1 comes from ΔT, a
    /// constant UT1 − UTC or a table (MJD, UT1 − UTC, name).
    ///
    /// # Errors
    /// `RangeError` for invalid settings; `TimeError` for invalid tables.
    #[wasm_bindgen(constructor)]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        utc_policy: &str,
        leap_second_file_text: Option<String>,
        delta_t_model: &str,
        delta_t_constant: Option<f64>,
        delta_t_years: Option<Vec<f64>>,
        delta_t_seconds: Option<Vec<f64>>,
        delta_t_name: Option<String>,
        delta_t_extrapolation: bool,
        dut1: Option<f64>,
        eop_mjd: Option<Vec<f64>>,
        eop_dut1: Option<Vec<f64>>,
        eop_name: Option<String>,
        nutation: &str,
    ) -> Result<CoreTimeScales, JsValue> {
        let policy = match utc_policy {
            "error" => UtcPolicy::Strict,
            "assume_no_new_leap_seconds" => UtcPolicy::AssumeNoNewLeapSeconds,
            _ => {
                return Err(err(
                    "RangeError",
                    format!(
                        "utcBeyondTable must be 'error' or 'assume_no_new_leap_seconds', got \
                         {utc_policy:?}"
                    ),
                ));
            }
        };
        let mut inner = TimeScales::new().with_utc_policy(policy);
        if let Some(text) = leap_second_file_text {
            let table = LeapSecondTable::from_iers_file(&text).map_err(|e| single(&e))?;
            inner = inner.with_leap_seconds(Arc::new(table));
        }
        let model = match (delta_t_constant, delta_t_years, delta_t_seconds) {
            (Some(v), None, None) if v.is_finite() => DeltaTModel::Constant(v),
            (Some(v), None, None) => {
                return Err(err("RangeError", format!("ΔT must be finite, got {v}")));
            }
            (None, Some(years), Some(seconds)) => DeltaTModel::Table(Arc::new(
                DeltaTTable::new(
                    years,
                    seconds,
                    delta_t_name.unwrap_or_else(|| "user".into()),
                )
                .map_err(|e| single(&e))?,
            )),
            (None, None, None) => match delta_t_model {
                "builtin" => DeltaTModel::Builtin,
                "espenak-meeus-2006" => DeltaTModel::EspenakMeeus2006,
                _ => {
                    return Err(err(
                        "RangeError",
                        format!(
                            "deltaT must be 'builtin', 'espenak-meeus-2006', a number or a \
                             DeltaTTable, got {delta_t_model:?}"
                        ),
                    ));
                }
            },
            _ => return Err(err("RangeError", "give one ΔT model")),
        };
        let source = match (dut1, eop_mjd, eop_dut1) {
            (None, None, None) => Ut1Source::DeltaT(model),
            (Some(v), None, None) if v.is_finite() => Ut1Source::Dut1(v),
            (Some(v), None, None) => {
                return Err(err(
                    "RangeError",
                    format!("UT1 - UTC must be finite, got {v}"),
                ));
            }
            (None, Some(mjd), Some(values)) => Ut1Source::Eop(Arc::new(
                EopTable::new(mjd, values, eop_name.unwrap_or_else(|| "user".into()))
                    .map_err(|e| single(&e))?,
            )),
            _ => return Err(err("RangeError", "give one source of UT1 - UTC")),
        };
        inner = inner
            .with_ut1_source(source)
            .with_nutation(nutation_model(nutation)?)
            .with_delta_t_policy(if delta_t_extrapolation {
                DeltaTPolicy::AllowExtrapolation
            } else {
                DeltaTPolicy::Strict
            });
        Ok(CoreTimeScales { inner })
    }

    /// Leap seconds, UTC policy, TDB, UT1, ΔT policy, precession, nutation.
    #[must_use]
    pub fn describe(&self) -> Vec<String> {
        let r = self.inner.describe();
        vec![
            r.leap_seconds,
            r.utc_policy,
            r.tdb,
            r.ut1,
            r.delta_t_policy,
            r.precession,
            r.nutation,
        ]
    }

    /// An Earth rotation angle, radians: `kind` is "era", "gmst", "gast"
    /// or "ee" (equation of the equinoxes).
    ///
    /// # Errors
    /// Time errors from the conversions.
    pub fn angle(
        &self,
        jd1: &[f64],
        jd2: &[f64],
        scale_name: &str,
        kind: &str,
    ) -> Result<Vec<f64>, JsValue> {
        let sc = scale(scale_name)?;
        let f: fn(&TimeScales, Time) -> Result<f64, TimeError> = match kind {
            "era" => TimeScales::earth_rotation_angle,
            "gmst" => TimeScales::gmst,
            "gast" => TimeScales::gast,
            "ee" => TimeScales::equation_of_equinoxes,
            _ => return Err(err("RangeError", format!("unknown angle {kind:?}"))),
        };
        let ts = &self.inner;
        run([jd1, jd2], |[a, b]| {
            Ok::<_, TimeError>([f(ts, Time::new(sc, JulianDate::new(a, b)?))?])
        })
    }

    /// ΔT in seconds and its regime code: 2 outputs.
    ///
    /// # Errors
    /// `DeltaTRangeError` and other time errors.
    #[wasm_bindgen(js_name = deltaT)]
    pub fn delta_t(&self, jd1: &[f64], jd2: &[f64], scale_name: &str) -> Result<Vec<f64>, JsValue> {
        let sc = scale(scale_name)?;
        let ts = &self.inner;
        run([jd1, jd2], |[a, b]| {
            let dt = ts.delta_t(Time::new(sc, JulianDate::new(a, b)?))?;
            Ok::<_, TimeError>([dt.seconds, regime_code(dt.regime)])
        })
    }

    /// Times converted between scales: 2 outputs.
    ///
    /// # Errors
    /// Time errors from the conversion.
    pub fn convert(
        &self,
        jd1: &[f64],
        jd2: &[f64],
        from: &str,
        to: &str,
    ) -> Result<Vec<f64>, JsValue> {
        let (from, to) = (scale(from)?, scale(to)?);
        let ts = &self.inner;
        run([jd1, jd2], |[a, b]| {
            let t = ts.convert(Time::new(from, JulianDate::new(a, b)?), to)?;
            Ok::<_, TimeError>([t.jd.jd1(), t.jd.jd2()])
        })
    }

    /// UTC instants from Gregorian dates and clock times: 2 outputs.
    ///
    /// # Errors
    /// `UtcRangeError` and other time errors.
    pub fn utc(
        &self,
        year: &[f64],
        month: &[f64],
        day: &[f64],
        hour: &[f64],
        minute: &[f64],
        second: &[f64],
    ) -> Result<Vec<f64>, JsValue> {
        let ts = &self.inner;
        run(
            [year, month, day, hour, minute, second],
            |[y, mo, d, h, mi, s]| {
                let date = CalendarDate::new(
                    integer(y, "year")?,
                    integer(mo, "month")?,
                    integer(d, "day")?,
                );
                let t = ts.utc(date, integer(h, "hour")?, integer(mi, "minute")?, s)?;
                Ok::<_, TimeError>([t.jd.jd1(), t.jd.jd2()])
            },
        )
    }

    /// Gregorian date and clock time of UTC instants: 6 outputs.
    ///
    /// # Errors
    /// `UtcRangeError` and other time errors.
    #[wasm_bindgen(js_name = utcToCalendar)]
    pub fn utc_to_calendar(&self, jd1: &[f64], jd2: &[f64]) -> Result<Vec<f64>, JsValue> {
        let ts = &self.inner;
        run([jd1, jd2], |[a, b]| {
            let t = Time::new(Scale::Utc, JulianDate::new(a, b)?);
            let (date, h, m, s) = ts.utc_to_calendar(t)?;
            Ok::<_, TimeError>(date_row(date, h, m, s))
        })
    }
}
