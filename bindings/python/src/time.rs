//! Bindings for `ephetron::time`.

use std::collections::BTreeMap;
use std::sync::Arc;

use ephetron::time::{
    Calendar, CalendarDate, JulianDate, LeapSecondTable, Scale, Time, TimeError as CoreTimeError,
    TimeScales, UtcPolicy, hms, seconds_of_day,
};
use pyo3::create_exception;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::batch::{In, Out, run};

create_exception!(
    _core,
    TimeError,
    PyValueError,
    "An invalid date, or a time outside the range of a time scale or model."
);

create_exception!(
    _core,
    UtcRangeError,
    TimeError,
    "A UTC date before 1960 or beyond the leap-second table's expiry."
);

pub fn to_py_err(msg: String, e: &CoreTimeError) -> PyErr {
    match e {
        CoreTimeError::UtcBefore1960 { .. } | CoreTimeError::UtcBeyondTable { .. } => {
            UtcRangeError::new_err(msg)
        }
        _ => TimeError::new_err(msg),
    }
}

fn single_err(e: &CoreTimeError) -> PyErr {
    to_py_err(e.to_string(), e)
}

fn scale(name: &str) -> PyResult<Scale> {
    Scale::from_name(name).map_err(|e| PyValueError::new_err(e.to_string()))
}

fn calendar(kind: &str, first_gregorian_jdn: i64) -> PyResult<Calendar> {
    match kind {
        "gregorian" => Ok(Calendar::Gregorian),
        "julian" => Ok(Calendar::Julian),
        "mixed" => Ok(Calendar::Mixed {
            first_gregorian_jdn,
        }),
        _ => Err(PyValueError::new_err(format!("unknown calendar {kind:?}"))),
    }
}

fn integer<T: TryFrom<i64>>(x: f64, what: &str) -> Result<T, CoreTimeError> {
    // Integral values within ±2^53 convert to i64 exactly.
    if x.fract() != 0.0 || x.abs() > 9.007_199_254_740_992e15 {
        return Err(CoreTimeError::InvalidInput(format!(
            "{what} must be an integer, got {x}"
        )));
    }
    #[allow(clippy::cast_possible_truncation)]
    let i = x as i64;
    T::try_from(i).map_err(|_| CoreTimeError::InvalidInput(format!("{what} {x} is out of range")))
}

/// Calendar date and time of day → two-part Julian date.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn jd_from_calendar<'py>(
    py: Python<'py>,
    year: In<'py>,
    month: In<'py>,
    day: In<'py>,
    hour: In<'py>,
    minute: In<'py>,
    second: In<'py>,
    calendar_kind: &str,
    first_gregorian_jdn: i64,
) -> PyResult<(Out<'py>, Out<'py>)> {
    let cal = calendar(calendar_kind, first_gregorian_jdn)?;
    let [jd1, jd2] = run(
        py,
        [&year, &month, &day, &hour, &minute, &second],
        |[y, mo, d, h, mi, s]| {
            let date = CalendarDate::new(
                integer(y, "year")?,
                integer(mo, "month")?,
                integer(d, "day")?,
            );
            let sod = seconds_of_day(integer(h, "hour")?, integer(mi, "minute")?, s)?;
            let jd = cal.to_julian_date(date, sod)?;
            Ok([jd.jd1(), jd.jd2()])
        },
        to_py_err,
    )?;
    Ok((jd1, jd2))
}

/// Two-part Julian date → calendar date and time of day.
#[pyfunction]
pub fn calendar_from_jd<'py>(
    py: Python<'py>,
    jd1: In<'py>,
    jd2: In<'py>,
    calendar_kind: &str,
    first_gregorian_jdn: i64,
) -> PyResult<(Out<'py>, Out<'py>, Out<'py>, Out<'py>, Out<'py>, Out<'py>)> {
    let cal = calendar(calendar_kind, first_gregorian_jdn)?;
    let [y, mo, d, h, mi, s] = run(
        py,
        [&jd1, &jd2],
        |[a, b]| {
            let jd = JulianDate::new(a, b)?;
            let (date, sod) = cal.from_julian_date(jd)?;
            let (h, m, s) = hms(sod)?;
            // Years are bounded by ±10^6, so the conversion is exact.
            #[allow(clippy::cast_precision_loss)]
            let year = date.year as f64;
            Ok([
                year,
                date.month.into(),
                date.day.into(),
                h.into(),
                m.into(),
                s,
            ])
        },
        to_py_err,
    )?;
    Ok((y, mo, d, h, mi, s))
}

/// Normalises two-part Julian dates (`jd1` at midnight, `jd2` in [0, 1)).
#[pyfunction]
pub fn normalize_jd<'py>(
    py: Python<'py>,
    jd1: In<'py>,
    jd2: In<'py>,
) -> PyResult<(Out<'py>, Out<'py>)> {
    let [a, b] = run(
        py,
        [&jd1, &jd2],
        |[a, b]| {
            let jd = JulianDate::new(a, b)?;
            Ok([jd.jd1(), jd.jd2()])
        },
        to_py_err,
    )?;
    Ok((a, b))
}

/// The models and policies for converting between time scales.
#[pyclass(name = "TimeScales", module = "ephetron._core", frozen)]
pub struct PyTimeScales {
    inner: TimeScales,
}

#[pymethods]
impl PyTimeScales {
    #[new]
    #[pyo3(signature = (utc_policy, leap_second_file_text=None))]
    fn new(utc_policy: &str, leap_second_file_text: Option<&str>) -> PyResult<Self> {
        let policy = match utc_policy {
            "error" => UtcPolicy::Strict,
            "assume_no_new_leap_seconds" => UtcPolicy::AssumeNoNewLeapSeconds,
            _ => {
                return Err(PyValueError::new_err(format!(
                    "utc_beyond_table must be 'error' or 'assume_no_new_leap_seconds', got \
                     {utc_policy:?}"
                )));
            }
        };
        let mut inner = TimeScales::new().with_utc_policy(policy);
        if let Some(text) = leap_second_file_text {
            let table = LeapSecondTable::from_iers_file(text).map_err(|e| single_err(&e))?;
            inner = inner.with_leap_seconds(Arc::new(table));
        }
        Ok(PyTimeScales { inner })
    }

    fn describe(&self) -> BTreeMap<&'static str, String> {
        let r = self.inner.describe();
        BTreeMap::from([
            ("leap_seconds", r.leap_seconds),
            ("utc_policy", r.utc_policy),
            ("tdb", r.tdb),
        ])
    }

    fn convert<'py>(
        &self,
        py: Python<'py>,
        jd1: In<'py>,
        jd2: In<'py>,
        from: &str,
        to: &str,
    ) -> PyResult<(Out<'py>, Out<'py>)> {
        let (from, to) = (scale(from)?, scale(to)?);
        let ts = &self.inner;
        let [a, b] = run(
            py,
            [&jd1, &jd2],
            |[a, b]| {
                let t = ts.convert(Time::new(from, JulianDate::new(a, b)?), to)?;
                Ok([t.jd.jd1(), t.jd.jd2()])
            },
            to_py_err,
        )?;
        Ok((a, b))
    }

    #[allow(clippy::too_many_arguments)]
    fn utc<'py>(
        &self,
        py: Python<'py>,
        year: In<'py>,
        month: In<'py>,
        day: In<'py>,
        hour: In<'py>,
        minute: In<'py>,
        second: In<'py>,
    ) -> PyResult<(Out<'py>, Out<'py>)> {
        let ts = &self.inner;
        let [a, b] = run(
            py,
            [&year, &month, &day, &hour, &minute, &second],
            |[y, mo, d, h, mi, s]| {
                let date = CalendarDate::new(
                    integer(y, "year")?,
                    integer(mo, "month")?,
                    integer(d, "day")?,
                );
                let t = ts.utc(date, integer(h, "hour")?, integer(mi, "minute")?, s)?;
                Ok([t.jd.jd1(), t.jd.jd2()])
            },
            to_py_err,
        )?;
        Ok((a, b))
    }

    fn utc_to_calendar<'py>(
        &self,
        py: Python<'py>,
        jd1: In<'py>,
        jd2: In<'py>,
    ) -> PyResult<(Out<'py>, Out<'py>, Out<'py>, Out<'py>, Out<'py>, Out<'py>)> {
        let ts = &self.inner;
        let [y, mo, d, h, mi, s] = run(
            py,
            [&jd1, &jd2],
            |[a, b]| {
                let t = Time::new(Scale::Utc, JulianDate::new(a, b)?);
                let (date, h, m, s) = ts.utc_to_calendar(t)?;
                #[allow(clippy::cast_precision_loss)]
                let year = date.year as f64;
                Ok([
                    year,
                    date.month.into(),
                    date.day.into(),
                    h.into(),
                    m.into(),
                    s,
                ])
            },
            to_py_err,
        )?;
        Ok((y, mo, d, h, mi, s))
    }
}

/// TDB − TT in seconds (Fairhead & Bretagnon 1990, with topocentric terms).
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn tdb_minus_tt<'py>(
    py: Python<'py>,
    jd1: In<'py>,
    jd2: In<'py>,
    ut: In<'py>,
    elong: In<'py>,
    u: In<'py>,
    v: In<'py>,
) -> PyResult<Out<'py>> {
    let [out] = run(
        py,
        [&jd1, &jd2, &ut, &elong, &u, &v],
        |[a, b, ut, elong, u, v]| {
            let jd = JulianDate::new(a, b)?;
            Ok([ephetron::time::tdb::tdb_minus_tt(jd, ut, elong, u, v)])
        },
        to_py_err,
    )?;
    Ok(out)
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(tdb_minus_tt, m)?)?;
    m.add("TimeError", m.py().get_type::<TimeError>())?;
    m.add("UtcRangeError", m.py().get_type::<UtcRangeError>())?;
    m.add_class::<PyTimeScales>()?;
    m.add(
        "GREGORIAN_REFORM_JDN",
        ephetron::time::calendar::GREGORIAN_REFORM_JDN,
    )?;
    m.add_function(wrap_pyfunction!(jd_from_calendar, m)?)?;
    m.add_function(wrap_pyfunction!(calendar_from_jd, m)?)?;
    m.add_function(wrap_pyfunction!(normalize_jd, m)?)?;
    Ok(())
}
