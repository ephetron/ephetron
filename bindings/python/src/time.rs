//! Bindings for `ephetron::time`.

use ephetron::time::{Calendar, CalendarDate, TimeError as CoreTimeError, hms, seconds_of_day};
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

pub fn to_py_err(msg: String, e: &CoreTimeError) -> PyErr {
    // Range errors get their own subclasses as their variants are added.
    let _ = e;
    TimeError::new_err(msg)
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
            let jd = ephetron::time::JulianDate::new(a, b)?;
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
            let jd = ephetron::time::JulianDate::new(a, b)?;
            Ok([jd.jd1(), jd.jd2()])
        },
        to_py_err,
    )?;
    Ok((a, b))
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("TimeError", m.py().get_type::<TimeError>())?;
    m.add(
        "GREGORIAN_REFORM_JDN",
        ephetron::time::calendar::GREGORIAN_REFORM_JDN,
    )?;
    m.add_function(wrap_pyfunction!(jd_from_calendar, m)?)?;
    m.add_function(wrap_pyfunction!(calendar_from_jd, m)?)?;
    m.add_function(wrap_pyfunction!(normalize_jd, m)?)?;
    Ok(())
}
