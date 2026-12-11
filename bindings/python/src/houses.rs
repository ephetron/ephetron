//! Bindings for `ephetron::houses`.

use ephetron::ephemeris::EphemerisError;
use ephetron::houses::{HouseError as CoreHouseError, HouseSystem, Houses, houses};
use ephetron::riseset::Observer;
use ephetron::time::{JulianDate, Time};
use pyo3::create_exception;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::batch::{In, Out, run};
use crate::ephemeris::{PyEphemeris, scale};

create_exception!(
    ephetron,
    HouseError,
    PyValueError,
    "A house system is undefined at this latitude and time."
);

fn house_err(msg: String, e: &CoreHouseError) -> PyErr {
    match e {
        CoreHouseError::PolarLatitude { .. } => HouseError::new_err(msg),
        _ => PyValueError::new_err(msg),
    }
}

fn eph_err(msg: String, e: &EphemerisError) -> PyErr {
    match e {
        EphemerisError::Houses(h) => house_err(msg, h),
        _ => crate::ephemeris::to_py_err(msg, e),
    }
}

fn system(name: &str) -> PyResult<HouseSystem> {
    HouseSystem::from_name(name).map_err(|e| PyValueError::new_err(e.to_string()))
}

fn row(h: &Houses) -> [f64; 16] {
    let mut out = [0.0; 16];
    out[..12].copy_from_slice(&h.cusps);
    out[12] = h.ascendant;
    out[13] = h.midheaven;
    out[14] = h.armc;
    out[15] = h.vertex;
    out
}

/// Sixteen arrays: cusps 1 to 12, Ascendant, MC, ARMC, Vertex.
pub type HouseArrays<'py> = Vec<Out<'py>>;

/// Houses from ARMC, latitude and obliquity (radians).
#[pyfunction]
fn houses_from_armc<'py>(
    py: Python<'py>,
    armc: In<'py>,
    latitude: In<'py>,
    obliquity: In<'py>,
    system_name: &str,
) -> PyResult<HouseArrays<'py>> {
    let sys = system(system_name)?;
    let out = run(
        py,
        [&armc, &latitude, &obliquity],
        |[a, l, e]| Ok(row(&houses(a, l, e, sys)?)),
        house_err,
    )?;
    Ok(out.into_iter().collect())
}

#[pymethods]
impl PyEphemeris {
    #[allow(clippy::too_many_arguments)]
    fn houses<'py>(
        &self,
        py: Python<'py>,
        system_name: &str,
        jd1: In<'py>,
        jd2: In<'py>,
        scale_name: &str,
        latitude: In<'py>,
        longitude: In<'py>,
    ) -> PyResult<HouseArrays<'py>> {
        let (sys, sc) = (system(system_name)?, scale(scale_name)?);
        let eph = &self.inner;
        let out = run(
            py,
            [&jd1, &jd2, &latitude, &longitude],
            |[a, b, lat, lon]| {
                let t = Time::new(sc, JulianDate::new(a, b)?);
                let observer = Observer {
                    latitude: lat,
                    longitude: lon,
                    height: 0.0,
                };
                Ok(row(&eph.houses(t, &observer, sys)?))
            },
            eph_err,
        )?;
        Ok(out.into_iter().collect())
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("HouseError", m.py().get_type::<HouseError>())?;
    m.add_function(wrap_pyfunction!(houses_from_armc, m)?)?;
    Ok(())
}
