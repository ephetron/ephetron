//! Bindings for `ephetron::riseset`.

use ephetron::ephemeris::Corrections;
use ephetron::riseset::{Limb, Observer, Refraction, RiseSetOptions};
use ephetron::time::{JulianDate, Time};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::batch::{In, Out, run};
use crate::ephemeris::{PyEphemeris, body, scale, to_py_err};

/// An event as (jd1, jd2), or None.
type Event = Option<(f64, f64)>;

fn event(t: Option<Time>) -> Event {
    t.map(|t| (t.jd.jd1(), t.jd.jd2()))
}

#[pymethods]
impl PyEphemeris {
    #[allow(clippy::too_many_arguments)]
    fn horizontal<'py>(
        &self,
        py: Python<'py>,
        body_name: &str,
        jd1: In<'py>,
        jd2: In<'py>,
        scale_name: &str,
        latitude: In<'py>,
        longitude: In<'py>,
        height: In<'py>,
        light_time: bool,
        deflection: bool,
        aberration: bool,
    ) -> PyResult<(Out<'py>, Out<'py>, Out<'py>)> {
        let (b, sc) = (body(body_name)?, scale(scale_name)?);
        let corr = Corrections {
            light_time,
            deflection,
            aberration,
        };
        let eph = &self.inner;
        let [az, alt, dist] = run(
            py,
            [&jd1, &jd2, &latitude, &longitude, &height],
            |[x, y, lat, lon, h]| {
                let t = Time::new(sc, JulianDate::new(x, y)?);
                let obs = Observer {
                    latitude: lat,
                    longitude: lon,
                    height: h,
                };
                let p = eph.horizontal(b, t, &obs, corr)?;
                Ok([p.azimuth, p.altitude, p.distance])
            },
            to_py_err,
        )?;
        Ok((az, alt, dist))
    }

    /// Events as (rise, transit, set, lower transit, always above, always
    /// below); each time is (jd1, jd2) in the start's scale, or None.
    /// `refraction` is None or (pressure hPa, temperature °C).
    #[allow(clippy::too_many_arguments)]
    fn rise_transit_set(
        &self,
        py: Python<'_>,
        body_name: &str,
        jd1: f64,
        jd2: f64,
        scale_name: &str,
        latitude: f64,
        longitude: f64,
        height: f64,
        limb: &str,
        refraction: Option<(f64, f64)>,
        horizon: f64,
    ) -> PyResult<(Event, Event, Event, Event, bool, bool)> {
        let (b, sc) = (body(body_name)?, scale(scale_name)?);
        let limb = match limb {
            "center" => Limb::Center,
            "upper" => Limb::Upper,
            "lower" => Limb::Lower,
            _ => {
                return Err(PyValueError::new_err(format!(
                    "limb must be 'center', 'upper' or 'lower', got {limb:?}"
                )));
            }
        };
        let refraction = match refraction {
            None => Refraction::None,
            Some((pressure_hpa, temperature_c)) => Refraction::Bennett {
                pressure_hpa,
                temperature_c,
            },
        };
        let mut options = RiseSetOptions::default();
        options.limb = limb;
        options.refraction = refraction;
        options.horizon = horizon;
        let observer = Observer {
            latitude,
            longitude,
            height,
        };
        let eph = &self.inner;
        let r = py
            .detach(|| {
                let start = Time::new(sc, JulianDate::new(jd1, jd2)?);
                eph.rise_transit_set(b, start, &observer, &options)
            })
            .map_err(|e| to_py_err(e.to_string(), &e))?;
        Ok((
            event(r.rise),
            event(r.transit),
            event(r.set),
            event(r.lower_transit),
            r.always_above,
            r.always_below,
        ))
    }

    fn equation_of_time<'py>(
        &self,
        py: Python<'py>,
        jd1: In<'py>,
        jd2: In<'py>,
        scale_name: &str,
    ) -> PyResult<Out<'py>> {
        let sc = scale(scale_name)?;
        let eph = &self.inner;
        let [e] = run(
            py,
            [&jd1, &jd2],
            |[x, y]| Ok([eph.equation_of_time(Time::new(sc, JulianDate::new(x, y)?))?]),
            to_py_err,
        )?;
        Ok(e)
    }
}

/// Bennett refraction (radians) at apparent altitudes (radians).
#[pyfunction]
fn refraction<'py>(
    py: Python<'py>,
    apparent_altitude: In<'py>,
    pressure_hpa: f64,
    temperature_c: f64,
) -> PyResult<Out<'py>> {
    let model = Refraction::Bennett {
        pressure_hpa,
        temperature_c,
    };
    let [r] = run(
        py,
        [&apparent_altitude],
        |[h]| Ok([model.at_apparent_altitude(h)?]),
        to_py_err,
    )?;
    Ok(r)
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(refraction, m)?)?;
    Ok(())
}
