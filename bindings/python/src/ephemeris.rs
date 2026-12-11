//! Bindings for `ephetron::ephemeris`.

use std::collections::BTreeMap;

use ephetron::ayanamsa::{Ayanamsa, AyanamsaDefinition};
use ephetron::ephemeris::{
    Body, Center, Corrections, Ephemeris, EphemerisError, Frame, PlanetCenter, Position,
};
use ephetron::lunar::LunarPoint;
use ephetron::riseset::Observer;
use ephetron::stars::Star;
use ephetron::time::{JulianDate, Scale, Time};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::PySpk;
use crate::batch::{In, Out, run};
use crate::time::PyTimeScales;

pub fn to_py_err(msg: String, e: &EphemerisError) -> PyErr {
    match e {
        EphemerisError::Time(te) => crate::time::to_py_err(msg, te),
        EphemerisError::Kernel(_) => crate::KernelError::new_err(msg),
        _ => PyValueError::new_err(msg),
    }
}

fn value_err(e: &EphemerisError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

pub fn scale(name: &str) -> PyResult<Scale> {
    Scale::from_name(name).map_err(|e| PyValueError::new_err(e.to_string()))
}

pub fn frame(name: &str) -> PyResult<Frame> {
    Frame::from_name(name).map_err(|e| value_err(&e))
}

pub fn body(name: &str) -> PyResult<Body> {
    Body::from_name(name).map_err(|e| value_err(&e))
}

/// Star catalogue data as passed from Python: name, ra, dec,
/// `pm_ra_cos_dec`, `pm_dec`, parallax, radial velocity, epoch (JD).
pub type StarTuple = (String, f64, f64, f64, f64, f64, f64, f64);

pub fn star(s: StarTuple) -> Star {
    let (name, ra, dec, pm_ra_cos_dec, pm_dec, parallax, radial_velocity, epoch_jd) = s;
    Star {
        name,
        ra,
        dec,
        pm_ra_cos_dec,
        pm_dec,
        parallax,
        radial_velocity,
        epoch_jd,
    }
}

/// The built-in Spica entry.
#[pyfunction]
fn spica() -> StarTuple {
    let s = Star::spica();
    (
        s.name,
        s.ra,
        s.dec,
        s.pm_ra_cos_dec,
        s.pm_dec,
        s.parallax,
        s.radial_velocity,
        s.epoch_jd,
    )
}

fn row(p: &Position) -> [f64; 6] {
    [
        p.longitude,
        p.latitude,
        p.distance,
        p.longitude_speed,
        p.latitude_speed,
        p.distance_speed,
    ]
}

/// Six output arrays of a position.
pub type PositionArrays<'py> = (Out<'py>, Out<'py>, Out<'py>, Out<'py>, Out<'py>, Out<'py>);

/// Geocentric positions from JPL kernels.
#[pyclass(name = "Ephemeris", module = "ephetron._core", frozen)]
pub struct PyEphemeris {
    pub(crate) inner: Ephemeris,
}

#[pymethods]
impl PyEphemeris {
    #[new]
    fn new(
        kernels: Vec<PyRef<'_, PySpk>>,
        time_scales: PyRef<'_, PyTimeScales>,
        planet_center: &str,
    ) -> PyResult<Self> {
        let center = match planet_center {
            "barycenter" => PlanetCenter::SystemBarycenter,
            "body" => PlanetCenter::BodyCenter,
            _ => {
                return Err(PyValueError::new_err(format!(
                    "planet_center must be 'barycenter' or 'body', got {planet_center:?}"
                )));
            }
        };
        let kernels = kernels.iter().map(|k| k.inner.clone()).collect();
        Ok(PyEphemeris {
            inner: Ephemeris::new(kernels, time_scales.inner.clone()).with_planet_center(center),
        })
    }

    fn describe(&self) -> BTreeMap<&'static str, String> {
        let r = self.inner.describe();
        BTreeMap::from([
            ("planet_center", r.planet_center),
            ("apparent_place", r.apparent_place),
        ])
    }

    /// Barycentric position (km) and velocity (km/s) of a NAIF body at
    /// `et`, TDB seconds past J2000.
    fn barycentric_state(
        &self,
        py: Python<'_>,
        target: i32,
        et: f64,
    ) -> PyResult<([f64; 3], [f64; 3])> {
        let s = py
            .detach(|| self.inner.barycentric_state(target, et))
            .map_err(|e| crate::to_py_err(&e))?;
        Ok(([s[0], s[1], s[2]], [s[3], s[4], s[5]]))
    }

    #[allow(clippy::too_many_arguments)]
    fn position<'py>(
        &self,
        py: Python<'py>,
        body_name: &str,
        jd1: In<'py>,
        jd2: In<'py>,
        scale_name: &str,
        light_time: bool,
        deflection: bool,
        aberration: bool,
        frame_name: &str,
    ) -> PyResult<PositionArrays<'py>> {
        let b = body(body_name)?;
        let corr = Corrections {
            light_time,
            deflection,
            aberration,
        };
        let (sc, fr) = (scale(scale_name)?, frame(frame_name)?);
        let eph = &self.inner;
        let [a, b_, c, d, e, f] = run(
            py,
            [&jd1, &jd2],
            |[x, y]| {
                let t = Time::new(sc, JulianDate::new(x, y)?);
                Ok(row(&eph.position(b, t, corr, fr)?))
            },
            to_py_err,
        )?;
        Ok((a, b_, c, d, e, f))
    }

    /// Positions seen from `center_name` ("geocentric", "topocentric",
    /// "heliocentric" or "barycentric"); `latitude`, `longitude` and
    /// `height` are used only for "topocentric".
    #[allow(clippy::too_many_arguments)]
    fn position_from<'py>(
        &self,
        py: Python<'py>,
        body_name: &str,
        jd1: In<'py>,
        jd2: In<'py>,
        scale_name: &str,
        center_name: &str,
        latitude: In<'py>,
        longitude: In<'py>,
        height: In<'py>,
        light_time: bool,
        deflection: bool,
        aberration: bool,
        frame_name: &str,
    ) -> PyResult<PositionArrays<'py>> {
        let b = body(body_name)?;
        let corr = Corrections {
            light_time,
            deflection,
            aberration,
        };
        let (sc, fr) = (scale(scale_name)?, frame(frame_name)?);
        let center = |lat, lon, h| match center_name {
            "geocentric" => Ok(Center::Geocentric),
            "topocentric" => Ok(Center::Topocentric(Observer {
                latitude: lat,
                longitude: lon,
                height: h,
            })),
            "heliocentric" => Ok(Center::Heliocentric),
            "barycentric" => Ok(Center::Barycentric),
            _ => Err(PyValueError::new_err(format!(
                "center must be 'geocentric', 'topocentric', 'heliocentric' or \
                 'barycentric', got {center_name:?}"
            ))),
        };
        center(0.0, 0.0, 0.0)?;
        let eph = &self.inner;
        let [a, b_, c, d, e, f] = run(
            py,
            [&jd1, &jd2, &latitude, &longitude, &height],
            |[x, y, lat, lon, h]| {
                let t = Time::new(sc, JulianDate::new(x, y)?);
                let ctr = center(lat, lon, h).expect("checked above");
                Ok(row(&eph.position_from(b, t, &ctr, corr, fr)?))
            },
            to_py_err,
        )?;
        Ok((a, b_, c, d, e, f))
    }

    #[allow(clippy::too_many_arguments)]
    fn star_position<'py>(
        &self,
        py: Python<'py>,
        star_data: StarTuple,
        jd1: In<'py>,
        jd2: In<'py>,
        scale_name: &str,
        deflection: bool,
        aberration: bool,
        frame_name: &str,
    ) -> PyResult<PositionArrays<'py>> {
        let s = star(star_data);
        let corr = Corrections {
            light_time: true,
            deflection,
            aberration,
        };
        let (sc, fr) = (scale(scale_name)?, frame(frame_name)?);
        let eph = &self.inner;
        let [a, b, c, d, e, f] = run(
            py,
            [&jd1, &jd2],
            |[x, y]| {
                let t = Time::new(sc, JulianDate::new(x, y)?);
                Ok(row(&eph.star_position(&s, t, corr, fr)?))
            },
            to_py_err,
        )?;
        Ok((a, b, c, d, e, f))
    }

    fn lunar_point<'py>(
        &self,
        py: Python<'py>,
        point_name: &str,
        jd1: In<'py>,
        jd2: In<'py>,
        scale_name: &str,
        frame_name: &str,
    ) -> PyResult<PositionArrays<'py>> {
        let point = LunarPoint::from_name(point_name).map_err(|e| value_err(&e))?;
        let (sc, fr) = (scale(scale_name)?, frame(frame_name)?);
        if !matches!(fr, Frame::MeanEclipticOfDate | Frame::TrueEclipticOfDate) {
            return Err(PyValueError::new_err(format!(
                "lunar points are given in an ecliptic of date, not {frame_name:?}"
            )));
        }
        let eph = &self.inner;
        let [a, b, c, d, e, f] = run(
            py,
            [&jd1, &jd2],
            |[x, y]| {
                let t = Time::new(sc, JulianDate::new(x, y)?);
                Ok(row(&eph.lunar_point(point, t, fr)?))
            },
            to_py_err,
        )?;
        Ok((a, b, c, d, e, f))
    }

    /// Mean and true-equinox ayanamsa (radians). `kind` is "named" (with
    /// `name`), "precessing" (`a` = epoch JD TT, `b` = mean value),
    /// "precessing-true" (`a` = epoch JD TT, `b` = true value), "linear"
    /// (`a` = zero year, `b` = rate per Julian year), "quadratic" (`a` =
    /// epoch JD TT, `b` = value, `c` = rate, `d` = acceleration) or "star"
    /// (`star_data`, `b` = sidereal longitude).
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (kind, name, a, b, c, d, star_data, jd1, jd2, scale_name))]
    fn ayanamsa<'py>(
        &self,
        py: Python<'py>,
        kind: &str,
        name: &str,
        a: f64,
        b: f64,
        c: f64,
        d: f64,
        star_data: Option<StarTuple>,
        jd1: In<'py>,
        jd2: In<'py>,
        scale_name: &str,
    ) -> PyResult<(Out<'py>, Out<'py>)> {
        let definition = match (kind, star_data) {
            ("named", _) => {
                Ayanamsa::from_name(name)
                    .map_err(|e| value_err(&e))?
                    .definition
            }
            ("precessing", _) => AyanamsaDefinition::Precessing {
                epoch_jd: a,
                value: b,
            },
            ("precessing-true", _) => AyanamsaDefinition::PrecessingTrue {
                epoch_jd: a,
                value: b,
            },
            ("linear", _) => AyanamsaDefinition::Linear {
                zero_year: a,
                rate: b,
            },
            ("quadratic", _) => AyanamsaDefinition::Quadratic {
                epoch_jd: a,
                value: b,
                rate: c,
                acceleration: d,
            },
            ("star", Some(st)) => AyanamsaDefinition::Star {
                star: Box::new(star(st)),
                longitude: b,
            },
            _ => {
                return Err(PyValueError::new_err(format!(
                    "invalid ayanamsa definition {kind:?}"
                )));
            }
        };
        let ay = Ayanamsa {
            name: name.to_owned(),
            definition,
        };
        let sc = scale(scale_name)?;
        let eph = &self.inner;
        let [m, t_] = run(
            py,
            [&jd1, &jd2],
            |[x, y]| {
                let t = Time::new(sc, JulianDate::new(x, y)?);
                let v = eph.ayanamsa(&ay, t)?;
                Ok([v.mean, v.true_equinox])
            },
            to_py_err,
        )?;
        Ok((m, t_))
    }
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyEphemeris>()?;
    m.add_function(wrap_pyfunction!(spica, m)?)?;
    Ok(())
}
