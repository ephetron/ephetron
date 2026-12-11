//! Bindings for `ephetron::ephemeris` and the methods of `Ephemeris` in the
//! other modules (ayanamsas, lunar points, houses, rise and set).

use ephetron::ayanamsa::{Ayanamsa, AyanamsaDefinition};
use ephetron::ephemeris::{
    Body, Center, Corrections, Ephemeris, EphemerisError, Frame, PlanetCenter, Position,
};
use ephetron::lunar::LunarPoint;
use ephetron::riseset::{Limb, Observer, Refraction, RiseSetOptions};
use ephetron::time::{JulianDate, Time};
use wasm_bindgen::prelude::*;

use crate::time::{CoreTimeScales, scale};
use crate::{CoreKernelList, err, house_row, house_system, run, single, star};

fn frame(name: &str) -> Result<Frame, JsValue> {
    Frame::from_name(name).map_err(|e| single(&e))
}

fn body(name: &str) -> Result<Body, JsValue> {
    Body::from_name(name).map_err(|e| single(&e))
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

fn time(sc: ephetron::time::Scale, a: f64, b: f64) -> Result<Time, EphemerisError> {
    Ok(Time::new(sc, JulianDate::new(a, b)?))
}

/// Geocentric positions from JPL kernels.
#[wasm_bindgen]
pub struct CoreEphemeris {
    inner: Ephemeris,
}

#[wasm_bindgen]
impl CoreEphemeris {
    /// An ephemeris over `kernels` (later ones take precedence).
    ///
    /// # Errors
    /// `RangeError` for an unknown `planet_center`.
    #[wasm_bindgen(constructor)]
    pub fn new(
        kernels: &CoreKernelList,
        time_scales: &CoreTimeScales,
        planet_center: &str,
    ) -> Result<CoreEphemeris, JsValue> {
        let center = match planet_center {
            "barycenter" => PlanetCenter::SystemBarycenter,
            "body" => PlanetCenter::BodyCenter,
            _ => {
                return Err(err(
                    "RangeError",
                    format!("planetCenter must be 'barycenter' or 'body', got {planet_center:?}"),
                ));
            }
        };
        Ok(CoreEphemeris {
            inner: Ephemeris::new(kernels.kernels.clone(), time_scales.inner.clone())
                .with_planet_center(center),
        })
    }

    /// Planet centre, apparent-place chain.
    #[must_use]
    pub fn describe(&self) -> Vec<String> {
        let r = self.inner.describe();
        vec![r.planet_center, r.apparent_place]
    }

    /// Barycentric position (km) and velocity (km/s) of a NAIF body.
    ///
    /// # Errors
    /// `KernelError` if the kernels do not cover it.
    #[wasm_bindgen(js_name = barycentricState)]
    pub fn barycentric_state(&self, target: i32, et: f64) -> Result<Vec<f64>, JsValue> {
        self.inner
            .barycentric_state(target, et)
            .map(|s| s.to_vec())
            .map_err(|e| single(&e))
    }

    /// Geocentric positions: 6 outputs.
    ///
    /// # Errors
    /// Kernel and time errors.
    #[allow(clippy::too_many_arguments)]
    pub fn position(
        &self,
        body_name: &str,
        jd1: &[f64],
        jd2: &[f64],
        scale_name: &str,
        light_time: bool,
        deflection: bool,
        aberration: bool,
        frame_name: &str,
    ) -> Result<Vec<f64>, JsValue> {
        let b = body(body_name)?;
        let corr = Corrections {
            light_time,
            deflection,
            aberration,
        };
        let (sc, fr) = (scale(scale_name)?, frame(frame_name)?);
        let eph = &self.inner;
        run([jd1, jd2], |[x, y]| {
            Ok::<_, EphemerisError>(row(&eph.position(b, time(sc, x, y)?, corr, fr)?))
        })
    }

    /// Positions seen from `center_name` ("geocentric", "topocentric",
    /// "heliocentric" or "barycentric"): 6 outputs. `latitude`,
    /// `longitude` and `height` are used only for "topocentric".
    ///
    /// # Errors
    /// `RangeError` for an unknown centre; kernel and time errors.
    #[wasm_bindgen(js_name = positionFrom)]
    #[allow(clippy::too_many_arguments)]
    pub fn position_from(
        &self,
        body_name: &str,
        jd1: &[f64],
        jd2: &[f64],
        scale_name: &str,
        center_name: &str,
        latitude: &[f64],
        longitude: &[f64],
        height: &[f64],
        light_time: bool,
        deflection: bool,
        aberration: bool,
        frame_name: &str,
    ) -> Result<Vec<f64>, JsValue> {
        let b = body(body_name)?;
        let corr = Corrections {
            light_time,
            deflection,
            aberration,
        };
        let (sc, fr) = (scale(scale_name)?, frame(frame_name)?);
        let topocentric = match center_name {
            "topocentric" => true,
            "geocentric" | "heliocentric" | "barycentric" => false,
            _ => {
                return Err(err(
                    "RangeError",
                    format!(
                        "center must be 'geocentric', 'topocentric', 'heliocentric' or \
                         'barycentric', got {center_name:?}"
                    ),
                ));
            }
        };
        let eph = &self.inner;
        run(
            [jd1, jd2, latitude, longitude, height],
            |[x, y, lat, lon, h]| {
                let center = match center_name {
                    _ if topocentric => Center::Topocentric(Observer {
                        latitude: lat,
                        longitude: lon,
                        height: h,
                    }),
                    "heliocentric" => Center::Heliocentric,
                    "barycentric" => Center::Barycentric,
                    _ => Center::Geocentric,
                };
                Ok::<_, EphemerisError>(row(&eph.position_from(
                    b,
                    time(sc, x, y)?,
                    &center,
                    corr,
                    fr,
                )?))
            },
        )
    }

    /// Star places: 6 outputs. `star_data` as returned by `spica()`.
    ///
    /// # Errors
    /// Kernel and time errors.
    #[wasm_bindgen(js_name = starPosition)]
    #[allow(clippy::too_many_arguments)]
    pub fn star_position(
        &self,
        star_name: String,
        star_data: &[f64],
        jd1: &[f64],
        jd2: &[f64],
        scale_name: &str,
        deflection: bool,
        aberration: bool,
        frame_name: &str,
    ) -> Result<Vec<f64>, JsValue> {
        let s = star(star_name, star_data)?;
        let corr = Corrections {
            light_time: true,
            deflection,
            aberration,
        };
        let (sc, fr) = (scale(scale_name)?, frame(frame_name)?);
        let eph = &self.inner;
        run([jd1, jd2], |[x, y]| {
            Ok::<_, EphemerisError>(row(&eph.star_position(&s, time(sc, x, y)?, corr, fr)?))
        })
    }

    /// Lunar nodes and apogees: 6 outputs.
    ///
    /// # Errors
    /// `RangeError` for a frame that is not an ecliptic of date; kernel and
    /// time errors.
    #[wasm_bindgen(js_name = lunarPoint)]
    pub fn lunar_point(
        &self,
        point_name: &str,
        jd1: &[f64],
        jd2: &[f64],
        scale_name: &str,
        frame_name: &str,
    ) -> Result<Vec<f64>, JsValue> {
        let point = LunarPoint::from_name(point_name).map_err(|e| single(&e))?;
        let (sc, fr) = (scale(scale_name)?, frame(frame_name)?);
        if !matches!(fr, Frame::MeanEclipticOfDate | Frame::TrueEclipticOfDate) {
            return Err(err(
                "RangeError",
                format!("lunar points are given in an ecliptic of date, not {frame_name:?}"),
            ));
        }
        let eph = &self.inner;
        run([jd1, jd2], |[x, y]| {
            Ok::<_, EphemerisError>(row(&eph.lunar_point(point, time(sc, x, y)?, fr)?))
        })
    }

    /// Mean and true-equinox ayanamsa (radians): 2 outputs. `kind` and
    /// `a`–`d` as in the Python `_core.Ephemeris.ayanamsa`; for "star",
    /// `star_name` and `star_data` give the star and `b` its longitude.
    ///
    /// # Errors
    /// `RangeError` for an unknown definition; kernel and time errors.
    #[allow(clippy::too_many_arguments)]
    pub fn ayanamsa(
        &self,
        kind: &str,
        name: &str,
        a: f64,
        b: f64,
        c: f64,
        d: f64,
        star_name: Option<String>,
        star_data: Option<Vec<f64>>,
        jd1: &[f64],
        jd2: &[f64],
        scale_name: &str,
    ) -> Result<Vec<f64>, JsValue> {
        let definition = match (kind, star_name, star_data) {
            ("named", _, _) => {
                Ayanamsa::from_name(name)
                    .map_err(|e| single(&e))?
                    .definition
            }
            ("precessing", _, _) => AyanamsaDefinition::Precessing {
                epoch_jd: a,
                value: b,
            },
            ("precessing-true", _, _) => AyanamsaDefinition::PrecessingTrue {
                epoch_jd: a,
                value: b,
            },
            ("linear", _, _) => AyanamsaDefinition::Linear {
                zero_year: a,
                rate: b,
            },
            ("quadratic", _, _) => AyanamsaDefinition::Quadratic {
                epoch_jd: a,
                value: b,
                rate: c,
                acceleration: d,
            },
            ("star", Some(n), Some(data)) => AyanamsaDefinition::Star {
                star: Box::new(star(n, &data)?),
                longitude: b,
            },
            _ => {
                return Err(err(
                    "RangeError",
                    format!("invalid ayanamsa definition {kind:?}"),
                ));
            }
        };
        let ay = Ayanamsa {
            name: name.to_owned(),
            definition,
        };
        let sc = scale(scale_name)?;
        let eph = &self.inner;
        run([jd1, jd2], |[x, y]| {
            let v = eph.ayanamsa(&ay, time(sc, x, y)?)?;
            Ok::<_, EphemerisError>([v.mean, v.true_equinox])
        })
    }

    /// Houses for times and places: 16 outputs (cusps 1–12, Ascendant, MC,
    /// ARMC, Vertex).
    ///
    /// # Errors
    /// `HouseError` where the system is undefined; kernel and time errors.
    pub fn houses(
        &self,
        system: &str,
        jd1: &[f64],
        jd2: &[f64],
        scale_name: &str,
        latitude: &[f64],
        longitude: &[f64],
    ) -> Result<Vec<f64>, JsValue> {
        let (sys, sc) = (house_system(system)?, scale(scale_name)?);
        let eph = &self.inner;
        run([jd1, jd2, latitude, longitude], |[x, y, lat, lon]| {
            let observer = Observer {
                latitude: lat,
                longitude: lon,
                height: 0.0,
            };
            Ok::<_, EphemerisError>(house_row(&eph.houses(time(sc, x, y)?, &observer, sys)?))
        })
    }

    /// Topocentric azimuth, altitude and distance: 3 outputs.
    ///
    /// # Errors
    /// Kernel and time errors.
    #[allow(clippy::too_many_arguments)]
    pub fn horizontal(
        &self,
        body_name: &str,
        jd1: &[f64],
        jd2: &[f64],
        scale_name: &str,
        latitude: &[f64],
        longitude: &[f64],
        height: &[f64],
        light_time: bool,
        deflection: bool,
        aberration: bool,
    ) -> Result<Vec<f64>, JsValue> {
        let (b, sc) = (body(body_name)?, scale(scale_name)?);
        let corr = Corrections {
            light_time,
            deflection,
            aberration,
        };
        let eph = &self.inner;
        run(
            [jd1, jd2, latitude, longitude, height],
            |[x, y, lat, lon, h]| {
                let obs = Observer {
                    latitude: lat,
                    longitude: lon,
                    height: h,
                };
                let p = eph.horizontal(b, time(sc, x, y)?, &obs, corr)?;
                Ok::<_, EphemerisError>([p.azimuth, p.altitude, p.distance])
            },
        )
    }

    /// The events of one day: rise, transit, set and lower transit as
    /// (jd1, jd2) pairs in the start's scale (NaN when absent), then always
    /// above and always below (1 or 0). Refraction is Bennett with
    /// `pressure_hpa` and `temperature_c` unless `refraction` is false.
    ///
    /// # Errors
    /// `RangeError` for an unknown limb; kernel and time errors.
    #[wasm_bindgen(js_name = riseTransitSet)]
    #[allow(clippy::too_many_arguments)]
    pub fn rise_transit_set(
        &self,
        body_name: &str,
        jd1: f64,
        jd2: f64,
        scale_name: &str,
        latitude: f64,
        longitude: f64,
        height: f64,
        limb: &str,
        refraction: bool,
        pressure_hpa: f64,
        temperature_c: f64,
        horizon: f64,
    ) -> Result<Vec<f64>, JsValue> {
        let (b, sc) = (body(body_name)?, scale(scale_name)?);
        let limb = match limb {
            "center" => Limb::Center,
            "upper" => Limb::Upper,
            "lower" => Limb::Lower,
            _ => {
                return Err(err(
                    "RangeError",
                    format!("limb must be 'center', 'upper' or 'lower', got {limb:?}"),
                ));
            }
        };
        let mut options = RiseSetOptions::default();
        options.limb = limb;
        options.refraction = if refraction {
            Refraction::Bennett {
                pressure_hpa,
                temperature_c,
            }
        } else {
            Refraction::None
        };
        options.horizon = horizon;
        let observer = Observer {
            latitude,
            longitude,
            height,
        };
        let r = time(sc, jd1, jd2)
            .and_then(|start| self.inner.rise_transit_set(b, start, &observer, &options))
            .map_err(|e| single(&e))?;
        let mut out = Vec::with_capacity(10);
        for t in [r.rise, r.transit, r.set, r.lower_transit] {
            match t {
                Some(t) => out.extend([t.jd.jd1(), t.jd.jd2()]),
                None => out.extend([f64::NAN, f64::NAN]),
            }
        }
        out.push(f64::from(u8::from(r.always_above)));
        out.push(f64::from(u8::from(r.always_below)));
        Ok(out)
    }

    /// The equation of time, radians.
    ///
    /// # Errors
    /// Kernel and time errors.
    #[wasm_bindgen(js_name = equationOfTime)]
    pub fn equation_of_time(
        &self,
        jd1: &[f64],
        jd2: &[f64],
        scale_name: &str,
    ) -> Result<Vec<f64>, JsValue> {
        let sc = scale(scale_name)?;
        let eph = &self.inner;
        run([jd1, jd2], |[x, y]| {
            Ok::<_, EphemerisError>([eph.equation_of_time(time(sc, x, y)?)?])
        })
    }
}
