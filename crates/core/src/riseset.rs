//! Topocentric horizontal coordinates, rising, setting and meridian
//! transits, and the equation of time.
//!
//! **Observer.** Geodetic latitude, east longitude and height above the
//! WGS 84 ellipsoid. Its position in the true equator and equinox of date
//! is the Earth-fixed position turned by the apparent sidereal time; polar
//! motion is neglected (it moves the zenith by at most about 0.3″, which
//! shifts a rising time by at most about 0.02 s at ±60° latitude).
//!
//! **Topocentric apparent place.** The chain of
//! [`crate::ephemeris`] (light-time, deflection by the Sun, aberration)
//! evaluated for the observer: light-time from the observer, aberration
//! with the observer's velocity (the Earth's plus the diurnal rotation).
//! Altitude is measured from the plane perpendicular to the geodetic
//! zenith; azimuth from north through east.
//!
//! **Refraction.** G. G. Bennett, *J. Navigation* 35, 255 (1982): for an
//! apparent altitude `h` (degrees), `R = cot(h + 7.31/(h + 4.4))` minutes
//! of arc, scaled by `(P/1010)·283/(273 + T)` for pressure `P` (hPa) and
//! temperature `T` (°C). An event happens when the chosen point of the disc
//! (centre, upper or lower limb) has the apparent altitude `horizon`
//! (default 0); the true altitude sought is therefore
//! `horizon − R(horizon) ∓ semidiameter`.
//!
//! **Search.** Over one day from the start time: the altitude and hour
//! angle are sampled every 10 minutes and each sign change is refined to
//! 1e-9 day (0.1 ms) by the Illinois method. A body that grazes the
//! horizon between two samples (within 10 minutes) can be missed; this
//! does not happen for the Sun and planets below ±60° latitude.
//!
//! **Equation of time**: apparent minus mean solar time, i.e. the
//! Greenwich hour angle of the apparent Sun plus 12 h, minus UT1.

use std::f64::consts::{PI, TAU};

use crate::astrometry::{AU_KM, Vector3, dot, rotate, to_spherical};
use crate::earth::sidereal::{normalize_0_2pi, normalize_pm_pi};
use crate::ephemeris::{BaryState, Body, Corrections, Ephemeris, EphemerisError, Frame};
use crate::time::{JulianDate, Scale, Time};

/// WGS 84 equatorial radius, km.
pub const WGS84_A_KM: f64 = 6378.137;
/// WGS 84 flattening.
pub const WGS84_F: f64 = 1.0 / 298.257223563;
/// Earth rotation rate, radians per day of UT1 (IERS Conventions 2010,
/// eq. 5.15: the rate of the Earth rotation angle).
const EARTH_ROTATION_PER_DAY: f64 = TAU * 1.00273781191135448;
/// Sampling step of the event search, days (10 minutes).
const SEARCH_STEP_DAYS: f64 = 10.0 / 1440.0;
/// Convergence tolerance of event times, days.
const EVENT_TOLERANCE_DAYS: f64 = 1e-9;

/// A place on the Earth.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Observer {
    /// Geodetic latitude, radians.
    pub latitude: f64,
    /// East longitude, radians.
    pub longitude: f64,
    /// Height above the WGS 84 ellipsoid, metres.
    pub height: f64,
}

impl Observer {
    /// Earth-fixed position, km (WGS 84).
    #[must_use]
    pub fn earth_fixed_km(&self) -> Vector3 {
        let e2 = WGS84_F * (2.0 - WGS84_F);
        let (sp, cp) = self.latitude.sin_cos();
        let (sl, cl) = self.longitude.sin_cos();
        let n = WGS84_A_KM / (1.0 - e2 * sp * sp).sqrt();
        let h = self.height / 1000.0;
        [
            (n + h) * cp * cl,
            (n + h) * cp * sl,
            (n * (1.0 - e2) + h) * sp,
        ]
    }

    pub(crate) fn check(&self) -> Result<(), EphemerisError> {
        if !(self.latitude.is_finite() && self.longitude.is_finite() && self.height.is_finite())
            || self.latitude.abs() > PI / 2.0
        {
            return Err(EphemerisError::InvalidInput(format!(
                "invalid observer: latitude {}, longitude {}, height {}",
                self.latitude, self.longitude, self.height
            )));
        }
        Ok(())
    }
}

/// Atmospheric refraction for events.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Refraction {
    /// No refraction (airless).
    None,
    /// Bennett (1982), scaled for pressure (hPa) and temperature (°C).
    Bennett {
        /// Air pressure at the observer, hPa.
        pressure_hpa: f64,
        /// Air temperature at the observer, °C.
        temperature_c: f64,
    },
}

impl Refraction {
    /// Bennett with standard conditions, 1010 hPa and 10 °C (about 34.5′
    /// at the horizon).
    pub const STANDARD: Refraction = Refraction::Bennett {
        pressure_hpa: 1010.0,
        temperature_c: 10.0,
    };

    /// Refraction (apparent minus true altitude, radians) at apparent
    /// altitude `apparent` (radians).
    ///
    /// # Errors
    ///
    /// [`EphemerisError::InvalidInput`] below an apparent altitude of −2°,
    /// where the formula is not valid, or for invalid conditions.
    pub fn at_apparent_altitude(self, apparent: f64) -> Result<f64, EphemerisError> {
        match self {
            Refraction::None => Ok(0.0),
            Refraction::Bennett {
                pressure_hpa,
                temperature_c,
            } => {
                let h = apparent.to_degrees();
                if !(h >= -2.0 && pressure_hpa >= 0.0 && temperature_c > -273.15) {
                    return Err(EphemerisError::InvalidInput(format!(
                        "refraction needs an apparent altitude of at least -2° and valid \
                         conditions; got {h}°, {pressure_hpa} hPa, {temperature_c} °C"
                    )));
                }
                let arcmin = 1.0 / (h + 7.31 / (h + 4.4)).to_radians().tan();
                let k = (pressure_hpa / 1010.0) * (283.0 / (273.0 + temperature_c));
                Ok((arcmin * k / 60.0).to_radians())
            }
        }
    }
}

impl Default for Refraction {
    fn default() -> Self {
        Refraction::STANDARD
    }
}

/// The point of the disc whose rising or setting is sought.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Limb {
    /// The centre.
    Center,
    /// The upper limb (the usual definition of sunrise and moonrise).
    #[default]
    Upper,
    /// The lower limb.
    Lower,
}

/// Options for rising and setting.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct RiseSetOptions {
    /// The point of the disc.
    pub limb: Limb,
    /// The refraction model.
    pub refraction: Refraction,
    /// The apparent altitude of the horizon, radians (0 for the ideal
    /// horizon; negative for the dip seen from a height).
    pub horizon: f64,
}

impl Default for RiseSetOptions {
    fn default() -> Self {
        RiseSetOptions {
            limb: Limb::Upper,
            refraction: Refraction::STANDARD,
            horizon: 0.0,
        }
    }
}

/// Topocentric horizontal coordinates (airless).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Horizontal {
    /// Azimuth from north through east, radians in [0, 2π).
    pub azimuth: f64,
    /// Altitude above the horizon plane, radians (no refraction).
    pub altitude: f64,
    /// Distance from the observer, au.
    pub distance: f64,
}

/// The events of one day.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct RiseTransitSet {
    /// First rising in the window.
    pub rise: Option<Time>,
    /// First upper meridian transit.
    pub transit: Option<Time>,
    /// First setting.
    pub set: Option<Time>,
    /// First lower meridian transit.
    pub lower_transit: Option<Time>,
    /// The point stayed above the horizon all day (circumpolar).
    pub always_above: bool,
    /// The point stayed below the horizon all day (never rose).
    pub always_below: bool,
}

/// Mean radius of a body, km (IAU WGCCRE 2015: Archinal et al., *Celest.
/// Mech. Dyn. Astron.* 130, 22 (2018); the Sun's IAU 2015 nominal radius).
#[must_use]
pub fn mean_radius_km(body: Body) -> f64 {
    match body {
        Body::Sun => 695700.0,
        Body::Moon => 1737.4,
        Body::Mercury => 2439.4,
        Body::Venus => 6051.8,
        Body::Mars => 3389.5,
        Body::Jupiter => 69911.0,
        Body::Saturn => 58232.0,
        Body::Uranus => 25362.0,
        Body::Neptune => 24622.0,
        Body::Pluto => 1188.3,
        Body::Earth => 6371.0084,
    }
}

fn not_earth(body: Body) -> Result<(), EphemerisError> {
    if body == Body::Earth {
        return Err(EphemerisError::InvalidInput(
            "the Earth has no position seen from the Earth".to_owned(),
        ));
    }
    Ok(())
}

/// One topocentric evaluation: altitude, azimuth, hour angle, distance.
struct Topo {
    altitude: f64,
    azimuth: f64,
    hour_angle: f64,
    distance: f64,
}

/// Illinois (modified regula falsi) root of `f` on `[a, b]`, where `fa` and
/// `fb` have opposite signs.
fn illinois(
    mut a: f64,
    mut b: f64,
    mut fa: f64,
    mut fb: f64,
    f: &impl Fn(f64) -> Result<f64, EphemerisError>,
) -> Result<f64, EphemerisError> {
    let mut side = 0;
    for _ in 0..100 {
        let c = (a * fb - b * fa) / (fb - fa);
        if (b - a).abs() < EVENT_TOLERANCE_DAYS {
            return Ok(c);
        }
        let fc = f(c)?;
        if fc == 0.0 {
            return Ok(c);
        }
        if (fc < 0.0) == (fb < 0.0) {
            b = c;
            fb = fc;
            if side == -1 {
                fa /= 2.0;
            }
            side = -1;
        } else {
            a = c;
            fa = fc;
            if side == 1 {
                fb /= 2.0;
            }
            side = 1;
        }
    }
    Ok(f64::midpoint(a, b))
}

impl Ephemeris {
    /// The observer's GCRS position (au) and velocity (au/day) relative to
    /// the geocentre, and the true-of-date matrix and GAST, at a TT date.
    pub(crate) fn observer_state(
        &self,
        observer: &Observer,
        tt: JulianDate,
    ) -> Result<(BaryState, crate::earth::Matrix3, f64), EphemerisError> {
        let ts = self.time_scales();
        let gast = ts.gast(Time::new(Scale::Tt, tt))?;
        let m = Frame::TrueEquatorOfDate.matrix(tt, ts.nutation());
        let r = observer.earth_fixed_km();
        let (sg, cg) = gast.sin_cos();
        let r_tod = [
            (cg * r[0] - sg * r[1]) / AU_KM,
            (sg * r[0] + cg * r[1]) / AU_KM,
            r[2] / AU_KM,
        ];
        let v_tod = [
            -EARTH_ROTATION_PER_DAY * r_tod[1],
            EARTH_ROTATION_PER_DAY * r_tod[0],
            0.0,
        ];
        let mt = transpose(&m);
        Ok((
            BaryState {
                position: rotate(&mt, &r_tod),
                velocity: rotate(&mt, &v_tod),
            },
            m,
            gast,
        ))
    }

    fn topocentric(
        &self,
        target: i32,
        observer: &Observer,
        tt: JulianDate,
        corrections: Corrections,
    ) -> Result<Topo, EphemerisError> {
        let at = self.instant(tt)?;
        let (obs, m, gast) = self.observer_state(observer, tt)?;
        let v = self.observed_vector(target, at.tdb, corrections, Some(&obs))?;
        let tod = rotate(&m, &v);
        let (ra, dec) = to_spherical(&tod);
        let h = normalize_pm_pi(gast + observer.longitude - ra);
        let (sp, cp) = observer.latitude.sin_cos();
        let (sd, cd) = dec.sin_cos();
        let (sh, ch) = h.sin_cos();
        let altitude = (sp * sd + cp * cd * ch).clamp(-1.0, 1.0).asin();
        let azimuth = normalize_0_2pi((-sh * cd).atan2(sd * cp - cd * ch * sp));
        Ok(Topo {
            altitude,
            azimuth,
            hour_angle: h,
            distance: dot(&tod, &tod).sqrt(),
        })
    }

    /// Topocentric azimuth and (airless) altitude of `body` at `t`.
    ///
    /// # Errors
    ///
    /// As [`Ephemeris::position`]; [`EphemerisError::InvalidInput`] for an
    /// invalid observer or the Earth.
    pub fn horizontal(
        &self,
        body: Body,
        t: Time,
        observer: &Observer,
        corrections: Corrections,
    ) -> Result<Horizontal, EphemerisError> {
        observer.check()?;
        not_earth(body)?;
        let tt = self.time_scales().convert(t, Scale::Tt)?.jd;
        let p = self.topocentric(
            body.naif_id(self.planet_center()),
            observer,
            tt,
            corrections,
        )?;
        Ok(Horizontal {
            azimuth: p.azimuth,
            altitude: p.altitude,
            distance: p.distance,
        })
    }

    /// Rising, upper and lower transit, and setting of `body` in the day
    /// starting at `start`. Event times are in the time scale of `start`.
    ///
    /// # Errors
    ///
    /// As [`Ephemeris::position`]; [`EphemerisError::InvalidInput`] for an
    /// invalid observer or options, or the Earth.
    pub fn rise_transit_set(
        &self,
        body: Body,
        start: Time,
        observer: &Observer,
        options: &RiseSetOptions,
    ) -> Result<RiseTransitSet, EphemerisError> {
        observer.check()?;
        not_earth(body)?;
        let ts = self.time_scales();
        let t0 = ts.convert(start, Scale::Tt)?.jd;
        let target = body.naif_id(self.planet_center());
        let radius = mean_radius_km(body) / AU_KM;
        let limb = match options.limb {
            Limb::Center => 0.0,
            Limb::Upper => 1.0,
            Limb::Lower => -1.0,
        };
        let goal = options.horizon - options.refraction.at_apparent_altitude(options.horizon)?;
        let corr = Corrections::APPARENT;
        let eval = |dt: f64| -> Result<Topo, EphemerisError> {
            self.topocentric(target, observer, t0.add_days(dt)?, corr)
        };
        let alt_fn = |p: &Topo| p.altitude + limb * (radius / p.distance).asin() - goal;
        let f_alt = |dt: f64| -> Result<f64, EphemerisError> { Ok(alt_fn(&eval(dt)?)) };
        let f_ha = |dt: f64| -> Result<f64, EphemerisError> { Ok(eval(dt)?.hour_angle) };
        let f_lower = |dt: f64| -> Result<f64, EphemerisError> {
            Ok(normalize_pm_pi(eval(dt)?.hour_angle - PI))
        };

        let n = 144;
        let mut samples = Vec::with_capacity(n + 1);
        for k in 0..=n {
            #[allow(clippy::cast_precision_loss)]
            let dt = k as f64 * SEARCH_STEP_DAYS;
            let p = eval(dt)?;
            samples.push((dt, alt_fn(&p), p.hour_angle));
        }
        let mut out = RiseTransitSet {
            rise: None,
            transit: None,
            set: None,
            lower_transit: None,
            always_above: false,
            always_below: false,
        };
        let to_time = |dt: f64| -> Result<Time, EphemerisError> {
            Ok(ts.convert(Time::new(Scale::Tt, t0.add_days(dt)?), start.scale)?)
        };
        for w in samples.windows(2) {
            let ((a, fa, ha), (b, fb, hb)) = (w[0], w[1]);
            if out.rise.is_none() && fa < 0.0 && fb >= 0.0 {
                out.rise = Some(to_time(illinois(a, b, fa, fb, &f_alt)?)?);
            }
            if out.set.is_none() && fa >= 0.0 && fb < 0.0 {
                out.set = Some(to_time(illinois(a, b, fa, fb, &f_alt)?)?);
            }
            if out.transit.is_none() && ha < 0.0 && hb >= 0.0 && ha > -PI / 2.0 {
                out.transit = Some(to_time(illinois(a, b, ha, hb, &f_ha)?)?);
            }
            let (la, lb) = (normalize_pm_pi(ha - PI), normalize_pm_pi(hb - PI));
            if out.lower_transit.is_none() && la < 0.0 && lb >= 0.0 && la > -PI / 2.0 {
                out.lower_transit = Some(to_time(illinois(a, b, la, lb, &f_lower)?)?);
            }
        }
        if out.rise.is_none() && out.set.is_none() {
            out.always_above = samples.iter().all(|s| s.1 >= 0.0);
            out.always_below = samples.iter().all(|s| s.1 < 0.0);
        }
        Ok(out)
    }

    /// The equation of time at `t`: apparent minus mean solar time, as an
    /// angle (radians in [−π, π); multiply by 720/π for minutes).
    ///
    /// # Errors
    ///
    /// As [`Ephemeris::position`].
    pub fn equation_of_time(&self, t: Time) -> Result<f64, EphemerisError> {
        let ts = self.time_scales();
        let sun = self.position(
            Body::Sun,
            t,
            Corrections::APPARENT,
            Frame::TrueEquatorOfDate,
        )?;
        let gast = ts.gast(t)?;
        let ut1 = ts.convert(t, Scale::Ut1)?.jd;
        Ok(normalize_pm_pi(gast - sun.longitude + PI - TAU * ut1.jd2()))
    }
}

fn transpose(m: &crate::earth::Matrix3) -> crate::earth::Matrix3 {
    std::array::from_fn(|i| std::array::from_fn(|j| m[j][i]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bennett_at_the_horizon() {
        // Bennett's formula gives 34.5′ at h = 0 in standard conditions.
        let r = Refraction::STANDARD.at_apparent_altitude(0.0).unwrap();
        let arcmin = r.to_degrees() * 60.0;
        assert!((arcmin - 34.5).abs() < 0.1, "{arcmin}");
        assert_eq!(Refraction::None.at_apparent_altitude(0.0).unwrap(), 0.0);
        assert!(Refraction::STANDARD.at_apparent_altitude(-0.1).is_err());
    }

    #[test]
    fn wgs84_poles_and_equator() {
        let eq = Observer {
            latitude: 0.0,
            longitude: 0.0,
            height: 0.0,
        }
        .earth_fixed_km();
        assert!((eq[0] - WGS84_A_KM).abs() < 1e-9);
        let pole = Observer {
            latitude: PI / 2.0,
            longitude: 0.0,
            height: 0.0,
        }
        .earth_fixed_km();
        assert!((pole[2] - 6356.752314245).abs() < 1e-6);
    }

    #[test]
    fn illinois_finds_roots() {
        let f = |x: f64| -> Result<f64, EphemerisError> { Ok(x * x - 2.0) };
        let r = illinois(0.0, 2.0, -2.0, 2.0, &f).unwrap();
        assert!((r - 2f64.sqrt()).abs() < 1e-9);
    }
}
