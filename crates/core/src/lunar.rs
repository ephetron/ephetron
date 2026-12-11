//! The Moon's nodes and apogee: mean and osculating.
//!
//! - **Mean node** and **mean apogee** are the mean elements of the lunar
//!   theory: the mean longitude of the ascending node Ω, and the mean
//!   longitude of perigee ϖ = L − l plus 180°, from the expressions of
//!   J. L. Simon et al., *Astron. Astrophys.* 282, 663 (1994), as adopted by
//!   the IERS Conventions 2003/2010 (§5.7.2, the fundamental arguments of
//!   nutation; L = F + Ω). They are referred to the mean ecliptic and
//!   equinox of date. Their latitude is 0 by definition and their distance
//!   is undefined (NaN).
//! - **True node** and **osculating apogee** come from the osculating
//!   Keplerian orbit of the Moon about the Earth at the instant: its
//!   geometric geocentric position and velocity from the kernel (no
//!   light-time), rotated into the ecliptic of date, with
//!   μ = GM(Earth) + GM(Moon). The node is where the orbital plane crosses
//!   the ecliptic of date going north (latitude 0, distance NaN). The
//!   apogee is the far end of the osculating ellipse: its direction has the
//!   orbit's latitude there, and its distance is a(1 + e).
//!
//! In the true ecliptic of date every longitude includes the nutation in
//! longitude Δψ.

use std::fmt;

use crate::astrometry::{AU_KM, cross, dot, norm, rotate, scale, sub, to_spherical};
use crate::earth::{NutationModel, fundamental};
use crate::ephemeris::{EARTH, Ephemeris, EphemerisError, Frame, Instant, Position};
use crate::time::Time;
use crate::time::julian::{J2000, SECONDS_PER_DAY};

/// GM of the Earth plus the Moon, km³/s² (JPL DE440: `GM_E` = 398600.435507,
/// `GM_M` = 4902.800118; Park et al., *Astron. J.* 161, 105 (2021)).
pub const GM_EARTH_MOON_KM3_S2: f64 = 403503.235625;

/// NAIF ID of the Moon.
const MOON: i32 = 301;

/// Mean inclination of the Moon's orbit to the ecliptic, radians: 5.1453°,
/// the mean of the osculating inclination of the DE440 Moon to the mean
/// ecliptic of date over 1850–2150 (the conventional value is 5.145°).
pub const MEAN_INCLINATION: f64 = 5.1453 * std::f64::consts::PI / 180.0;

/// A point of the Moon's orbit.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum LunarPoint {
    /// Mean ascending node.
    MeanNode,
    /// Osculating ("true") ascending node.
    TrueNode,
    /// Mean apogee: the point of the mean orbit 180° from the mean
    /// perigee, reduced to the ecliptic.
    MeanApogee,
    /// Osculating apogee.
    OsculatingApogee,
}

impl LunarPoint {
    /// Every point.
    pub const ALL: [LunarPoint; 4] = [
        LunarPoint::MeanNode,
        LunarPoint::TrueNode,
        LunarPoint::MeanApogee,
        LunarPoint::OsculatingApogee,
    ];

    /// The point's name, as used by the bindings.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            LunarPoint::MeanNode => "mean-node",
            LunarPoint::TrueNode => "true-node",
            LunarPoint::MeanApogee => "mean-apogee",
            LunarPoint::OsculatingApogee => "osculating-apogee",
        }
    }

    /// The point named `name`.
    ///
    /// # Errors
    ///
    /// [`EphemerisError::InvalidInput`] for an unknown name.
    pub fn from_name(name: &str) -> Result<Self, EphemerisError> {
        LunarPoint::ALL
            .into_iter()
            .find(|p| p.name() == name)
            .ok_or_else(|| EphemerisError::InvalidInput(format!("unknown lunar point {name:?}")))
    }
}

impl fmt::Display for LunarPoint {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// Mean longitude of the Moon's ascending node, radians in [0, 2π), mean
/// equinox of date; `t` in TDB Julian centuries since J2000.0.
#[must_use]
pub fn mean_node(t: f64) -> f64 {
    crate::earth::sidereal::normalize_0_2pi(fundamental::om(t))
}

/// Mean longitude of the Moon's perigee ϖ = F + Ω − l, radians in
/// [0, 2π), mean equinox of date; `t` in TDB Julian centuries.
#[must_use]
pub fn mean_perigee(t: f64) -> f64 {
    crate::earth::sidereal::normalize_0_2pi(
        fundamental::f(t) + fundamental::om(t) - fundamental::l(t),
    )
}

/// Ecliptic longitude and latitude of the mean apogee, radians, mean
/// equinox of date; `t` in TDB Julian centuries. The lunar theory's mean
/// longitude of perigee ϖ is measured along the ecliptic to the node and
/// then along the orbit; the apogee, at angle `u = ϖ + π − Ω` from the node
/// in the mean orbit (inclination [`MEAN_INCLINATION`]), is reduced to the
/// ecliptic: `λ = Ω + atan2(cos i sin u, cos u)`, `β = asin(sin i sin u)`.
#[must_use]
pub fn mean_apogee(t: f64) -> (f64, f64) {
    let node = fundamental::om(t);
    let u = mean_perigee(t) + std::f64::consts::PI - node;
    let (sin_u, cos_u) = u.sin_cos();
    let (sin_i, cos_i) = MEAN_INCLINATION.sin_cos();
    let lon = crate::earth::sidereal::normalize_0_2pi(node + (cos_i * sin_u).atan2(cos_u));
    (lon, (sin_i * sin_u).asin())
}

fn centuries(at: Instant) -> f64 {
    ((at.tdb.jd1() - J2000) + at.tdb.jd2()) / 36525.0
}

impl Ephemeris {
    /// A point of the Moon's orbit at `t`, in the mean or true ecliptic of
    /// date.
    ///
    /// # Errors
    ///
    /// [`EphemerisError::InvalidInput`] for a frame other than an ecliptic
    /// of date; time and kernel errors as [`Ephemeris::position`].
    pub fn lunar_point(
        &self,
        point: LunarPoint,
        t: Time,
        frame: Frame,
    ) -> Result<Position, EphemerisError> {
        let with_nutation = match frame {
            Frame::MeanEclipticOfDate => false,
            Frame::TrueEclipticOfDate => true,
            _ => {
                return Err(EphemerisError::InvalidInput(format!(
                    "lunar points are given in an ecliptic of date, not {}",
                    frame.name()
                )));
            }
        };
        let nutation = self.time_scales().nutation();
        let dpsi = |at: Instant| {
            if with_nutation {
                nutation.nutation(at.tt).dpsi
            } else {
                0.0
            }
        };
        let norm0 = crate::earth::sidereal::normalize_0_2pi;
        match point {
            LunarPoint::MeanNode => self.sampled(t, |at| {
                Ok((norm0(mean_node(centuries(at)) + dpsi(at)), 0.0, f64::NAN))
            }),
            LunarPoint::MeanApogee => self.sampled(t, |at| {
                let (lon, lat) = mean_apogee(centuries(at));
                Ok((norm0(lon + dpsi(at)), lat, f64::NAN))
            }),
            LunarPoint::TrueNode | LunarPoint::OsculatingApogee => {
                self.sampled(t, |at| self.osculating(point, at, frame, nutation))
            }
        }
    }

    /// The osculating node or apogee at one instant.
    fn osculating(
        &self,
        point: LunarPoint,
        at: Instant,
        frame: Frame,
        nutation: NutationModel,
    ) -> Result<(f64, f64, f64), EphemerisError> {
        let et = ((at.tdb.jd1() - J2000) + at.tdb.jd2()) * SECONDS_PER_DAY;
        let earth = self.bary(EARTH, et)?;
        let moon = self.bary(MOON, et)?;
        let m = frame.matrix(at.tt, nutation);
        let r = rotate(&m, &sub(&moon.position, &earth.position));
        let v = rotate(&m, &sub(&moon.velocity, &earth.velocity));
        let h = cross(&r, &v);
        if point == LunarPoint::TrueNode {
            let lon = crate::earth::sidereal::normalize_0_2pi(h[0].atan2(-h[1]));
            return Ok((lon, 0.0, f64::NAN));
        }
        // μ in au³/day².
        let mu = GM_EARTH_MOON_KM3_S2 * SECONDS_PER_DAY * SECONDS_PER_DAY / AU_KM.powi(3);
        let rn = norm(&r);
        // Eccentricity vector, pointing to perigee.
        let vxh = cross(&v, &h);
        let ecc = sub(&scale(1.0 / mu, &vxh), &scale(1.0 / rn, &r));
        let e = norm(&ecc);
        let a = 1.0 / (2.0 / rn - dot(&v, &v) / mu);
        let (lon, lat) = to_spherical(&scale(-1.0, &ecc));
        Ok((lon, lat, a * (1.0 + e)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_round_trip() {
        for p in LunarPoint::ALL {
            assert_eq!(LunarPoint::from_name(p.name()).unwrap(), p);
        }
        assert!(LunarPoint::from_name("lilith").is_err());
    }

    #[test]
    fn mean_elements_at_j2000() {
        // Simon et al. (1994) constants: Ω₀ = 450160.398036″ and
        // ϖ₀ = F₀ + Ω₀ − l₀.
        let om = mean_node(0.0).to_degrees() * 3600.0;
        assert!((om - 450160.398036).abs() < 1e-6);
        let peri = mean_perigee(0.0).to_degrees() * 3600.0;
        let expected = (335779.526232 + 450160.398036 - 485868.249036) % 1296000.0;
        assert!((peri - expected).abs() < 1e-6);
    }

    #[test]
    fn mean_apogee_reduction() {
        // The reduction to the ecliptic is the series −x·sin 2u +
        // (x²/2)·sin 4u − …, x = tan²(i/2) (416.4″ at most), and the
        // latitude reaches ±i.
        for k in 0..64 {
            let t = f64::from(k) * 0.0031;
            let (lon, lat) = mean_apogee(t);
            let node = fundamental::om(t);
            let u = mean_perigee(t) + std::f64::consts::PI - node;
            let broken = crate::earth::sidereal::normalize_0_2pi(node + u);
            let d = crate::earth::sidereal::normalize_pm_pi(lon - broken);
            let x = (MEAN_INCLINATION / 2.0).tan().powi(2);
            let series = -x * (2.0 * u).sin() + x * x / 2.0 * (4.0 * u).sin();
            assert!((d - series).abs() < 1e-8, "{d} {series}");
            assert!((lat - (MEAN_INCLINATION.sin() * u.sin()).asin()).abs() < 1e-15);
        }
    }
}
