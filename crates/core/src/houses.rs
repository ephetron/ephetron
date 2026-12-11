//! House cusps, Ascendant, Midheaven and Vertex.
//!
//! All angles are radians; longitudes are ecliptic longitudes of date in
//! [0, 2π). Inputs are the sidereal time of the local meridian (ARMC, the
//! local apparent sidereal time as an angle), the geographic latitude, and
//! the obliquity of the ecliptic (true obliquity, for the true equinox).
//!
//! The angles:
//! - **Midheaven (MC)**: the ecliptic point on the upper meridian.
//! - **Ascendant**: the ecliptic point rising on the eastern horizon.
//! - **Vertex**: the ecliptic point on the prime vertical in the west.
//!
//! The systems (R. W. Holden, *The Elements of House Division*, 1977; J. D.
//! North, *Horoscopes and History*, 1986):
//! - **Placidus**: cusps 11 and 12 are the ecliptic points that have
//!   covered one and two thirds of their diurnal semi-arc since rising
//!   (they stand at hour angle −⅓ and −⅔ of it); cusps 2 and 3 likewise
//!   with the nocturnal semi-arc below the horizon.
//! - **Koch**: the Ascendants for the sidereal times at which the MC degree
//!   had covered thirds of its diurnal semi-arc (and the corresponding
//!   times after the birth for cusps 2 and 3).
//! - **Regiomontanus**: great circles through the north and south points of
//!   the horizon dividing the celestial equator into 30° arcs from the
//!   meridian.
//! - **Campanus**: such circles dividing the prime vertical into 30° arcs.
//! - **Porphyry**: each quadrant of the ecliptic between the angles
//!   divided in three equal arcs.
//! - **Equal**: 30° steps from the Ascendant.
//! - **Whole sign**: the sign containing the Ascendant is house 1.
//!
//! Placidus and Koch are undefined where the needed points never rise or
//! never set (beyond about ±66° latitude, depending on the time): they
//! return [`HouseError::PolarLatitude`] there rather than a value.

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::fmt;

use crate::astrometry::{Vector3, cross, dot};
use crate::earth::sidereal::normalize_0_2pi;

/// A house system.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum HouseSystem {
    /// Placidus (semi-arc trisection).
    Placidus,
    /// Koch (birthplace).
    Koch,
    /// Porphyry (quadrant trisection on the ecliptic).
    Porphyry,
    /// Regiomontanus (equator division).
    Regiomontanus,
    /// Campanus (prime vertical division).
    Campanus,
    /// Equal houses from the Ascendant.
    Equal,
    /// Whole sign houses.
    WholeSign,
}

impl HouseSystem {
    /// Every system.
    pub const ALL: [HouseSystem; 7] = [
        HouseSystem::Placidus,
        HouseSystem::Koch,
        HouseSystem::Porphyry,
        HouseSystem::Regiomontanus,
        HouseSystem::Campanus,
        HouseSystem::Equal,
        HouseSystem::WholeSign,
    ];

    /// The system's name, as used by the bindings.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            HouseSystem::Placidus => "placidus",
            HouseSystem::Koch => "koch",
            HouseSystem::Porphyry => "porphyry",
            HouseSystem::Regiomontanus => "regiomontanus",
            HouseSystem::Campanus => "campanus",
            HouseSystem::Equal => "equal",
            HouseSystem::WholeSign => "whole-sign",
        }
    }

    /// The system named `name`.
    ///
    /// # Errors
    ///
    /// [`HouseError::InvalidInput`] for an unknown name.
    pub fn from_name(name: &str) -> Result<Self, HouseError> {
        HouseSystem::ALL
            .into_iter()
            .find(|s| s.name() == name)
            .ok_or_else(|| HouseError::InvalidInput(format!("unknown house system {name:?}")))
    }
}

impl fmt::Display for HouseSystem {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// Errors from house calculations.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum HouseError {
    /// The system is undefined at this latitude and time: a point it needs
    /// never rises or never sets.
    PolarLatitude {
        /// The house system.
        system: HouseSystem,
        /// The latitude, radians.
        latitude: f64,
    },
    /// An argument is invalid.
    InvalidInput(String),
}

impl fmt::Display for HouseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            HouseError::PolarLatitude { system, latitude } => write!(
                f,
                "{system} houses are undefined at latitude {:.4}° at this time: an ecliptic \
                 point they need is circumpolar",
                latitude.to_degrees()
            ),
            HouseError::InvalidInput(msg) => f.write_str(msg),
        }
    }
}

impl std::error::Error for HouseError {}

/// House cusps and angles, radians.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Houses {
    /// Cusps of houses 1 to 12 (index 0 is house 1).
    pub cusps: [f64; 12],
    /// Ascendant.
    pub ascendant: f64,
    /// Midheaven.
    pub midheaven: f64,
    /// Sidereal time of the meridian (as given).
    pub armc: f64,
    /// Vertex.
    pub vertex: f64,
}

/// The local sphere: equatorial unit vectors of the meridian, the east
/// point, the zenith and the north point of the horizon.
struct Sphere {
    eps: f64,
    lat: f64,
    armc: f64,
    meridian: Vector3,
    east: Vector3,
    zenith: Vector3,
    north: Vector3,
}

impl Sphere {
    fn new(armc: f64, lat: f64, eps: f64) -> Self {
        let (st, ct) = armc.sin_cos();
        let (sp, cp) = lat.sin_cos();
        let meridian = [ct, st, 0.0];
        Sphere {
            eps,
            lat,
            armc,
            meridian,
            east: [-st, ct, 0.0],
            zenith: [cp * ct, cp * st, sp],
            north: [-sp * ct, -sp * st, cp],
        }
    }

    /// The ecliptic longitude where the great circle with pole `n` meets
    /// the ecliptic, on the side of `side`.
    fn intersect(&self, n: &Vector3, side: &Vector3) -> f64 {
        let (se, ce) = self.eps.sin_cos();
        let lon = (-n[0]).atan2(n[1] * ce + n[2] * se);
        let (sl, cl) = lon.sin_cos();
        let e = [cl, sl * ce, sl * se];
        normalize_0_2pi(if dot(&e, side) < 0.0 { lon + PI } else { lon })
    }

    fn midheaven(&self) -> f64 {
        self.intersect(&self.east, &self.meridian)
    }

    fn ascendant(&self) -> f64 {
        self.intersect(&self.zenith, &self.east)
    }

    fn vertex(&self) -> f64 {
        self.intersect(&self.north, &[-self.east[0], -self.east[1], 0.0])
    }

    /// Declination of the ecliptic point at longitude `lon`.
    fn declination(&self, lon: f64) -> f64 {
        (self.eps.sin() * lon.sin()).asin()
    }

    /// Diurnal semi-arc of a point at declination `dec`, if it rises and
    /// sets.
    fn semi_arc(&self, dec: f64) -> Option<f64> {
        let x = -self.lat.tan() * dec.tan();
        (x.abs() <= 1.0).then(|| x.acos())
    }

    /// Ecliptic longitude of the point with right ascension `ra`.
    fn longitude_of_ra(&self, ra: f64) -> f64 {
        let (s, c) = ra.sin_cos();
        normalize_0_2pi(s.atan2(c * self.eps.cos()))
    }

    /// Placidus cusp: the ecliptic point at hour angle `-fraction` of its
    /// diurnal semi-arc (`upper`) or `fraction` of its nocturnal semi-arc
    /// before lower culmination.
    fn placidus(&self, fraction: f64, upper: bool) -> Option<f64> {
        let ra_of = |dsa: f64| {
            if upper {
                self.armc + fraction * dsa
            } else {
                self.armc + PI - fraction * (PI - dsa)
            }
        };
        let mut ra = ra_of(FRAC_PI_2);
        for _ in 0..200 {
            let lon = self.longitude_of_ra(ra);
            let dsa = self.semi_arc(self.declination(lon))?;
            let next = ra_of(dsa);
            let step = crate::earth::sidereal::normalize_pm_pi(next - ra);
            ra = next;
            if step.abs() < 1e-14 {
                return Some(self.longitude_of_ra(ra));
            }
        }
        None
    }
}

/// The index of a cusp among 10, 11, 12, 1, 2, 3, as a float.
const STEP: [f64; 6] = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0];

/// House cusps and angles from the sidereal time of the meridian `armc`,
/// the geographic `latitude` and the `obliquity` of the ecliptic, radians.
///
/// # Errors
///
/// [`HouseError::InvalidInput`] if an input is not finite or the latitude
/// is not within (−90°, 90°); [`HouseError::PolarLatitude`] where Placidus
/// or Koch is undefined.
pub fn houses(
    armc: f64,
    latitude: f64,
    obliquity: f64,
    system: HouseSystem,
) -> Result<Houses, HouseError> {
    if !(armc.is_finite() && latitude.is_finite() && obliquity.is_finite()) {
        return Err(HouseError::InvalidInput(
            "house inputs must be finite".to_owned(),
        ));
    }
    if latitude.abs() >= FRAC_PI_2 {
        return Err(HouseError::InvalidInput(format!(
            "latitude {}° is not between -90° and 90°",
            latitude.to_degrees()
        )));
    }
    let sph = Sphere::new(armc, latitude, obliquity);
    let asc = sph.ascendant();
    let mc = sph.midheaven();
    let polar = || HouseError::PolarLatitude { system, latitude };
    let third = TAU / 12.0;
    // Cusps 10, 11, 12, 1, 2, 3; the others are opposite.
    let upper: [f64; 6] = match system {
        HouseSystem::Equal => std::array::from_fn(|k| asc + (STEP[k] - 3.0) * third),
        HouseSystem::WholeSign => {
            let start = (asc / third).floor() * third;
            std::array::from_fn(|k| start + (STEP[k] - 3.0) * third)
        }
        HouseSystem::Porphyry => {
            let q1 = normalize_0_2pi(asc - mc) / 3.0;
            let q2 = normalize_0_2pi(mc + PI - asc) / 3.0;
            [mc, mc + q1, mc + 2.0 * q1, asc, asc + q2, asc + 2.0 * q2]
        }
        HouseSystem::Regiomontanus => std::array::from_fn(|k| {
            let ra = armc + STEP[k] * third;
            let q = [ra.cos(), ra.sin(), 0.0];
            sph.intersect(&cross(&sph.north, &q), &q)
        }),
        HouseSystem::Campanus => std::array::from_fn(|k| {
            // Points on the prime vertical from the zenith (k = 0) down
            // through the east point (k = 3).
            let b = FRAC_PI_2 - STEP[k] * third;
            let (sb, cb) = b.sin_cos();
            let p: Vector3 = std::array::from_fn(|i| cb * sph.east[i] + sb * sph.zenith[i]);
            if k == 0 {
                mc
            } else {
                sph.intersect(&cross(&sph.north, &p), &p)
            }
        }),
        HouseSystem::Placidus => [
            mc,
            sph.placidus(1.0 / 3.0, true).ok_or_else(polar)?,
            sph.placidus(2.0 / 3.0, true).ok_or_else(polar)?,
            asc,
            sph.placidus(2.0 / 3.0, false).ok_or_else(polar)?,
            sph.placidus(1.0 / 3.0, false).ok_or_else(polar)?,
        ],
        HouseSystem::Koch => {
            let d = sph.semi_arc(sph.declination(mc)).ok_or_else(polar)?;
            let asc_at = |dt: f64| Sphere::new(armc + dt, latitude, obliquity).ascendant();
            [
                mc,
                asc_at(-2.0 * d / 3.0),
                asc_at(-d / 3.0),
                asc,
                asc_at(d / 3.0),
                asc_at(2.0 * d / 3.0),
            ]
        }
    };
    let mut cusps = [0.0; 12];
    for (k, &c) in upper.iter().enumerate() {
        // House number (1-based) of upper[k]: 10, 11, 12, 1, 2, 3.
        let house = (9 + k) % 12;
        cusps[house] = normalize_0_2pi(c);
        cusps[(house + 6) % 12] = normalize_0_2pi(c + PI);
    }
    Ok(Houses {
        cusps,
        ascendant: asc,
        midheaven: mc,
        armc: normalize_0_2pi(armc),
        vertex: sph.vertex(),
    })
}

impl crate::ephemeris::Ephemeris {
    /// House cusps and angles at `t` for the `observer`'s geodetic latitude
    /// and east longitude (its height is not used): ARMC is the local
    /// apparent sidereal time, and the obliquity the true obliquity of date
    /// (IAU 2006 mean obliquity plus the nutation in obliquity), so the
    /// cusps are in the true ecliptic of date.
    ///
    /// # Errors
    ///
    /// Time errors as [`crate::ephemeris::Ephemeris::position`]; house
    /// errors as [`houses`], wrapped in
    /// [`crate::ephemeris::EphemerisError::Houses`].
    pub fn houses(
        &self,
        t: crate::time::Time,
        observer: &crate::riseset::Observer,
        system: HouseSystem,
    ) -> Result<Houses, crate::ephemeris::EphemerisError> {
        let ts = self.time_scales();
        let tt = ts.convert(t, crate::time::Scale::Tt)?.jd;
        let armc = ts.gast(t)? + observer.longitude;
        let eps = crate::earth::precession::mean_obliquity(tt) + ts.nutation().nutation(tt).deps;
        houses(armc, observer.latitude, eps, system)
            .map_err(crate::ephemeris::EphemerisError::Houses)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 0.4090926;

    #[test]
    fn angles_match_classical_formulas() {
        for &(armc, lat) in &[(0.3, 0.7), (2.5, -0.6), (4.0, 0.1), (5.9, 1.1)] {
            let h = houses(armc, lat, EPS, HouseSystem::Equal).unwrap();
            let mc = normalize_0_2pi(armc.sin().atan2(armc.cos() * EPS.cos()));
            let asc = normalize_0_2pi(
                armc.cos()
                    .atan2(-(armc.sin() * EPS.cos() + lat.tan() * EPS.sin())),
            );
            assert!((h.midheaven - mc).abs() < 1e-13);
            assert!((h.ascendant - asc).abs() < 1e-13);
        }
    }

    #[test]
    fn quadrant_systems_agree_on_the_equator() {
        let armc = 1.234;
        let reference = houses(armc, 0.0, EPS, HouseSystem::Regiomontanus).unwrap();
        for s in [
            HouseSystem::Placidus,
            HouseSystem::Koch,
            HouseSystem::Campanus,
        ] {
            let h = houses(armc, 0.0, EPS, s).unwrap();
            for k in 0..12 {
                let d = crate::earth::sidereal::normalize_pm_pi(h.cusps[k] - reference.cusps[k]);
                assert!(d.abs() < 1e-12, "{s} cusp {}: {d}", k + 1);
            }
        }
    }

    #[test]
    fn polar_latitudes_raise() {
        let lat = 75f64.to_radians();
        for s in [HouseSystem::Placidus, HouseSystem::Koch] {
            assert!(matches!(
                houses(1.0, lat, EPS, s),
                Err(HouseError::PolarLatitude { .. })
            ));
        }
        assert!(houses(1.0, lat, EPS, HouseSystem::Porphyry).is_ok());
        assert!(houses(1.0, FRAC_PI_2, EPS, HouseSystem::Equal).is_err());
    }

    #[test]
    fn names_round_trip() {
        for s in HouseSystem::ALL {
            assert_eq!(HouseSystem::from_name(s.name()).unwrap(), s);
        }
    }
}
