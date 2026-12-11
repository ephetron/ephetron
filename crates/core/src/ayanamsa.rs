//! Ayanamsas: the longitude of a sidereal zodiac's zero point, measured
//! from the equinox of date along the ecliptic.
//!
//! A sidereal longitude is a tropical longitude minus the ayanamsa: the
//! longitude in the true ecliptic of date minus the true-equinox ayanamsa,
//! or equally the longitude in the mean ecliptic of date minus the mean
//! ayanamsa. The two values differ by the nutation in longitude Δψ.
//!
//! Each named ayanamsa is one of three kinds of definition
//! ([`AyanamsaDefinition`]):
//!
//! - **Precessing**: a value at a reference epoch, carried to other dates
//!   with the IAU 2006 general precession in longitude `p_A` (N. Capitaine,
//!   P. T. Wallace & J. Chapront, *Astron. Astrophys.* 412, 567 (2003);
//!   IERS Conventions 2010, eq. 5.39): `ayanamsa(t) = value + p_A(t) −
//!   p_A(epoch)`.
//! - **Linear**: a constant rate from a zero year, as the definition
//!   itself states (ayanamsa = rate × (year − zero year), with the year as a
//!   Julian epoch, 2000.0 + (JD(TT) − 2451545.0)/365.25).
//! - **Star**: a star held at a fixed sidereal longitude; the ayanamsa is
//!   the star's apparent longitude (true ecliptic of date) less that
//!   longitude.
//!
//! These give the mean ayanamsa (from the mean equinox) for the first two
//! kinds and the true one for the third; the other is obtained with Δψ.

use crate::earth::consts::DAS2R;
use crate::ephemeris::{Ephemeris, EphemerisError, Frame};
use crate::stars::Star;
use crate::time::julian::J2000;
use crate::time::{JulianDate, Scale, Time};

/// How an ayanamsa is defined.
#[derive(Debug, Clone, PartialEq)]
pub enum AyanamsaDefinition {
    /// `value` (radians) at `epoch_jd` (TT), carried with the IAU 2006
    /// general precession in longitude.
    Precessing {
        /// Reference epoch, Julian date (TT).
        epoch_jd: f64,
        /// Mean ayanamsa at the epoch, radians.
        value: f64,
    },
    /// `rate` (radians per Julian year) times the Julian years since
    /// `zero_year` (a Julian epoch, for example 397.0).
    Linear {
        /// Julian epoch at which the ayanamsa is zero.
        zero_year: f64,
        /// Rate, radians per Julian year.
        rate: f64,
    },
    /// `star` held at sidereal `longitude` (radians).
    Star {
        /// The reference star.
        star: Box<Star>,
        /// Its sidereal longitude, radians.
        longitude: f64,
    },
}

/// A named ayanamsa.
#[derive(Debug, Clone, PartialEq)]
pub struct Ayanamsa {
    /// Name, for reporting.
    pub name: String,
    /// Definition.
    pub definition: AyanamsaDefinition,
}

/// Arcseconds to radians, and degrees-minutes-seconds to radians.
fn dms(d: f64, m: f64, s: f64) -> f64 {
    (d * 3600.0 + m * 60.0 + s) * DAS2R
}

impl Ayanamsa {
    /// The names of the built-in ayanamsas.
    pub const NAMES: [&'static str; 6] = [
        "lahiri",
        "krishnamurti",
        "raman",
        "fagan-bradley",
        "yukteshwar",
        "true-chitra",
    ];

    /// Lahiri (Chitrapaksha): 23°15′00″ on 1956 March 21, 0h (taken as TT),
    /// precessing. The value is that adopted by the Calendar Reform
    /// Committee (*Report of the Calendar Reform Committee*, Government of
    /// India, 1955), used by the Indian Astronomical Ephemeris.
    #[must_use]
    pub fn lahiri() -> Self {
        Ayanamsa {
            name: "lahiri".to_owned(),
            definition: AyanamsaDefinition::Precessing {
                epoch_jd: 2435553.5,
                value: dms(23.0, 15.0, 0.0),
            },
        }
    }

    /// Fagan–Bradley: 24°02′31.36″ at B1950.0 (the synetic vernal point at
    /// 335°57′28.64″ sidereal; C. Fagan & D. Bradley), precessing.
    #[must_use]
    pub fn fagan_bradley() -> Self {
        Ayanamsa {
            name: "fagan-bradley".to_owned(),
            definition: AyanamsaDefinition::Precessing {
                epoch_jd: 2433282.42345905,
                value: dms(24.0, 2.0, 31.36),
            },
        }
    }

    /// Krishnamurti (KP): zero in 291 at 50.2388475″ a year (K. S.
    /// Krishnamurti, *Krishnamurti Padhdhati*, Reader I).
    #[must_use]
    pub fn krishnamurti() -> Self {
        Ayanamsa {
            name: "krishnamurti".to_owned(),
            definition: AyanamsaDefinition::Linear {
                zero_year: 291.0,
                rate: 50.2388475 * DAS2R,
            },
        }
    }

    /// Raman: zero in 397 at 50⅓″ a year (B. V. Raman, *A Manual of Hindu
    /// Astrology*, appendix on the ayanamsa).
    #[must_use]
    pub fn raman() -> Self {
        Ayanamsa {
            name: "raman".to_owned(),
            definition: AyanamsaDefinition::Linear {
                zero_year: 397.0,
                rate: (50.0 + 1.0 / 3.0) * DAS2R,
            },
        }
    }

    /// Sri Yukteshwar: 20°54′36″ in 1894 at 54″ a year (Sri Yukteswar
    /// Giri, *The Holy Science*, 1894), i.e. zero in 500.
    #[must_use]
    pub fn yukteshwar() -> Self {
        let rate = 54.0 * DAS2R;
        Ayanamsa {
            name: "yukteshwar".to_owned(),
            definition: AyanamsaDefinition::Linear {
                zero_year: 1894.0 - dms(20.0, 54.0, 36.0) / rate,
                rate,
            },
        }
    }

    /// True Chitra: Spica (Chitra) held at sidereal longitude 180° exactly,
    /// using its apparent place in the true ecliptic of date.
    #[must_use]
    pub fn true_chitra() -> Self {
        Ayanamsa {
            name: "true-chitra".to_owned(),
            definition: AyanamsaDefinition::Star {
                star: Box::new(Star::spica()),
                longitude: std::f64::consts::PI,
            },
        }
    }

    /// The built-in ayanamsa named `name` (see [`Ayanamsa::NAMES`]).
    ///
    /// # Errors
    ///
    /// [`EphemerisError::InvalidInput`] for an unknown name.
    pub fn from_name(name: &str) -> Result<Self, EphemerisError> {
        Ok(match name {
            "lahiri" => Self::lahiri(),
            "krishnamurti" => Self::krishnamurti(),
            "raman" => Self::raman(),
            "fagan-bradley" => Self::fagan_bradley(),
            "yukteshwar" => Self::yukteshwar(),
            "true-chitra" => Self::true_chitra(),
            _ => {
                return Err(EphemerisError::InvalidInput(format!(
                    "unknown ayanamsa {name:?}"
                )));
            }
        })
    }
}

/// An ayanamsa's value at one instant, radians.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AyanamsaValue {
    /// From the mean equinox of date.
    pub mean: f64,
    /// From the true equinox of date (mean + Δψ).
    pub true_equinox: f64,
}

/// IAU 2006 general precession in longitude `p_A`, radians, at TT Julian
/// centuries `t` since J2000.0 (Capitaine et al. 2003; IERS Conventions
/// 2010, eq. 5.39).
#[must_use]
pub fn general_precession(t: f64) -> f64 {
    (5028.796195 + (1.1054348 + (0.00007964 + (-0.000023857 + (-0.0000000383) * t) * t) * t) * t)
        * t
        * DAS2R
}

fn centuries(jd: f64) -> f64 {
    (jd - J2000) / 36525.0
}

impl Ephemeris {
    /// The value of `ayanamsa` at `t`.
    ///
    /// # Errors
    ///
    /// Time errors as [`Ephemeris::position`]; for star-based ayanamsas,
    /// also kernel errors.
    pub fn ayanamsa(&self, ayanamsa: &Ayanamsa, t: Time) -> Result<AyanamsaValue, EphemerisError> {
        let tt: JulianDate = self.time_scales().convert(t, Scale::Tt)?.jd;
        let dpsi = self.time_scales().nutation().nutation(tt).dpsi;
        let tc = ((tt.jd1() - J2000) + tt.jd2()) / 36525.0;
        let mean = match &ayanamsa.definition {
            AyanamsaDefinition::Precessing { epoch_jd, value } => {
                value + general_precession(tc) - general_precession(centuries(*epoch_jd))
            }
            AyanamsaDefinition::Linear { zero_year, rate } => {
                let year = 2000.0 + tc * 100.0;
                rate * (year - zero_year)
            }
            AyanamsaDefinition::Star { star, longitude } => {
                let p = self.star_position(
                    star,
                    Time::new(Scale::Tt, tt),
                    crate::ephemeris::Corrections::APPARENT,
                    Frame::TrueEclipticOfDate,
                )?;
                let true_value = crate::earth::sidereal::normalize_pm_pi(p.longitude - longitude);
                return Ok(AyanamsaValue {
                    mean: true_value - dpsi,
                    true_equinox: true_value,
                });
            }
        };
        Ok(AyanamsaValue {
            mean,
            true_equinox: mean + dpsi,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_round_trip() {
        for n in Ayanamsa::NAMES {
            assert_eq!(Ayanamsa::from_name(n).unwrap().name, n);
        }
        assert!(Ayanamsa::from_name("sassanian").is_err());
    }

    #[test]
    fn yukteshwar_zero_year() {
        let AyanamsaDefinition::Linear { zero_year, .. } = Ayanamsa::yukteshwar().definition else {
            panic!()
        };
        assert!((zero_year - 500.0).abs() < 1e-9);
    }

    #[test]
    fn precession_rate() {
        // About 50.288″ a year at J2000.
        let p = general_precession(0.01) / DAS2R;
        assert!((p - 50.288).abs() < 1e-3, "{p}");
    }
}
