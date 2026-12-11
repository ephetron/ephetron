//! Ayanamsas: the longitude of a sidereal zodiac's zero point, measured
//! from the equinox of date along the ecliptic.
//!
//! A sidereal longitude is a tropical longitude minus the ayanamsa: the
//! longitude in the true ecliptic of date minus the true-equinox ayanamsa,
//! or equally the longitude in the mean ecliptic of date minus the mean
//! ayanamsa. The two values differ by the nutation in longitude Δψ.
//!
//! Each named ayanamsa is one of four kinds of definition
//! ([`AyanamsaDefinition`]):
//!
//! - **Precessing**: a value at a reference epoch, carried to other dates
//!   with the IAU 2006 general precession in longitude `p_A` (N. Capitaine,
//!   P. T. Wallace & J. Chapront, *Astron. Astrophys.* 412, 567 (2003);
//!   IERS Conventions 2010, eq. 5.39): `ayanamsa(t) = value + p_A(t) −
//!   p_A(epoch)`. The value is either the mean ayanamsa at the epoch or
//!   the true one, from the true equinox (then the mean value at the epoch
//!   is `value − Δψ(epoch)`).
//! - **Linear**: a constant rate from a zero year, as the definition
//!   itself states (ayanamsa = rate × (year − zero year), with the year as a
//!   Julian epoch, 2000.0 + (JD(TT) − 2451545.0)/365.25).
//! - **Quadratic**: a value at a reference epoch plus a rate and an
//!   acceleration in Julian years since that epoch, as the definition
//!   states it.
//! - **Star**: a star held at a fixed sidereal longitude; the ayanamsa is
//!   the star's apparent longitude (true ecliptic of date) less that
//!   longitude.
//!
//! These give the mean ayanamsa (from the mean equinox) for the first three
//! kinds and the true one for the star kind; the other is obtained with Δψ.
//! Δψ comes from the nutation model of the [`Ephemeris`]'s time scales.

use crate::earth::consts::DAS2R;
use crate::ephemeris::{Ephemeris, EphemerisError, Frame};
use crate::stars::Star;
use crate::time::julian::J2000;
use crate::time::{JulianDate, Scale, Time};

/// How an ayanamsa is defined.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum AyanamsaDefinition {
    /// `value` (radians) at `epoch_jd` (TT), carried with the IAU 2006
    /// general precession in longitude.
    Precessing {
        /// Reference epoch, Julian date (TT).
        epoch_jd: f64,
        /// Mean ayanamsa at the epoch, radians.
        value: f64,
    },
    /// True ayanamsa `value` (radians, from the true equinox) at
    /// `epoch_jd` (TT): the mean value at the epoch is `value − Δψ(epoch)`,
    /// carried with the IAU 2006 general precession in longitude.
    PrecessingTrue {
        /// Reference epoch, Julian date (TT).
        epoch_jd: f64,
        /// True ayanamsa at the epoch, radians.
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
    /// `value + rate·T + acceleration·T²` (radians), with `T` the Julian
    /// years since `epoch_jd` (TT).
    Quadratic {
        /// Reference epoch, Julian date (TT).
        epoch_jd: f64,
        /// Mean ayanamsa at the epoch, radians.
        value: f64,
        /// Rate, radians per Julian year.
        rate: f64,
        /// Coefficient of `T²`, radians per Julian year squared.
        acceleration: f64,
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

/// The vernal equinox of 1894, Julian date (TT): the Sun's apparent
/// longitude in the true ecliptic of date is 0 (DE440s).
const YUKTESHWAR_EPOCH_JD: f64 = 2412908.1245;

/// Arcseconds to radians, and degrees-minutes-seconds to radians.
fn dms(d: f64, m: f64, s: f64) -> f64 {
    (d * 3600.0 + m * 60.0 + s) * DAS2R
}

impl Ayanamsa {
    /// The names of the built-in ayanamsas.
    pub const NAMES: [&'static str; 7] = [
        "lahiri",
        "krishnamurti",
        "new-kp",
        "raman",
        "fagan-bradley",
        "yukteshwar",
        "true-chitra",
    ];

    /// Lahiri (Chitrapaksha): 23°15′00.658″ from the true equinox on 1956
    /// March 21, 0h (taken as TT), precessing. The Calendar Reform Committee
    /// (*Report of the Calendar Reform Committee*, Government of India,
    /// 1955, recommendation 7) adopted 23°15′00″; later editions of the
    /// Indian Astronomical Ephemeris, which carries the definition forward,
    /// give the more precise 23°15′00.658″, used here. The value is taken
    /// as true because the committee defines the months by the Sun's
    /// tropical (apparent) longitude and the Indian Astronomical Ephemeris
    /// tabulates the true ayanamsa. The mean value at the epoch is then
    /// 23°15′00.658″ − Δψ = 23°14′43.88″ (IAU 2000A).
    #[must_use]
    pub fn lahiri() -> Self {
        Ayanamsa {
            name: "lahiri".to_owned(),
            definition: AyanamsaDefinition::PrecessingTrue {
                epoch_jd: 2435553.5,
                value: dms(23.0, 15.0, 0.658),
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

    /// Krishnamurti (KP): zero on 291 March 23 (Julian calendar), 0h
    /// (taken as TT), carried with IAU 2006 precession. K. S. Krishnamurti
    /// (*Krishnamurti Padhdhati*, Reader I) gives 291 as the year of zero
    /// ayanamsa with Newcomb's rate of 50.2388475″ a year; counting from
    /// 291 at that constant rate gives 22°27′ in 1900, about 5′ above the
    /// Reader's own table (22°22′), while the varying precession rate gives
    /// 22°23′. The date in March is that of the New KP definition
    /// ([`Ayanamsa::new_kp`]). Some widely used KP software uses a value
    /// about 72″ smaller; define your own ayanamsa to match it.
    #[must_use]
    pub fn krishnamurti() -> Self {
        Ayanamsa {
            name: "krishnamurti".to_owned(),
            definition: AyanamsaDefinition::Precessing {
                epoch_jd: 1827426.5,
                value: 0.0,
            },
        }
    }

    /// New KP: 22°22′30″ on 1900 April 15, 0h (taken as TT), plus
    /// 50.2388475″ T + 0.000111″ T², T in Julian years since then
    /// (K. Balachandran, *KP & Astrology Year Book* 2003, after M. G.
    /// Nair); zero on 291 March 23.
    #[must_use]
    pub fn new_kp() -> Self {
        Ayanamsa {
            name: "new-kp".to_owned(),
            definition: AyanamsaDefinition::Quadratic {
                epoch_jd: 2415124.5,
                value: dms(22.0, 22.0, 30.0),
                rate: 50.2388475 * DAS2R,
                acceleration: 0.000111 * DAS2R,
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

    /// Sri Yukteshwar: 20°54′36″ at the vernal equinox of 1894 at 54″ a
    /// year. Sri Yukteswar Giri (*The Holy Science*, 1894) places "the
    /// Vernal Equinox at spring in the year 1894" 20°54′36″ from the first
    /// point of Aries, 1394 years after the two coincided (54.0″ a year),
    /// i.e. zero in 500. The equinox, 1894 March 20 at 14:59 TT
    /// (JD 2412908.1245), is computed from DE440s.
    #[must_use]
    pub fn yukteshwar() -> Self {
        let rate = 54.0 * DAS2R;
        let epoch = 2000.0 + (YUKTESHWAR_EPOCH_JD - J2000) / 365.25;
        Ayanamsa {
            name: "yukteshwar".to_owned(),
            definition: AyanamsaDefinition::Linear {
                zero_year: epoch - dms(20.0, 54.0, 36.0) / rate,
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
            "new-kp" => Self::new_kp(),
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
            AyanamsaDefinition::PrecessingTrue { epoch_jd, value } => {
                let epoch = JulianDate::new(*epoch_jd, 0.0)?;
                let dpsi_epoch = self.time_scales().nutation().nutation(epoch).dpsi;
                value - dpsi_epoch + general_precession(tc)
                    - general_precession(centuries(*epoch_jd))
            }
            AyanamsaDefinition::Linear { zero_year, rate } => {
                let year = 2000.0 + tc * 100.0;
                rate * (year - zero_year)
            }
            AyanamsaDefinition::Quadratic {
                epoch_jd,
                value,
                rate,
                acceleration,
            } => {
                let years = ((tt.jd1() - epoch_jd) + tt.jd2()) / 365.25;
                value + (rate + acceleration * years) * years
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
        // 1394 years before the 1894 vernal equinox (1894.218).
        assert!((zero_year - 500.218).abs() < 1e-3, "{zero_year}");
    }

    #[test]
    fn new_kp_matches_its_table() {
        // KP & Astrology Year Book: 23°46′01″ on 2000 January 1 (to the
        // second); the definition gives 23°46′00.4″.
        let at = |jd: f64| {
            let AyanamsaDefinition::Quadratic {
                epoch_jd,
                value,
                rate,
                acceleration,
            } = Ayanamsa::new_kp().definition
            else {
                panic!()
            };
            let y = (jd - epoch_jd) / 365.25;
            value + (rate + acceleration * y) * y
        };
        let v = at(2451544.5) / DAS2R;
        assert!((v - dms(23.0, 46.0, 1.0) / DAS2R).abs() < 1.0, "{v}");
    }

    #[test]
    fn krishnamurti_near_new_kp() {
        // Zero in 291 with IAU 2006 precession: 22°23′ in 1900, within a
        // minute of New KP's 22°22′30″ (1900 April 15).
        let jd = 2415124.5;
        let v = general_precession(centuries(jd)) - general_precession(centuries(1827426.5));
        let diff = (v - dms(22.0, 22.0, 30.0)) / DAS2R;
        assert!(diff.abs() < 60.0, "{diff}");
    }

    #[test]
    fn precession_rate() {
        // About 50.288″ a year at J2000.
        let p = general_precession(0.01) / DAS2R;
        assert!((p - 50.288).abs() < 1e-3, "{p}");
    }
}
