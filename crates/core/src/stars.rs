//! Fixed-star catalogue entries.
//!
//! A [`Star`] holds an ICRS catalogue position with its epoch, proper
//! motion, parallax and radial velocity. [`crate::ephemeris::Ephemeris`]
//! turns it into an apparent place.

/// Milliarcseconds to radians.
const MAS: f64 = 4.848136811095359935899141e-9;

/// Julian date (TT) of the Hipparcos catalogue epoch, J1991.25.
pub const HIPPARCOS_EPOCH_JD: f64 = 2448349.0625;

/// A star's catalogue data (ICRS).
#[derive(Debug, Clone, PartialEq)]
pub struct Star {
    /// Name, for reporting.
    pub name: String,
    /// Right ascension at the catalogue epoch, radians.
    pub ra: f64,
    /// Declination at the catalogue epoch, radians.
    pub dec: f64,
    /// Proper motion in right ascension, multiplied by cos δ, radians per
    /// Julian year.
    pub pm_ra_cos_dec: f64,
    /// Proper motion in declination, radians per Julian year.
    pub pm_dec: f64,
    /// Parallax, arcseconds (0 for none).
    pub parallax: f64,
    /// Radial velocity, km/s, positive receding.
    pub radial_velocity: f64,
    /// Catalogue epoch, Julian date (TDB).
    pub epoch_jd: f64,
}

impl Star {
    /// Spica (α Virginis, HIP 65474), from the Hipparcos new reduction
    /// (F. van Leeuwen, *Astron. Astrophys.* 474, 653 (2007); CDS catalogue
    /// I/311): α = 201.29835228°, δ = −11.16124494°, μα* = −42.35 mas/yr,
    /// μδ = −30.67 mas/yr, ϖ = 13.06 mas, epoch J1991.25.
    ///
    /// Radial velocity 0 km/s (Barbier-Brossat & Figon 2000, CDS III/213).
    /// Spica is a spectroscopic binary; its systemic velocity, about
    /// 1 km/s, changes the apparent place by far less than 1 µas over the
    /// span of the JPL ephemerides.
    #[must_use]
    pub fn spica() -> Self {
        Star {
            name: "Spica".to_owned(),
            ra: 201.29835228_f64.to_radians(),
            dec: (-11.16124494_f64).to_radians(),
            pm_ra_cos_dec: -42.35 * MAS,
            pm_dec: -30.67 * MAS,
            parallax: 13.06e-3,
            radial_velocity: 0.0,
            epoch_jd: HIPPARCOS_EPOCH_JD,
        }
    }
}
