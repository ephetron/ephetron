//! Positions of the Sun, Moon and planets, and apparent places of stars.
//!
//! An [`Ephemeris`] holds one or more SPK kernels and a [`TimeScales`]. Its
//! positions are geocentric by default, or seen from another [`Center`]
//! (a place on the Earth, the Sun, the barycentre), with explicit
//! corrections ([`Corrections`]) and frames ([`Frame`]).
//!
//! The apparent place is computed in documented steps (*Explanatory
//! Supplement to the Astronomical Almanac*, 3rd ed., §7.2; the same chain
//! as ERFA's `eraAtciq`):
//!
//! 1. **Light-time.** The body's barycentric position is taken at `t − τ`,
//!    where `τ` is the light time from the body to the observer (by
//!    default the Earth's centre) at `t`, iterated to 1e-10 s.
//! 2. **Gravitational deflection** of light by the Sun (no other bodies;
//!    not applied to the Sun itself).
//! 3. **Stellar aberration** with the Earth's barycentric velocity
//!    (relativistic formula).
//! 4. **Frame rotation** from the GCRS to the requested frame: frame bias
//!    and IAU 2006 precession, with the nutation model of the
//!    [`TimeScales`] for the true frames.
//!
//! Speeds are central differences over ±1 minute of TT, which are accurate
//! to about 1e-10 radians per day for the Moon.

use std::fmt;
use std::sync::Arc;

use crate::astrometry::{
    AU_KM, AU_LIGHT_TIME_S, Vector3, aberration, deflection, deflection_by_sun, dot, norm, rotate,
    star_direction, sub, to_spherical, unit,
};
use crate::earth::nutation::Nutation;
use crate::earth::precession::{fukushima_williams, fw_matrix};
use crate::earth::sidereal::normalize_pm_pi;
use crate::earth::{Matrix3, NutationModel};
use crate::spk::{Spk, SpkError};
use crate::stars::Star;
use crate::time::julian::{J2000, SECONDS_PER_DAY};
use crate::time::{JulianDate, ModelReport, Scale, Time, TimeError, TimeScales};

/// NAIF ID of the solar-system barycentre.
const SSB: i32 = 0;
/// NAIF ID of the Sun.
const SUN: i32 = 10;
/// NAIF ID of the Earth.
pub(crate) const EARTH: i32 = 399;

/// Step for the central differences that give speeds, days (1 minute).
const SPEED_STEP_DAYS: f64 = 1.0 / 1440.0;

/// Arcseconds to radians.
const DAS2R: f64 = 4.848136811095359935899141e-6;

/// A solar-system body with a position in the JPL ephemerides.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Body {
    /// The Sun.
    Sun,
    /// The Moon.
    Moon,
    /// Mercury.
    Mercury,
    /// Venus.
    Venus,
    /// Mars.
    Mars,
    /// Jupiter.
    Jupiter,
    /// Saturn.
    Saturn,
    /// Uranus.
    Uranus,
    /// Neptune.
    Neptune,
    /// Pluto.
    Pluto,
    /// The Earth, for heliocentric and barycentric positions. Not in
    /// [`Body::ALL`], which lists the bodies of a geocentric chart.
    Earth,
}

impl Body {
    /// The bodies of a geocentric chart, in the conventional order (every
    /// body except [`Body::Earth`]).
    pub const ALL: [Body; 10] = [
        Body::Sun,
        Body::Moon,
        Body::Mercury,
        Body::Venus,
        Body::Mars,
        Body::Jupiter,
        Body::Saturn,
        Body::Uranus,
        Body::Neptune,
        Body::Pluto,
    ];

    /// The body's name in lower case, as used by the bindings.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Body::Sun => "sun",
            Body::Moon => "moon",
            Body::Mercury => "mercury",
            Body::Venus => "venus",
            Body::Mars => "mars",
            Body::Jupiter => "jupiter",
            Body::Saturn => "saturn",
            Body::Uranus => "uranus",
            Body::Neptune => "neptune",
            Body::Pluto => "pluto",
            Body::Earth => "earth",
        }
    }

    /// The body named `name` (case-insensitive).
    ///
    /// # Errors
    ///
    /// [`EphemerisError::InvalidInput`] for an unknown name.
    pub fn from_name(name: &str) -> Result<Self, EphemerisError> {
        Body::ALL
            .into_iter()
            .chain([Body::Earth])
            .find(|b| b.name().eq_ignore_ascii_case(name))
            .ok_or_else(|| EphemerisError::InvalidInput(format!("unknown body {name:?}")))
    }

    /// The NAIF ID used for this body under `center`.
    ///
    /// The Sun, Moon, Mercury, Venus and the Earth always use the body
    /// itself (10, 301, 199, 299, 399); for Mercury and Venus the system
    /// barycentre is the body. Mars to Pluto use the system barycentre (4–9) or the body
    /// centre (499–999).
    #[must_use]
    pub fn naif_id(self, center: PlanetCenter) -> i32 {
        let bary = match self {
            Body::Sun => return SUN,
            Body::Moon => return 301,
            Body::Mercury => return 199,
            Body::Venus => return 299,
            Body::Earth => return EARTH,
            Body::Mars => 4,
            Body::Jupiter => 5,
            Body::Saturn => 6,
            Body::Uranus => 7,
            Body::Neptune => 8,
            Body::Pluto => 9,
        };
        match center {
            PlanetCenter::SystemBarycenter => bary,
            PlanetCenter::BodyCenter => bary * 100 + 99,
        }
    }
}

impl fmt::Display for Body {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// Which point represents Mars, Jupiter, Saturn, Uranus, Neptune and Pluto.
///
/// The JPL DE kernels give only the barycentre of each planet's system. It
/// differs from the planet's centre by up to about 0.07″ for Jupiter and
/// Pluto (seen from the Earth), 0.05″ for Saturn, and less than 0.004″
/// for Mars, Uranus and Neptune. The centres need the JPL satellite
/// kernels (for example `jup365.bsp`) in addition.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PlanetCenter {
    /// The system barycentre (NAIF 4–9), as in the DE kernels. Default.
    #[default]
    SystemBarycenter,
    /// The planet's centre (NAIF 499–999); needs satellite kernels.
    BodyCenter,
}

impl PlanetCenter {
    /// A description for reports.
    #[must_use]
    pub fn describe(self) -> &'static str {
        match self {
            PlanetCenter::SystemBarycenter => "system barycentre for Mars to Pluto (NAIF 4-9)",
            PlanetCenter::BodyCenter => "body centre for Mars to Pluto (NAIF 499-999)",
        }
    }
}

/// The corrections applied to a geocentric position.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Corrections {
    /// Take the body where it was when the light left it.
    pub light_time: bool,
    /// Gravitational deflection of light by the Sun.
    pub deflection: bool,
    /// Stellar aberration from the Earth's barycentric velocity.
    pub aberration: bool,
}

impl Corrections {
    /// No corrections: the geometric position at the instant.
    pub const GEOMETRIC: Corrections = Corrections {
        light_time: false,
        deflection: false,
        aberration: false,
    };
    /// Light-time only: the astrometric position.
    pub const ASTROMETRIC: Corrections = Corrections {
        light_time: true,
        deflection: false,
        aberration: false,
    };
    /// Light-time, deflection and aberration: the apparent position.
    pub const APPARENT: Corrections = Corrections {
        light_time: true,
        deflection: true,
        aberration: true,
    };
}

impl Default for Corrections {
    fn default() -> Self {
        Corrections::APPARENT
    }
}

/// The point a position is seen from.
///
/// The corrections are those of an observer at that point: light-time to
/// it, and aberration with its barycentric velocity. Gravitational
/// deflection by the Sun is applied only from the Earth (geocentric and
/// topocentric); seen from the Sun or the barycentre it is left out.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub enum Center {
    /// The centre of the Earth. Default.
    #[default]
    Geocentric,
    /// A place on the Earth's surface: its position from the Earth's
    /// rotation (apparent sidereal time, no polar motion), and its velocity
    /// with the diurnal rotation, as for [`Ephemeris::horizontal`].
    Topocentric(crate::riseset::Observer),
    /// The centre of the Sun.
    Heliocentric,
    /// The solar-system barycentre. The barycentre does not move, so no
    /// aberration is applied.
    Barycentric,
}

impl Center {
    /// The name of the kind of centre: `"geocentric"`, `"topocentric"`,
    /// `"heliocentric"` or `"barycentric"`.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Center::Geocentric => "geocentric",
            Center::Topocentric(_) => "topocentric",
            Center::Heliocentric => "heliocentric",
            Center::Barycentric => "barycentric",
        }
    }
}

/// The reference frame of a position.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum Frame {
    /// The ICRF (GCRS axes): right ascension and declination.
    Icrf,
    /// Mean equator and equinox of date: frame bias and precession.
    MeanEquatorOfDate,
    /// True equator and equinox of date: with nutation.
    TrueEquatorOfDate,
    /// Mean ecliptic and equinox of date.
    MeanEclipticOfDate,
    /// Ecliptic and true equinox of date (longitude includes the
    /// nutation in longitude). Default.
    #[default]
    TrueEclipticOfDate,
    /// Mean equator and equinox of J2000.0 (the dynamical "J2000" or
    /// EME2000 frame): the ICRF turned by the frame bias, about 23 mas.
    MeanEquatorJ2000,
    /// Mean ecliptic and equinox of J2000.0 (IAU 2006 ecliptic), the frame
    /// of most heliocentric tables.
    MeanEclipticJ2000,
}

impl Frame {
    /// The ICRF and the frames of date (the frames of 0.1). The J2000
    /// frames are in [`Frame::J2000`].
    pub const ALL: [Frame; 5] = [
        Frame::Icrf,
        Frame::MeanEquatorOfDate,
        Frame::TrueEquatorOfDate,
        Frame::MeanEclipticOfDate,
        Frame::TrueEclipticOfDate,
    ];

    /// The mean equator and the mean ecliptic of J2000.0.
    pub const J2000: [Frame; 2] = [Frame::MeanEquatorJ2000, Frame::MeanEclipticJ2000];

    /// The frame's name, as used by the bindings.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Frame::Icrf => "icrf",
            Frame::MeanEquatorOfDate => "mean-equator-of-date",
            Frame::TrueEquatorOfDate => "true-equator-of-date",
            Frame::MeanEclipticOfDate => "mean-ecliptic-of-date",
            Frame::TrueEclipticOfDate => "true-ecliptic-of-date",
            Frame::MeanEquatorJ2000 => "mean-equator-j2000",
            Frame::MeanEclipticJ2000 => "mean-ecliptic-j2000",
        }
    }

    /// The frame named `name`.
    ///
    /// # Errors
    ///
    /// [`EphemerisError::InvalidInput`] for an unknown name.
    pub fn from_name(name: &str) -> Result<Self, EphemerisError> {
        Frame::ALL
            .into_iter()
            .chain(Frame::J2000)
            .find(|f| f.name() == name)
            .ok_or_else(|| EphemerisError::InvalidInput(format!("unknown frame {name:?}")))
    }

    /// The rotation matrix from the GCRS to this frame at a TT date (the
    /// J2000 frames do not depend on the date).
    #[must_use]
    pub fn matrix(self, tt: JulianDate, nutation: NutationModel) -> Matrix3 {
        let tt = match self {
            Frame::MeanEquatorJ2000 | Frame::MeanEclipticJ2000 => JulianDate::J2000,
            _ => tt,
        };
        let fw = fukushima_williams(tt);
        let nut = || nutation.nutation(tt);
        match self {
            Frame::Icrf => crate::earth::matrix::IDENTITY,
            Frame::MeanEquatorOfDate | Frame::MeanEquatorJ2000 => {
                fw_matrix(fw.gamb, fw.phib, fw.psib, fw.epsa)
            }
            Frame::TrueEquatorOfDate => {
                let Nutation { dpsi, deps } = nut();
                fw_matrix(fw.gamb, fw.phib, fw.psib + dpsi, fw.epsa + deps)
            }
            // Leaving out the final rotation to the equator gives the
            // ecliptic of date (as ERFA's eraEcm06).
            Frame::MeanEclipticOfDate | Frame::MeanEclipticJ2000 => {
                fw_matrix(fw.gamb, fw.phib, fw.psib, 0.0)
            }
            Frame::TrueEclipticOfDate => fw_matrix(fw.gamb, fw.phib, fw.psib + nut().dpsi, 0.0),
        }
    }
}

/// A position in spherical coordinates with its rates of change.
///
/// In equatorial frames `longitude` is the right ascension and `latitude`
/// the declination.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Position {
    /// Longitude or right ascension, radians in [0, 2π).
    pub longitude: f64,
    /// Latitude or declination, radians.
    pub latitude: f64,
    /// Distance, au (for light-time corrected positions, the distance the
    /// light travelled).
    pub distance: f64,
    /// Rate of change of `longitude`, radians per day.
    pub longitude_speed: f64,
    /// Rate of change of `latitude`, radians per day.
    pub latitude_speed: f64,
    /// Rate of change of `distance`, au per day.
    pub distance_speed: f64,
}

/// Errors from position calculations.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum EphemerisError {
    /// A time-scale conversion failed.
    Time(TimeError),
    /// The kernels cannot give a required state.
    Kernel(SpkError),
    /// An argument is invalid.
    InvalidInput(String),
    /// Houses are undefined or the house inputs are invalid.
    Houses(crate::houses::HouseError),
}

impl fmt::Display for EphemerisError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            EphemerisError::Time(e) => e.fmt(f),
            EphemerisError::Kernel(e) => e.fmt(f),
            EphemerisError::InvalidInput(msg) => f.write_str(msg),
            EphemerisError::Houses(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for EphemerisError {}

impl From<TimeError> for EphemerisError {
    fn from(e: TimeError) -> Self {
        EphemerisError::Time(e)
    }
}

impl From<SpkError> for EphemerisError {
    fn from(e: SpkError) -> Self {
        EphemerisError::Kernel(e)
    }
}

/// The models an [`Ephemeris`] uses, for reporting with results.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct EphemerisReport {
    /// The time-scale and Earth-orientation models.
    pub time: ModelReport,
    /// Which point represents Mars to Pluto.
    pub planet_center: String,
    /// The apparent-place chain.
    pub apparent_place: String,
}

/// A barycentric state in au and au/day.
#[derive(Debug, Clone, Copy)]
pub(crate) struct BaryState {
    pub(crate) position: Vector3,
    pub(crate) velocity: Vector3,
}

/// The time arguments of one evaluation: TT for the frame, TDB for the
/// kernels.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Instant {
    pub(crate) tt: JulianDate,
    pub(crate) tdb: JulianDate,
}

/// TDB seconds past J2000 of a TDB Julian date.
fn et_of(tdb: JulianDate) -> f64 {
    ((tdb.jd1() - J2000) + tdb.jd2()) * SECONDS_PER_DAY
}

/// Geocentric positions from JPL kernels.
///
/// Cheap to clone: kernels and tables are shared. `Send + Sync`.
#[derive(Debug, Clone)]
pub struct Ephemeris {
    kernels: Vec<Arc<Spk>>,
    time_scales: TimeScales,
    planet_center: PlanetCenter,
}

impl Ephemeris {
    /// An ephemeris reading `kernels`. When several kernels cover the same
    /// body and time, the one later in the list is used.
    #[must_use]
    pub fn new(kernels: Vec<Arc<Spk>>, time_scales: TimeScales) -> Self {
        Ephemeris {
            kernels,
            time_scales,
            planet_center: PlanetCenter::default(),
        }
    }

    /// Sets which point represents Mars to Pluto.
    #[must_use]
    pub fn with_planet_center(mut self, center: PlanetCenter) -> Self {
        self.planet_center = center;
        self
    }

    /// Which point represents Mars to Pluto.
    #[must_use]
    pub fn planet_center(&self) -> PlanetCenter {
        self.planet_center
    }

    /// The time scales.
    #[must_use]
    pub fn time_scales(&self) -> &TimeScales {
        &self.time_scales
    }

    /// The models in use.
    #[must_use]
    pub fn describe(&self) -> EphemerisReport {
        EphemerisReport {
            time: self.time_scales.describe(),
            planet_center: self.planet_center.describe().to_owned(),
            apparent_place: "iterated light-time; deflection by the Sun; relativistic \
                             aberration; frame bias, IAU 2006 precession and the nutation \
                             model above"
                .to_owned(),
        }
    }

    /// Barycentric position (km) and velocity (km/s) of the body with NAIF
    /// ID `target` at `et` (TDB seconds past J2000), chaining segments to
    /// the solar-system barycentre.
    ///
    /// # Errors
    ///
    /// [`SpkError::NoSegment`] or [`SpkError::OutOfRange`] if no loaded
    /// kernel covers a link of the chain.
    pub fn barycentric_state(&self, target: i32, et: f64) -> Result<[f64; 6], SpkError> {
        let mut acc = [0.0; 6];
        let mut body = target;
        // The longest chain in practice is satellite → planet → barycentre
        // → SSB; the bound guards against cyclic kernels.
        for _ in 0..16 {
            if body == SSB {
                return Ok(acc);
            }
            let mut seen = false;
            let mut found = None;
            'kernels: for spk in self.kernels.iter().rev() {
                for seg in spk.segments().iter().rev() {
                    if seg.target() != body {
                        continue;
                    }
                    seen = true;
                    if seg.start_et() <= et && et <= seg.end_et() {
                        found = Some((spk, seg));
                        break 'kernels;
                    }
                }
            }
            let Some((spk, seg)) = found else {
                return Err(if seen {
                    SpkError::OutOfRange {
                        target: body,
                        center: SSB,
                        et,
                    }
                } else {
                    SpkError::NoSegment {
                        target: body,
                        center: SSB,
                    }
                });
            };
            let st = spk.evaluate(seg, et)?;
            for i in 0..3 {
                acc[i] += st.position[i];
                acc[i + 3] += st.velocity[i];
            }
            body = seg.center();
        }
        Err(SpkError::Format(format!(
            "segment chain for target {target} does not reach the barycentre"
        )))
    }

    pub(crate) fn bary(&self, target: i32, et: f64) -> Result<BaryState, SpkError> {
        let s = self.barycentric_state(target, et)?;
        let v = SECONDS_PER_DAY / AU_KM;
        Ok(BaryState {
            position: [s[0] / AU_KM, s[1] / AU_KM, s[2] / AU_KM],
            velocity: [s[3] * v, s[4] * v, s[5] * v],
        })
    }

    pub(crate) fn instant(&self, tt: JulianDate) -> Result<Instant, TimeError> {
        let tdb = self
            .time_scales
            .convert(Time::new(Scale::Tt, tt), Scale::Tdb)?;
        Ok(Instant { tt, tdb: tdb.jd })
    }

    fn tt_of(&self, t: Time) -> Result<JulianDate, TimeError> {
        Ok(self.time_scales.convert(t, Scale::Tt)?.jd)
    }

    /// The vector from an observer to a body in the GCRS (au) at one
    /// instant, with the given corrections. `observer` is the observer's
    /// GCRS position (au) and velocity (au/day) relative to the Earth's
    /// centre; `None` is the geocentre.
    pub(crate) fn observed_vector(
        &self,
        target: i32,
        tdb: JulianDate,
        corr: Corrections,
        observer: Option<&BaryState>,
    ) -> Result<Vector3, SpkError> {
        let et = et_of(tdb);
        let mut earth = self.bary(EARTH, et)?;
        if let Some(o) = observer {
            earth.position = crate::astrometry::add(&earth.position, &o.position);
            earth.velocity = crate::astrometry::add(&earth.velocity, &o.velocity);
        }
        self.seen_from(target, et, corr, &earth, true)
    }

    /// The vector from an observer with barycentric state `obs` to a body,
    /// au, with the given corrections. Deflection by the Sun is applied
    /// only for an observer `near_earth`.
    fn seen_from(
        &self,
        target: i32,
        et: f64,
        corr: Corrections,
        obs: &BaryState,
        near_earth: bool,
    ) -> Result<Vector3, SpkError> {
        let ob = obs.position;

        // 1. Light-time.
        let mut tau = 0.0;
        let mut tb = self.bary(target, et)?.position;
        let mut p = sub(&tb, &ob);
        if corr.light_time {
            for _ in 0..10 {
                let new_tau = norm(&p) * AU_LIGHT_TIME_S;
                let converged = (new_tau - tau).abs() < 1e-10;
                tau = new_tau;
                tb = self.bary(target, et - tau)?.position;
                p = sub(&tb, &ob);
                if converged {
                    break;
                }
            }
        }
        let (dist, mut dir) = unit(&p);
        if !(corr.deflection || corr.aberration) {
            return Ok(p);
        }
        // The observer's distance from the Sun, for the potential term of
        // the aberration; seen from the Sun or the barycentre that term is
        // left out (infinite distance).
        let mut sun_distance = f64::INFINITY;
        if near_earth {
            let sun = self.bary(SUN, et)?.position;
            let (em, e) = unit(&sub(&ob, &sun));
            sun_distance = em;

            // 2. Deflection by the Sun.
            if corr.deflection && target != SUN {
                let sun_then = if corr.light_time {
                    self.bary(SUN, et - tau)?.position
                } else {
                    sun
                };
                let (_, q) = unit(&sub(&tb, &sun_then));
                dir = deflection(1.0, &dir, &q, &e, em, 1e-6 / (em * em).max(1.0));
            }
        }

        // 3. Aberration.
        if corr.aberration {
            dir = Self::aberrate(&dir, &obs.velocity, sun_distance);
        }
        Ok([dist * dir[0], dist * dir[1], dist * dir[2]])
    }

    fn aberrate(dir: &Vector3, velocity: &Vector3, sun_distance: f64) -> Vector3 {
        let k = AU_LIGHT_TIME_S / SECONDS_PER_DAY;
        let v = [velocity[0] * k, velocity[1] * k, velocity[2] * k];
        let bm1 = (1.0 - dot(&v, &v)).sqrt();
        aberration(dir, &v, sun_distance, bm1)
    }

    /// The vector from `center` to a body in the GCRS axes (au) at one
    /// instant, with the given corrections.
    fn vector_from(
        &self,
        target: i32,
        at: Instant,
        center: &Center,
        corr: Corrections,
    ) -> Result<Vector3, EphemerisError> {
        let et = et_of(at.tdb);
        Ok(match center {
            Center::Geocentric => self.observed_vector(target, at.tdb, corr, None)?,
            Center::Topocentric(observer) => {
                let obs = self.observer_state(observer, at.tt)?.0;
                self.observed_vector(target, at.tdb, corr, Some(&obs))?
            }
            Center::Heliocentric => {
                let sun = self.bary(SUN, et)?;
                self.seen_from(target, et, corr, &sun, false)?
            }
            Center::Barycentric => {
                let ssb = BaryState {
                    position: [0.0; 3],
                    velocity: [0.0; 3],
                };
                self.seen_from(target, et, corr, &ssb, false)?
            }
        })
    }

    /// Geocentric GCRS vector of a star (unit vector) at one instant.
    pub(crate) fn star_vector(
        &self,
        star: &Star,
        tdb: JulianDate,
        corr: Corrections,
    ) -> Result<Vector3, SpkError> {
        let et = et_of(tdb);
        let earth = self.bary(EARTH, et)?;
        let years = ((tdb.jd1() - star.epoch_jd) + tdb.jd2()) / 365.25;
        let mut dir = star_direction(
            star.ra,
            star.dec,
            star.pm_ra_cos_dec / star.dec.cos(),
            star.pm_dec,
            star.parallax,
            star.radial_velocity,
            years,
            &earth.position,
        );
        if corr.deflection || corr.aberration {
            let sun = self.bary(SUN, et)?.position;
            let (em, e) = unit(&sub(&earth.position, &sun));
            if corr.deflection {
                dir = deflection_by_sun(&dir, &e, em);
            }
            if corr.aberration {
                dir = Self::aberrate(&dir, &earth.velocity, em);
            }
        }
        Ok(dir)
    }

    /// Spherical coordinates of `v` (rotated into `frame`) at `at`.
    fn spherical(&self, v: &Vector3, at: Instant, frame: Frame) -> (f64, f64, f64) {
        let m = frame.matrix(at.tt, self.time_scales.nutation());
        let r = rotate(&m, v);
        let (lon, lat) = to_spherical(&r);
        (lon, lat, norm(&r))
    }

    /// Evaluates `f` (vector in the GCRS at an instant) at `t` and ±1
    /// minute, and returns the position in `frame` with its speeds.
    fn with_speeds(
        &self,
        t: Time,
        frame: Frame,
        f: impl Fn(Instant) -> Result<Vector3, EphemerisError>,
    ) -> Result<Position, EphemerisError> {
        self.sampled(t, |at| Ok(self.spherical(&f(at)?, at, frame)))
    }

    /// Evaluates `f` (longitude, latitude, distance at an instant) at `t`
    /// and ±1 minute of TT, and returns the values with their speeds.
    pub(crate) fn sampled(
        &self,
        t: Time,
        f: impl Fn(Instant) -> Result<(f64, f64, f64), EphemerisError>,
    ) -> Result<Position, EphemerisError> {
        let tt = self.tt_of(t)?;
        let eval = |dt: f64| -> Result<(f64, f64, f64), EphemerisError> {
            f(self.instant(tt.add_days(dt)?)?)
        };
        let (lon, lat, dist) = eval(0.0)?;
        let (lon_m, lat_m, dist_m) = eval(-SPEED_STEP_DAYS)?;
        let (lon_p, lat_p, dist_p) = eval(SPEED_STEP_DAYS)?;
        let span = 2.0 * SPEED_STEP_DAYS;
        Ok(Position {
            longitude: lon,
            latitude: lat,
            distance: dist,
            longitude_speed: normalize_pm_pi(lon_p - lon_m) / span,
            latitude_speed: (lat_p - lat_m) / span,
            distance_speed: (dist_p - dist_m) / span,
        })
    }

    /// The geocentric position of `body` at `t` (any time scale).
    ///
    /// # Errors
    ///
    /// [`EphemerisError::Time`] if `t` cannot be converted to TT and TDB;
    /// [`EphemerisError::Kernel`] if the kernels do not cover the body at
    /// that time; [`EphemerisError::InvalidInput`] for the Earth.
    pub fn position(
        &self,
        body: Body,
        t: Time,
        corrections: Corrections,
        frame: Frame,
    ) -> Result<Position, EphemerisError> {
        self.position_from(body, t, &Center::Geocentric, corrections, frame)
    }

    /// The geocentric position of the body with NAIF ID `target`.
    ///
    /// # Errors
    ///
    /// As [`Ephemeris::position`].
    pub fn position_of_naif(
        &self,
        target: i32,
        t: Time,
        corrections: Corrections,
        frame: Frame,
    ) -> Result<Position, EphemerisError> {
        self.naif_position_from(target, t, &Center::Geocentric, corrections, frame)
    }

    /// The position of `body` at `t` seen from `center`: geocentric,
    /// topocentric, heliocentric or barycentric.
    ///
    /// The axes are the same for every centre (the GCRS and BCRS axes are
    /// parallel), so every [`Frame`] applies; the frames of date use the
    /// precession and nutation at `t`.
    ///
    /// # Errors
    ///
    /// As [`Ephemeris::position`]; [`EphemerisError::InvalidInput`] for the
    /// body at the centre (the Sun seen from the Sun, the Earth from the
    /// Earth) or an invalid observer.
    pub fn position_from(
        &self,
        body: Body,
        t: Time,
        center: &Center,
        corrections: Corrections,
        frame: Frame,
    ) -> Result<Position, EphemerisError> {
        let target = body.naif_id(self.planet_center);
        self.naif_position_from(target, t, center, corrections, frame)
    }

    /// The position of the body with NAIF ID `target` seen from `center`.
    ///
    /// # Errors
    ///
    /// As [`Ephemeris::position_from`].
    pub fn naif_position_from(
        &self,
        target: i32,
        t: Time,
        center: &Center,
        corrections: Corrections,
        frame: Frame,
    ) -> Result<Position, EphemerisError> {
        let at_center = match center {
            Center::Geocentric | Center::Topocentric(_) => target == EARTH,
            Center::Heliocentric => target == SUN,
            Center::Barycentric => target == SSB,
        };
        if at_center {
            return Err(EphemerisError::InvalidInput(format!(
                "NAIF body {target} is at the centre of a {} position",
                center.name()
            )));
        }
        if let Center::Topocentric(observer) = center {
            observer.check()?;
        }
        self.with_speeds(t, frame, |at| {
            self.vector_from(target, at, center, corrections)
        })
    }

    /// The geocentric place of a star at `t`. Space motion and parallax are
    /// always applied (light-time is part of them); `corrections` selects
    /// deflection and aberration. The distance is 1/parallax (infinite
    /// without a parallax).
    ///
    /// # Errors
    ///
    /// As [`Ephemeris::position`].
    pub fn star_position(
        &self,
        star: &Star,
        t: Time,
        corrections: Corrections,
        frame: Frame,
    ) -> Result<Position, EphemerisError> {
        let distance = if star.parallax > 0.0 {
            1.0 / (star.parallax * DAS2R)
        } else {
            f64::INFINITY
        };
        let mut pos = self.with_speeds(t, frame, |at| {
            Ok(self.star_vector(star, at.tdb, corrections)?)
        })?;
        pos.distance = distance;
        pos.distance_speed = 0.0;
        Ok(pos)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_round_trip() {
        for b in Body::ALL {
            assert_eq!(Body::from_name(b.name()).unwrap(), b);
        }
        assert_eq!(Body::from_name("MARS").unwrap(), Body::Mars);
        assert!(Body::from_name("vulcan").is_err());
        for f in Frame::ALL {
            assert_eq!(Frame::from_name(f.name()).unwrap(), f);
        }
    }

    #[test]
    fn earth_and_j2000_names() {
        assert_eq!(Body::from_name("Earth").unwrap(), Body::Earth);
        assert!(!Body::ALL.contains(&Body::Earth));
        assert_eq!(Body::Earth.naif_id(PlanetCenter::BodyCenter), 399);
        for f in Frame::J2000 {
            assert_eq!(Frame::from_name(f.name()).unwrap(), f);
            assert!(!Frame::ALL.contains(&f));
        }
    }

    #[test]
    fn j2000_equator_is_the_frame_bias() {
        // The ICRS frame bias (IERS Conventions 2010, §5.5.4): ξ0 =
        // −16.617 mas, η0 = −6.819 mas, dα0 = −14.6 mas, to first order
        // m = [[1, dα0, −ξ0], [−dα0, 1, −η0], [ξ0, η0, 1]]. The IAU 2006
        // bias differs from dα0 by 0.18 mas, hence the tolerance.
        let mas = DAS2R / 1000.0;
        let (xi0, eta0, da0) = (-16.617 * mas, -6.819 * mas, -14.6 * mas);
        let rb = [[1.0, da0, -xi0], [-da0, 1.0, -eta0], [xi0, eta0, 1.0]];
        let nut = NutationModel::Iau2000A;
        for jd in [2415020.5, 2460310.5] {
            let m = Frame::MeanEquatorJ2000.matrix(JulianDate::from_jd(jd).unwrap(), nut);
            for i in 0..3 {
                for j in 0..3 {
                    assert!((m[i][j] - rb[i][j]).abs() < 0.2 * mas, "{i} {j}");
                }
            }
        }
        // The J2000 ecliptic is that equator turned by the IAU 2006
        // obliquity at J2000, 84381.406″.
        let tt = JulianDate::from_jd(2400000.5).unwrap();
        let mut m = Frame::MeanEquatorJ2000.matrix(tt, nut);
        crate::earth::matrix::rx(84381.406 * DAS2R, &mut m);
        let k = Frame::MeanEclipticJ2000.matrix(tt, nut);
        for i in 0..3 {
            for j in 0..3 {
                assert!((m[i][j] - k[i][j]).abs() < 1e-15);
            }
        }
    }

    #[test]
    fn naif_ids() {
        assert_eq!(Body::Moon.naif_id(PlanetCenter::BodyCenter), 301);
        assert_eq!(Body::Venus.naif_id(PlanetCenter::SystemBarycenter), 299);
        assert_eq!(Body::Jupiter.naif_id(PlanetCenter::SystemBarycenter), 5);
        assert_eq!(Body::Jupiter.naif_id(PlanetCenter::BodyCenter), 599);
        assert_eq!(Body::Pluto.naif_id(PlanetCenter::BodyCenter), 999);
    }

    #[test]
    fn ecliptic_frames_are_equator_frames_turned_by_the_obliquity() {
        let tt = JulianDate::new(2460310.5, 0.25).unwrap();
        let nut = NutationModel::Iau2000A;
        let eps = crate::earth::precession::mean_obliquity(tt);
        let n = nut.nutation(tt);
        for (eq, ecl, e) in [
            (Frame::MeanEquatorOfDate, Frame::MeanEclipticOfDate, eps),
            (
                Frame::TrueEquatorOfDate,
                Frame::TrueEclipticOfDate,
                eps + n.deps,
            ),
        ] {
            let mut m = eq.matrix(tt, nut);
            crate::earth::matrix::rx(e, &mut m);
            let k = ecl.matrix(tt, nut);
            for i in 0..3 {
                for j in 0..3 {
                    assert!((m[i][j] - k[i][j]).abs() < 1e-15);
                }
            }
        }
    }
}
