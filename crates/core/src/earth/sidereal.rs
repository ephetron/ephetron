//! Earth rotation angle and sidereal time.
//!
//! Derived from ERFA (BSD-3-Clause; see LICENSE-ERFA) routines `eraEra00`,
//! `eraGmst06`, `eraGst06`, `eraGst06a`, `eraEe06a`, `eraAnp` and `eraAnpm`.
//! Numeric literals are written as in ERFA, to ease comparison.
//!
//! Sources: IERS Conventions 2010, §5.5.3 (ERA, IAU 2000 Resolution B1.8)
//! and §5.5.7 (GMST, GST); N. Capitaine, P. T. Wallace & J. Chapront,
//! *Astron. Astrophys.* 432, 355 (2005) (IAU 2006 GMST).
//!
//! GAST is computed as ERA − EO (the CIO-based method), with the equation
//! of the origins EO from the bias-precession-nutation matrix: with IAU
//! 2000A nutation this is ERFA's `eraGst06a`.

use super::cio::{cio_locator, equation_of_origins};
use super::consts::{D2PI, DAS2R, DJ00};
use super::matrix::Matrix3;
use super::nutation::NutationModel;
use super::precession::{bpn_matrix, cip_xy};
use crate::time::JulianDate;

/// `a` normalised to [0, 2π).
#[must_use]
pub fn normalize_0_2pi(a: f64) -> f64 {
    let w = a % D2PI;
    if w < 0.0 { w + D2PI } else { w }
}

/// `a` normalised to [−π, π).
#[must_use]
pub fn normalize_pm_pi(a: f64) -> f64 {
    let w = a % D2PI;
    if w.abs() >= std::f64::consts::PI {
        w - D2PI.copysign(a)
    } else {
        w
    }
}

/// Earth rotation angle (IAU 2000), radians in [0, 2π), at a UT1 date.
#[must_use]
pub fn earth_rotation_angle(ut1: JulianDate) -> f64 {
    let (dj1, dj2) = (ut1.jd1(), ut1.jd2());
    // ERFA orders the parts so that the smaller comes first.
    let (d1, d2) = if dj1 < dj2 { (dj1, dj2) } else { (dj2, dj1) };
    let t = d1 + (d2 - DJ00);
    // Fractional part of T (days).
    let f = d1 % 1.0 + d2 % 1.0;
    normalize_0_2pi(D2PI * (f + 0.7790572732640 + 0.00273781191135448 * t))
}

/// Greenwich mean sidereal time (IAU 2006), radians in [0, 2π), from UT1
/// and TT dates of the same instant.
#[must_use]
pub fn gmst(ut1: JulianDate, tt: JulianDate) -> f64 {
    let t = super::centuries_since_j2000(tt);
    normalize_0_2pi(
        earth_rotation_angle(ut1)
            + (0.014506
                + (4612.156534
                    + (1.3915817 + (-0.00000044 + (-0.000029956 + (-0.0000000368) * t) * t) * t)
                        * t)
                    * t)
                * DAS2R,
    )
}

/// Greenwich apparent sidereal time, radians in [0, 2π), from UT1 and TT
/// dates and a bias-precession-nutation matrix (IAU 2006 CIO locator).
#[must_use]
pub fn gast_from_matrix(ut1: JulianDate, tt: JulianDate, rnpb: &Matrix3) -> f64 {
    let (x, y) = cip_xy(rnpb);
    let s = cio_locator(tt, x, y);
    normalize_0_2pi(earth_rotation_angle(ut1) - equation_of_origins(rnpb, s))
}

/// Greenwich apparent sidereal time (IAU 2006 precession with the given
/// nutation), radians in [0, 2π), from UT1 and TT dates.
#[must_use]
pub fn gast(ut1: JulianDate, tt: JulianDate, nutation: NutationModel) -> f64 {
    gast_from_matrix(ut1, tt, &bpn_matrix(tt, nutation))
}

/// The equation of the equinoxes, GAST − GMST, radians in [−π, π).
#[must_use]
pub fn equation_of_equinoxes(ut1: JulianDate, tt: JulianDate, nutation: NutationModel) -> f64 {
    normalize_pm_pi(gast(ut1, tt, nutation) - gmst(ut1, tt))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::earth::cio::tests::RNPB;

    fn d(mjd: f64) -> JulianDate {
        JulianDate::new(2400000.5, mjd).unwrap()
    }

    #[test]
    fn erfa_test_values() {
        // ERFA t_erfa_c.c: t_era00, t_gmst06, t_gst06a, t_gst06 (1e-12),
        // t_ee06a (1e-15).
        let era = earth_rotation_angle(d(54388.0));
        assert!((era - 0.4022837240028158102).abs() < 1e-12, "{era}");
        let date = d(53736.0);
        let g = gmst(date, date);
        assert!((g - 1.754174971870091203).abs() < 1e-12, "{g}");
        let a = gast(date, date, NutationModel::Iau2000A);
        assert!((a - 1.754166137675019159).abs() < 1e-12, "{a}");
        let m = gast_from_matrix(date, date, &RNPB);
        assert!((m - 1.754166138018167568).abs() < 1e-12, "{m}");
        let ee = equation_of_equinoxes(date, date, NutationModel::Iau2000A);
        assert!((ee - -0.8834195072043790156e-5).abs() < 1e-15, "{ee}");
    }

    #[test]
    fn normalisation() {
        assert_eq!(normalize_0_2pi(-1.0), D2PI - 1.0);
        assert_eq!(normalize_pm_pi(4.0), 4.0 - D2PI);
        assert_eq!(normalize_pm_pi(-4.0), -4.0 + D2PI);
    }
}
