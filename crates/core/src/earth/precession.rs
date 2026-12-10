//! IAU 2006 precession (P03) and the bias-precession-nutation matrix.
//!
//! Derived from ERFA (BSD-3-Clause; see LICENSE-ERFA) routines `eraObl06`,
//! `eraPfw06`, `eraFw2m`, `eraPnm06a` and `eraBpn2xy`. Numeric literals are
//! written as in ERFA, to ease comparison.
//!
//! Sources: N. Capitaine, P. T. Wallace & J. Chapront, *Astron. Astrophys.*
//! 412, 567 (2003) (P03); P. T. Wallace & N. Capitaine, *Astron.
//! Astrophys.* 459, 981 (2006) (Fukushima–Williams angles); IERS
//! Conventions 2010, §5.6.4.

use super::consts::DAS2R;
use super::matrix::{IDENTITY, Matrix3, rx, rz};
use super::nutation::{Nutation, NutationModel};
use crate::time::JulianDate;

/// Mean obliquity of the ecliptic, IAU 2006 (P03), radians, at a TT date.
#[must_use]
pub fn mean_obliquity(tt: JulianDate) -> f64 {
    let t = super::centuries_since_j2000(tt);
    (84381.406
        + (-46.836769
            + (-0.0001831 + (0.00200340 + (-0.000000576 + (-0.0000000434) * t) * t) * t) * t)
            * t)
        * DAS2R
}

/// Fukushima–Williams angles for frame bias and P03 precession, radians.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FukushimaWilliams {
    /// F-W angle γ̄.
    pub gamb: f64,
    /// F-W angle φ̄.
    pub phib: f64,
    /// F-W angle ψ̄.
    pub psib: f64,
    /// Mean obliquity of date, `ε_A`.
    pub epsa: f64,
}

/// The P03 Fukushima–Williams angles at a TT date.
#[must_use]
pub fn fukushima_williams(tt: JulianDate) -> FukushimaWilliams {
    let t = super::centuries_since_j2000(tt);
    let gamb = (-0.052928
        + (10.556378
            + (0.4932044 + (-0.00031238 + (-0.000002788 + (0.0000000260) * t) * t) * t) * t)
            * t)
        * DAS2R;
    let phib = (84381.412819
        + (-46.811016
            + (0.0511268 + (0.00053289 + (-0.000000440 + (-0.0000000176) * t) * t) * t) * t)
            * t)
        * DAS2R;
    let psib = (-0.041775
        + (5038.481484
            + (1.5584175 + (-0.00018522 + (-0.000026452 + (-0.0000000148) * t) * t) * t) * t)
            * t)
        * DAS2R;
    FukushimaWilliams {
        gamb,
        phib,
        psib,
        epsa: mean_obliquity(tt),
    }
}

/// The rotation matrix from Fukushima–Williams angles:
/// `R_x(−ε)·R_z(−ψ)·R_x(φ)·R_z(γ)`.
#[must_use]
pub fn fw_matrix(gamb: f64, phib: f64, psi: f64, eps: f64) -> Matrix3 {
    let mut r = IDENTITY;
    rz(gamb, &mut r);
    rx(phib, &mut r);
    rz(-psi, &mut r);
    rx(-eps, &mut r);
    r
}

/// The bias-precession-nutation matrix (GCRS to true equator and equinox
/// of date) at a TT date, with IAU 2006 precession and the given nutation.
#[must_use]
pub fn bpn_matrix(tt: JulianDate, nutation: NutationModel) -> Matrix3 {
    let fw = fukushima_williams(tt);
    let Nutation { dpsi, deps } = nutation.nutation(tt);
    fw_matrix(fw.gamb, fw.phib, fw.psib + dpsi, fw.epsa + deps)
}

/// The coordinates X, Y of the Celestial Intermediate Pole in the GCRS,
/// from a bias-precession-nutation matrix.
#[must_use]
pub fn cip_xy(rbpn: &Matrix3) -> (f64, f64) {
    (rbpn[2][0], rbpn[2][1])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn erfa_test_values() {
        // ERFA t_erfa_c.c, t_obl06 (1e-14) and t_pfw06.
        let eps = mean_obliquity(JulianDate::new(2400000.5, 54388.0).unwrap());
        assert!((eps - 0.4090749229387258204).abs() < 1e-14, "{eps}");
        let fw = fukushima_williams(JulianDate::new(2400000.5, 50123.9999).unwrap());
        assert!((fw.gamb - -0.2243387670997995690e-5).abs() < 1e-16);
        assert!((fw.phib - 0.4091014602391312808).abs() < 1e-12);
        assert!((fw.psib - -0.9501954178013031895e-3).abs() < 1e-14);
        assert!((fw.epsa - 0.4091014316587367491).abs() < 1e-12);
    }
}
