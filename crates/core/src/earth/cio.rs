//! The CIO locator s and the equation of the origins.
//!
//! Derived from ERFA (BSD-3-Clause; see LICENSE-ERFA) routines `eraS06` and
//! `eraEors`.
//!
//! Sources: IERS Conventions 2010, §5.5.6 and Table 5.2d (series for
//! s + XY/2, compatible with IAU 2006/2000A); P. T. Wallace & N. Capitaine,
//! *Astron. Astrophys.* 459, 981 (2006), eq. 16 (equation of the origins).

use super::cio_tables::{S06_POLYNOMIAL, S06_T0, S06_T1, S06_T2, S06_T3, S06_T4};
use super::consts::DAS2R;
use super::fundamental as fa;
use super::matrix::Matrix3;
use crate::time::JulianDate;

type Term = (i8, i8, i8, i8, i8, i8, i8, i8, f64, f64);

/// The CIO locator s, radians, at a TT date, given the CIP coordinates
/// X, Y (IAU 2006/2000A).
#[must_use]
pub fn cio_locator(tt: JulianDate, x: f64, y: f64) -> f64 {
    let t = super::centuries_since_j2000(tt);
    // Fundamental arguments (IERS Conventions 2003).
    let args = [
        fa::l(t),
        fa::lp(t),
        fa::f(t),
        fa::d(t),
        fa::om(t),
        fa::ve(t),
        fa::ea(t),
        fa::pa(t),
    ];
    let series = |init: f64, terms: &[Term]| {
        terms
            .iter()
            .rev()
            .fold(init, |w, &(n0, n1, n2, n3, n4, n5, n6, n7, s, c)| {
                let mut a = 0.0;
                for (n, arg) in [n0, n1, n2, n3, n4, n5, n6, n7].into_iter().zip(args) {
                    a += f64::from(n) * arg;
                }
                w + s * a.sin() + c * a.cos()
            })
    };
    let w0 = series(S06_POLYNOMIAL[0], &S06_T0);
    let w1 = series(S06_POLYNOMIAL[1], &S06_T1);
    let w2 = series(S06_POLYNOMIAL[2], &S06_T2);
    let w3 = series(S06_POLYNOMIAL[3], &S06_T3);
    let w4 = series(S06_POLYNOMIAL[4], &S06_T4);
    let w5 = S06_POLYNOMIAL[5];
    (w0 + (w1 + (w2 + (w3 + (w4 + w5 * t) * t) * t) * t) * t) * DAS2R - x * y / 2.0
}

/// The equation of the origins (ERA − GAST), radians, from a
/// bias-precession-nutation matrix and the CIO locator s.
#[must_use]
pub fn equation_of_origins(rnpb: &Matrix3, s: f64) -> f64 {
    let x = rnpb[2][0];
    let ax = x / (1.0 + rnpb[2][2]);
    let xs = 1.0 - ax * x;
    let ys = -ax * rnpb[2][1];
    let zs = -x;
    let p = rnpb[0][0] * xs + rnpb[0][1] * ys + rnpb[0][2] * zs;
    let q = rnpb[1][0] * xs + rnpb[1][1] * ys + rnpb[1][2] * zs;
    if p != 0.0 || q != 0.0 {
        s - q.atan2(p)
    } else {
        s
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// ERFA's test matrix for `t_eors` and `t_gst06`.
    pub(crate) const RNPB: Matrix3 = [
        [
            0.9999989440476103608,
            -0.1332881761240011518e-2,
            -0.5790767434730085097e-3,
        ],
        [
            0.1332858254308954453e-2,
            0.9999991109044505944,
            -0.4097782710401555759e-4,
        ],
        [
            0.5791308472168153320e-3,
            0.4020595661593994396e-4,
            0.9999998314954572365,
        ],
    ];

    #[test]
    fn erfa_test_values() {
        // ERFA t_erfa_c.c, t_s06 (1e-18) and t_eors (1e-14).
        let s = cio_locator(
            JulianDate::new(2400000.5, 53736.0).unwrap(),
            0.5791308486706011000e-3,
            0.4020579816732961219e-4,
        );
        assert!((s - -0.1220032213076463117e-7).abs() < 1e-18, "{s}");
        let eo = equation_of_origins(&RNPB, -0.1220040848472271978e-7);
        assert!((eo - -0.1332882715130744606e-2).abs() < 1e-14, "{eo}");
        assert_eq!(
            S06_T0.len() + S06_T1.len() + S06_T2.len() + S06_T3.len() + S06_T4.len(),
            66
        );
    }
}
