//! Nutation in longitude and obliquity: IAU 2000A and IAU 2000B.
//!
//! Derived from ERFA (BSD-3-Clause; see LICENSE-ERFA) routines `eraNut00a`,
//! `eraNut00b` and `eraNut06a`. Numeric literals are written as in ERFA, to
//! ease comparison.
//!
//! - IAU 2000A: the MHB2000 series, P. M. Mathews, T. A. Herring & B. A.
//!   Buffett, *J. Geophys. Res.* 107, B4 (2002), without the free core
//!   nutation; 678 luni-solar and 687 planetary terms. IERS Conventions
//!   2010, §5.5.4. With the IAU 2006 adjustments for consistency with the
//!   P03 precession (P. T. Wallace & N. Capitaine, *Astron. Astrophys.* 459,
//!   981 (2006), eq. 5), as IAU 2006 Resolution B1 prescribes.
//! - IAU 2000B: the abridged series of D. D. McCarthy & B. J. Luzum,
//!   *Celest. Mech. Dyn. Astron.* 85, 37 (2003): 77 luni-solar terms and a
//!   fixed offset in place of the planetary terms (the Luzum 2001 values,
//!   for the rigorous bias-precession-nutation method). It places the pole
//!   within about 1 mas of 2000A over 1995–2050; Δψ itself differs by up
//!   to about 2.5 mas, so GAST differs by up to about 2.3 mas (Δψ cos ε).
#![allow(clippy::doc_markdown)] // author names such as McCarthy

use super::consts::{D2PI, DAS2R, DMAS2R, TURNAS};
use super::fundamental as fa;
use super::nutation_tables::{NUT00A_LUNISOLAR, NUT00A_PLANETARY, NUT00B_LUNISOLAR};
use crate::time::JulianDate;

/// Units of 0.1 microarcsecond to radians.
const U2R: f64 = DAS2R / 1e7;

/// A nutation model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Hash)]
#[non_exhaustive]
pub enum NutationModel {
    /// IAU 2000A with the IAU 2006 (P03) adjustments.
    #[default]
    Iau2000A,
    /// IAU 2000B (abridged; pole within about 1 mas of 2000A).
    Iau2000B,
}

impl NutationModel {
    /// A one-line description of the model.
    #[must_use]
    pub fn describe(self) -> &'static str {
        match self {
            NutationModel::Iau2000A => "IAU 2000A, with IAU 2006 adjustments",
            NutationModel::Iau2000B => "IAU 2000B",
        }
    }

    /// The model's short name, for example `"iau2000a"`.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            NutationModel::Iau2000A => "iau2000a",
            NutationModel::Iau2000B => "iau2000b",
        }
    }

    /// Nutation at the TT date `tt`.
    #[must_use]
    pub fn nutation(self, tt: JulianDate) -> Nutation {
        match self {
            NutationModel::Iau2000A => nut06a(tt),
            NutationModel::Iau2000B => nut00b(tt),
        }
    }
}

/// Nutation in longitude and obliquity, radians, with respect to the
/// equinox and ecliptic of date.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Nutation {
    /// Nutation in longitude, Δψ.
    pub dpsi: f64,
    /// Nutation in obliquity, Δε.
    pub deps: f64,
}

/// IAU 2000A nutation (MHB2000 without free core nutation), as in IERS
/// Conventions 2003/2010. Most callers want [`nut06a`] instead.
#[must_use]
pub fn nut00a(tt: JulianDate) -> Nutation {
    let t = super::centuries_since_j2000(tt);

    // Luni-solar nutation. Fundamental arguments: IERS 2003 for l, F and
    // Ω; MHB2000 for l' and D (they differ in the last digits).
    let el = fa::l(t);
    let elp = (1287104.79305
        + t * (129596581.0481 + t * (-0.5532 + t * (0.000136 + t * (-0.00001149)))))
        % TURNAS
        * DAS2R;
    let f = fa::f(t);
    let d = (1072260.70369
        + t * (1602961601.2090 + t * (-6.3706 + t * (0.006593 + t * (-0.00003169)))))
        % TURNAS
        * DAS2R;
    let om = fa::om(t);

    let (mut dp, mut de) = (0.0, 0.0);
    // Summed in reverse order (smallest terms first), as in ERFA.
    for &(nl, nlp, nf, nd, nom, sp, spt, cp, ce, cet, se) in NUT00A_LUNISOLAR.iter().rev() {
        let arg = (f64::from(nl) * el
            + f64::from(nlp) * elp
            + f64::from(nf) * f
            + f64::from(nd) * d
            + f64::from(nom) * om)
            % D2PI;
        let (sarg, carg) = (arg.sin(), arg.cos());
        dp += (sp + spt * t) * sarg + cp * carg;
        de += (ce + cet * t) * carg + se * sarg;
    }
    let dpsils = dp * U2R;
    let depsls = de * U2R;

    // Planetary nutation. MHB2000 computes it with slightly different
    // Delaunay arguments; ERFA reproduces that faithfully, and so does this.
    let al = (2.35555598 + 8328.6914269554 * t) % D2PI;
    let af = (1.627905234 + 8433.466158131 * t) % D2PI;
    let ad = (5.198466741 + 7771.3771468121 * t) % D2PI;
    let aom = (2.18243920 - 33.757045 * t) % D2PI;
    let apa = fa::pa(t);
    let alme = fa::me(t);
    let alve = fa::ve(t);
    let alea = fa::ea(t);
    let alma = fa::ma(t);
    let alju = fa::ju(t);
    let alsa = fa::sa(t);
    let alur = fa::ur(t);
    let alne = (5.321159000 + 3.8127774000 * t) % D2PI;

    let (mut dp, mut de) = (0.0, 0.0);
    for row in NUT00A_PLANETARY.iter().rev() {
        let c = |k: usize| f64::from(row[k]);
        let arg = (c(0) * al
            + c(1) * af
            + c(2) * ad
            + c(3) * aom
            + c(4) * alme
            + c(5) * alve
            + c(6) * alea
            + c(7) * alma
            + c(8) * alju
            + c(9) * alsa
            + c(10) * alur
            + c(11) * alne
            + c(12) * apa)
            % D2PI;
        let (sarg, carg) = (arg.sin(), arg.cos());
        dp += c(13) * sarg + c(14) * carg;
        de += c(15) * sarg + c(16) * carg;
    }
    let dpsipl = dp * U2R;
    let depspl = de * U2R;

    Nutation {
        dpsi: dpsils + dpsipl,
        deps: depsls + depspl,
    }
}

/// IAU 2000A nutation with the IAU 2006 adjustments: the P03 correction
/// for the secular change of J2 and the rescaling of Δψ (Wallace &
/// Capitaine 2006, eq. 5).
#[must_use]
pub fn nut06a(tt: JulianDate) -> Nutation {
    let t = super::centuries_since_j2000(tt);
    // Factor correcting for the secular variation of J2.
    let fj2 = -2.7774e-6 * t;
    let n = nut00a(tt);
    Nutation {
        dpsi: n.dpsi + n.dpsi * (0.4697e-6 + fj2),
        deps: n.deps + n.deps * fj2,
    }
}

/// IAU 2000B nutation.
#[must_use]
pub fn nut00b(tt: JulianDate) -> Nutation {
    // Fixed offsets in place of the planetary terms.
    const DPPLAN: f64 = -0.135 * DMAS2R;
    const DEPLAN: f64 = 0.388 * DMAS2R;

    let t = super::centuries_since_j2000(tt);
    // Fundamental (Delaunay) arguments from Simon et al. (1994), linear.
    let el = (485868.249036 + (1717915923.2178) * t) % TURNAS * DAS2R;
    let elp = (1287104.79305 + (129596581.0481) * t) % TURNAS * DAS2R;
    let f = (335779.526232 + (1739527262.8478) * t) % TURNAS * DAS2R;
    let d = (1072260.70369 + (1602961601.2090) * t) % TURNAS * DAS2R;
    let om = (450160.398036 + (-6962890.5431) * t) % TURNAS * DAS2R;

    let (mut dp, mut de) = (0.0, 0.0);
    for &(nl, nlp, nf, nd, nom, ps, pst, pc, ec, ect, es) in NUT00B_LUNISOLAR.iter().rev() {
        let arg = (f64::from(nl) * el
            + f64::from(nlp) * elp
            + f64::from(nf) * f
            + f64::from(nd) * d
            + f64::from(nom) * om)
            % D2PI;
        let (sarg, carg) = (arg.sin(), arg.cos());
        dp += (ps + pst * t) * sarg + pc * carg;
        de += (ec + ect * t) * carg + es * sarg;
    }
    Nutation {
        dpsi: dp * U2R + DPPLAN,
        deps: de * U2R + DEPLAN,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn date() -> JulianDate {
        JulianDate::new(2400000.5, 53736.0).unwrap()
    }

    fn check(n: Nutation, dpsi: f64, deps: f64) {
        assert!((n.dpsi - dpsi).abs() < 1e-13, "dpsi {}", n.dpsi);
        assert!((n.deps - deps).abs() < 1e-13, "deps {}", n.deps);
    }

    #[test]
    fn erfa_test_values() {
        // ERFA t_erfa_c.c: t_nut00a, t_nut06a, t_nut00b (tolerance 1e-13).
        check(
            nut00a(date()),
            -0.9630909107115518431e-5,
            0.4063239174001678710e-4,
        );
        check(
            nut06a(date()),
            -0.9630912025820308797e-5,
            0.4063238496887249798e-4,
        );
        check(
            nut00b(date()),
            -0.9632552291148362783e-5,
            0.4063197106621159367e-4,
        );
        assert_eq!(NutationModel::default().nutation(date()), nut06a(date()));
        assert_eq!(NutationModel::Iau2000B.nutation(date()), nut00b(date()));
    }

    #[test]
    fn table_sizes() {
        assert_eq!(NUT00A_LUNISOLAR.len(), 678);
        assert_eq!(NUT00A_PLANETARY.len(), 687);
        assert_eq!(NUT00B_LUNISOLAR.len(), 77);
    }
}
