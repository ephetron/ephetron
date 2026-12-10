//! Fundamental arguments of the nutation theory (IERS Conventions 2003 and
//! 2010, §5.7.2; Simon et al., *Astron. Astrophys.* 282, 663 (1994); Souchay
//! et al., *Astron. Astrophys. Suppl.* 135, 111 (1999)).
//!
//! Derived from ERFA (BSD-3-Clause; see LICENSE-ERFA) routines `eraFal03`,
//! `eraFalp03`, `eraFaf03`, `eraFad03`, `eraFaom03`, `eraFame03`,
//! `eraFave03`, `eraFae03`, `eraFama03`, `eraFaju03`, `eraFasa03`,
//! `eraFaur03`, `eraFane03` and `eraFapa03`. Numeric literals are written
//! as in ERFA, to ease comparison.
//!
//! Each function takes `t`, TDB Julian centuries since J2000.0 (TT can be
//! used with no practical effect), and returns radians.

use super::consts::{D2PI, DAS2R, TURNAS};

/// Mean anomaly of the Moon, l.
#[must_use]
pub fn l(t: f64) -> f64 {
    (485868.249036 + t * (1717915923.2178 + t * (31.8792 + t * (0.051635 + t * (-0.00024470)))))
        % TURNAS
        * DAS2R
}

/// Mean anomaly of the Sun, l'.
#[must_use]
pub fn lp(t: f64) -> f64 {
    (1287104.793048 + t * (129596581.0481 + t * (-0.5532 + t * (0.000136 + t * (-0.00001149)))))
        % TURNAS
        * DAS2R
}

/// Mean longitude of the Moon minus that of the ascending node, F.
#[must_use]
pub fn f(t: f64) -> f64 {
    (335779.526232 + t * (1739527262.8478 + t * (-12.7512 + t * (-0.001037 + t * (0.00000417)))))
        % TURNAS
        * DAS2R
}

/// Mean elongation of the Moon from the Sun, D.
#[must_use]
pub fn d(t: f64) -> f64 {
    (1072260.703692 + t * (1602961601.2090 + t * (-6.3706 + t * (0.006593 + t * (-0.00003169)))))
        % TURNAS
        * DAS2R
}

/// Mean longitude of the Moon's ascending node, Ω.
#[must_use]
pub fn om(t: f64) -> f64 {
    (450160.398036 + t * (-6962890.5431 + t * (7.4722 + t * (0.007702 + t * (-0.00005939)))))
        % TURNAS
        * DAS2R
}

/// Mean longitude of Mercury.
#[must_use]
pub fn me(t: f64) -> f64 {
    (4.402608842 + 2608.7903141574 * t) % D2PI
}

/// Mean longitude of Venus.
#[must_use]
pub fn ve(t: f64) -> f64 {
    (3.176146697 + 1021.3285546211 * t) % D2PI
}

/// Mean longitude of the Earth.
#[must_use]
pub fn ea(t: f64) -> f64 {
    (1.753470314 + 628.3075849991 * t) % D2PI
}

/// Mean longitude of Mars.
#[must_use]
pub fn ma(t: f64) -> f64 {
    (6.203480913 + 334.0612426700 * t) % D2PI
}

/// Mean longitude of Jupiter.
#[must_use]
pub fn ju(t: f64) -> f64 {
    (0.599546497 + 52.9690962641 * t) % D2PI
}

/// Mean longitude of Saturn.
#[must_use]
pub fn sa(t: f64) -> f64 {
    (0.874016757 + 21.3299104960 * t) % D2PI
}

/// Mean longitude of Uranus.
#[must_use]
pub fn ur(t: f64) -> f64 {
    (5.481293872 + 7.4781598567 * t) % D2PI
}

/// Mean longitude of Neptune.
#[must_use]
pub fn ne(t: f64) -> f64 {
    (5.311886287 + 3.8133035638 * t) % D2PI
}

/// General accumulated precession in longitude, pA.
#[must_use]
pub fn pa(t: f64) -> f64 {
    (0.024381750 + 0.00000538691 * t) * t
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn erfa_test_values() {
        // ERFA t_erfa_c.c, t_fal03 … t_fapa03, all at t = 0.80, tolerance 1e-12.
        type Case = (fn(f64) -> f64, f64);
        let cases: [Case; 14] = [
            (l, 5.132369751108684150),
            (lp, 6.226797973505507345),
            (f, 0.2597711366745499518),
            (d, 1.946709205396925672),
            (om, -5.973618440951302183),
            (me, 5.417338184297289661),
            (ve, 3.424900460533758000),
            (ea, 1.744713738913081846),
            (ma, 3.275506840277781492),
            (ju, 5.275711665202481138),
            (sa, 5.371574539440827046),
            (ur, 5.180636450180413523),
            (ne, 2.079343830860413523),
            (pa, 0.1950884762240000000e-1),
        ];
        for (i, (func, expect)) in cases.iter().enumerate() {
            let v = func(0.80);
            assert!((v - expect).abs() < 1e-12, "case {i}: {v}");
        }
    }
}
