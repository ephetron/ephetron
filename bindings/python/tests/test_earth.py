"""Nutation (and later sidereal time), cross-checked against pyerfa."""

from __future__ import annotations

import erfa
import numpy as np
import pytest
from ephetron.earth import nutation

DAS2R = 4.848136811095359935899141e-6
J2000 = 2451545.0
# Sum of the absolute amplitudes of all IAU 2000A terms in Δψ, radians
# (from the coefficient tables; Δε is about half).
SUM_AMPLITUDES = 1.0e-4
# Fastest fundamental argument (F), arcseconds per Julian century.
FASTEST_RATE_AS = 1739527262.8478
# Largest sum of |multipliers| of the fundamental arguments in one term.
MAX_MULTIPLIERS = 8


def nutation_tolerance(jd: np.ndarray) -> float:
    """Bound on the difference between two correct evaluations.

    The C build may fuse multiply-adds (FMA) in the polynomials for the
    fundamental arguments, changing each by up to one ulp of its value
    before reduction (largest for F). A term's argument combines at most
    MAX_MULTIPLIERS of them, and each term's change is its amplitude times
    its argument's change; summed over all terms (twice, for both sides).
    The smallest coefficient unit, 0.1 microarcsecond = 4.8e-13 rad, stays
    far above this bound, so a wrong coefficient cannot pass.
    """
    t_max = float(np.abs((jd - J2000) / 36525.0).max())
    arg_err = MAX_MULTIPLIERS * float(np.spacing(FASTEST_RATE_AS * max(t_max, 1.0))) * DAS2R
    return 2 * SUM_AMPLITUDES * arg_err


@pytest.mark.parametrize(
    ("lo", "hi"),
    [(2415020, 2488070), (1_000_000, 3_000_000)],  # 1900-2100; -1975 to 3501
)
@pytest.mark.parametrize(
    ("model", "reference"), [("iau2000a", erfa.nut06a), ("iau2000b", erfa.nut00b)]
)
def test_nutation_matches_erfa(lo: int, hi: int, model: str, reference: object) -> None:
    rng = np.random.default_rng(lo)
    n = 50_000
    jd1 = rng.integers(lo, hi, size=n) + 0.5
    jd2 = rng.random(n)
    dpsi, deps = nutation(jd1, jd2, model=model)  # type: ignore[call-overload]
    e1, e2 = reference(jd1, jd2)  # type: ignore[operator]
    tol = nutation_tolerance(jd1)
    assert tol < 4.8e-13
    assert np.abs(dpsi - e1).max() <= tol
    assert np.abs(deps - e2).max() <= tol


def test_nutation_scalar_and_errors() -> None:
    dpsi, deps = nutation(2400000.5, 53736.0)
    # ERFA t_erfa_c.c, t_nut06a.
    assert dpsi == pytest.approx(-0.9630912025820308797e-5, abs=1e-13)
    assert deps == pytest.approx(0.4063238496887249798e-4, abs=1e-13)
    with pytest.raises(ValueError, match="nutation must be"):
        nutation(2451545.0, model="iau1980")  # type: ignore[call-overload]


# --- Earth rotation angle and sidereal time ---------------------------------

ERA_RATE = 0.00273781191135448  # turns per day beyond one, eraEra00
TWO_PI = 2 * np.pi
MAS = DAS2R / 1e3


def angle_diff(a: np.ndarray, b: np.ndarray) -> float:
    d = np.abs(np.asarray(a) - np.asarray(b))
    return float(np.minimum(d, TWO_PI - d).max())


def era_tolerance(jd: np.ndarray) -> float:
    """Bound on the ERA difference between two correct evaluations.

    The C build fuses ``0.7790572732640 + rate*t`` into one FMA (checked
    by emulation with math.fma: bit-for-bit agreement with pyerfa), while
    Rust rounds the product first. That changes the turn count by at most
    one ulp of the product plus one ulp of the sum. The product with 2π and
    its rounding add one ulp of the result on each side.
    """
    t = float(np.abs(jd - J2000).max())
    turns = ERA_RATE * t + 2.0
    spacing = float(np.spacing(turns))
    return TWO_PI * 2 * spacing + 2 * float(np.spacing(TWO_PI * turns))


# Rounding in the bias-precession-nutation matrix (products of unit-size
# elements, about 20 roundings of 2**-53 each) and in the CIO locator,
# rounded up.
MATRIX_ROUNDING = 1e-14


@pytest.mark.parametrize(("lo", "hi"), [(2415020, 2488070), (1_000_000, 3_000_000)])
def test_sidereal_time_matches_erfa(lo: int, hi: int) -> None:
    from ephetron.time import Time, TimeScales

    rng = np.random.default_rng(lo + 7)
    n = 50_000
    jd1 = rng.integers(lo, hi, size=n) + 0.5
    jd2 = rng.random(n)
    ts = TimeScales(delta_t=69.0)
    t = Time(jd1, jd2, scale="ut1")
    tt = ts.convert(t, "tt")

    tol_era = era_tolerance(jd1)
    assert angle_diff(ts.earth_rotation_angle(t), erfa.era00(jd1, jd2)) <= tol_era
    gmst = erfa.gmst06(jd1, jd2, tt.jd1, tt.jd2)
    assert angle_diff(ts.gmst(t), gmst) <= tol_era
    tol_gast = tol_era + nutation_tolerance(jd1) + MATRIX_ROUNDING
    gast = erfa.gst06a(jd1, jd2, tt.jd1, tt.jd2)
    assert angle_diff(ts.gast(t), gast) <= tol_gast
    # eraEe06a evaluates both sidereal times at UT1 = 0, so ERA cancels
    # there; here it is evaluated at the real UT1 and rounds on each side.
    ee = ts.equation_of_equinoxes(t)
    assert np.abs(ee - erfa.ee06a(tt.jd1, tt.jd2)).max() <= 2 * tol_era + tol_gast


def test_iau2000b_pole_within_one_mas() -> None:
    """IAU 2000B places the pole within 1.001 mas of IAU 2000A over
    1995-2050 (McCarthy & Luzum 2003; the maximum is as documented for
    ERFA's eraNut00b, with the Luzum 2001 offsets). The pole offset is
    sqrt((Δ(Δψ)·sin ε)² + Δ(Δε)²); in GAST the difference is Δ(Δψ)·cos ε
    instead, which reaches about 2.3 mas."""
    jd = np.linspace(2449718.5, 2469807.5, 20_000)  # 1995-01-01 to 2050-01-01
    a_psi, a_eps = nutation(jd)
    b_psi, b_eps = nutation(jd, model="iau2000b")
    eps = erfa.obl06(jd, 0.0)
    pole = np.hypot((a_psi - b_psi) * np.sin(eps), a_eps - b_eps)
    assert pole.max() < 1.001 * MAS


def test_sidereal_scalar_utc_and_report() -> None:
    from ephetron.time import Time, TimeScales

    ts = TimeScales(delta_t=0.0)
    t = Time(2400000.5, 53736.0, scale="tt")
    # ERFA t_erfa_c.c: t_gst06a, t_gmst06 (UT1 = TT), 1e-12.
    assert ts.gast(t) == pytest.approx(1.754166137675019159, abs=1e-12)
    assert ts.gmst(t) == pytest.approx(1.754174971870091203, abs=1e-12)
    assert isinstance(ts.gast(t), float)
    utc = TimeScales().utc(2024, 3, 20, 12, 0, 0)
    assert 0.0 <= TimeScales().gast(utc) < TWO_PI
    report = TimeScales(nutation="iau2000b").describe()
    assert report.nutation == "IAU 2000B"
    assert report.precession == "IAU 2006 (P03)"
    with pytest.raises(ValueError, match="nutation must be"):
        TimeScales(nutation="iau1980")  # type: ignore[arg-type]
