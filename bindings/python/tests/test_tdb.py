"""TDB - TT and the TT <-> TDB conversion, cross-checked against pyerfa."""

from __future__ import annotations

import erfa
import numpy as np
import pytest
from ephetron.time import Time, TimeScales, tdb_minus_tt

ULP_DAY_S = 2.0**-52 * 86400.0
J2000 = 2451545.0
MAIN_AMPLITUDE_S = 1.7e-3  # annual term, 1656.67e-6 s
MAIN_FREQUENCY = 6283.075849991  # rad per Julian millennium


def series_tolerance(jd: np.ndarray) -> float:
    """Bound on the difference between two correct evaluations of the series.

    The C build may fuse multiply-adds (FMA) in ``f * t + p``, which changes
    the rounding of each sine argument by up to one ulp of the argument. The
    annual term, with by far the largest amplitude, dominates: its error is
    the amplitude times one ulp of its largest argument. Allow twice that
    (both sides) plus twice the rounding of the result.
    """
    t_max = float(np.abs((jd - J2000) / 365250.0).max())
    arg_ulp = float(np.spacing(MAIN_FREQUENCY * t_max + 2 * np.pi))
    return 2 * MAIN_AMPLITUDE_S * arg_ulp + 2 * float(np.spacing(MAIN_AMPLITUDE_S))


@pytest.mark.parametrize(
    ("lo", "hi"),
    [(2415020, 2488070), (1_000_000, 3_000_000)],  # 1900-2100; -1975 to 3501
)
def test_series_matches_erfa_dtdb(lo: int, hi: int) -> None:
    rng = np.random.default_rng(lo)
    n = 50_000
    jd1 = rng.integers(lo, hi, size=n) + 0.5
    jd2 = rng.random(n)
    ut = rng.random(n)
    elong = rng.uniform(-np.pi, np.pi, n)
    u = rng.uniform(0.0, 6378.0, n)
    v = rng.uniform(-6357.0, 6357.0, n)
    ours = tdb_minus_tt(jd1, jd2, ut=ut, elong=elong, u=u, v=v)
    theirs = erfa.dtdb(jd1, jd2, ut, elong, u, v)
    assert np.abs(ours - theirs).max() <= series_tolerance(jd1)
    geo = tdb_minus_tt(jd1, jd2)
    np.testing.assert_allclose(
        geo, erfa.dtdb(jd1, jd2, 0.0, 0.0, 0.0, 0.0), rtol=0, atol=series_tolerance(jd1)
    )


def test_erfa_reference_value() -> None:
    # ERFA t_erfa_c.c, t_dtdb.
    dt = tdb_minus_tt(2448939.5, 0.123, ut=0.76543, elong=5.0123, u=5525.242, v=3190.0)
    assert dt == pytest.approx(-0.1280368005936998991e-2, abs=1e-15)


def test_tt_tdb_conversion_matches_erfa() -> None:
    ts = TimeScales()
    rng = np.random.default_rng(3)
    n = 200_000
    jd1 = rng.integers(1_000_000, 3_000_000, size=n) + 0.5
    jd2 = rng.random(n)
    tt = Time(jd1, jd2, scale="tt")
    tdb = ts.convert(tt, "tdb")
    e1, e2 = erfa.tttdb(jd1, jd2, erfa.dtdb(jd1, jd2, 0.0, 0.0, 0.0, 0.0))
    # Day-fraction rounding (see test_timescales) dominates the series error.
    tol = 4 * ULP_DAY_S
    assert np.abs(((tdb.jd1 - e1) + (tdb.jd2 - e2)) * 86400).max() <= tol
    back = ts.convert(tdb, "tt")
    assert np.abs(((back.jd1 - jd1) + (back.jd2 - jd2)) * 86400).max() <= tol
    # ERFA's eraTdbtt takes TDB - TT from the caller; evaluated at TDB it
    # differs from the exact inverse by under 1e-12 s.
    f1, f2 = erfa.tdbtt(tdb.jd1, tdb.jd2, erfa.dtdb(tdb.jd1, tdb.jd2, 0.0, 0.0, 0.0, 0.0))
    assert np.abs(((back.jd1 - f1) + (back.jd2 - f2)) * 86400).max() <= tol + 1e-12
    assert ts.describe().tdb == "Fairhead & Bretagnon (1990), geocentric"
