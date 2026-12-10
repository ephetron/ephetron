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
