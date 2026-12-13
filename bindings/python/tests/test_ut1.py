"""UT1 and ΔT: conversions cross-checked against pyerfa; the built-in ΔT
model checked against its published sources.

Conversion tolerances are 4 ulps of the day fraction, as justified in
test_timescales.py.
"""

from __future__ import annotations

from pathlib import Path

import erfa
import numpy as np
import numpy.typing as npt
import pytest
from ephetron.time import (
    DeltaTRangeError,
    DeltaTTable,
    EopRangeError,
    EopTable,
    Time,
    TimeScales,
)

ULP_DAY_S = 2.0**-52 * 86400.0
TOL_S = 4 * ULP_DAY_S
FloatArray = npt.NDArray[np.float64]
# Julian dates (midnight) of the first UTC day after each leap second.
LEAP_JDS = [
    2400000.5 + m
    for m in (
        41499,
        41683,
        42048,
        42413,
        42778,
        43144,
        43509,
        43874,
        44239,
        44786,
        45151,
        45516,
        46247,
        47161,
        47892,
        48257,
        48804,
        49169,
        49534,
        50083,
        50630,
        51179,
        53736,
        54832,
        56109,
        57204,
        57754,
    )
]


def diff_s(a: Time[FloatArray], b1: FloatArray, b2: FloatArray) -> float:
    return float(np.abs(((a.jd1 - b1) + (a.jd2 - b2)) * 86400.0).max())


def random_utc(n: int, seed: int) -> Time[FloatArray]:
    rng = np.random.default_rng(seed)
    jd1 = rng.integers(2441318, 2461580, size=n) + 0.5  # 1972 to 2027
    return Time(jd1, rng.random(n), scale="utc")


def test_constant_dut1_matches_erfa() -> None:
    utc = random_utc(100_000, 1)
    dut1 = -0.4321
    ts = TimeScales(ut1_minus_utc=dut1)
    ut1 = ts.convert(utc, "ut1")
    e1, e2 = erfa.utcut1(utc.jd1, utc.jd2, dut1)
    assert diff_s(ut1, e1, e2) <= TOL_S
    back = ts.convert(ut1, "utc")
    assert diff_s(back, utc.jd1, utc.jd2) <= TOL_S
    # eraUt1utc treats a constant UT1 - UTC given for up to about three days
    # after a leap second as the pre-leap value (so it is not the inverse of
    # eraUtcut1 there); this library applies the value as given. Compare
    # away from leap seconds.
    f1, f2 = erfa.ut1utc(ut1.jd1, ut1.jd2, dut1)
    near = np.zeros(utc.shape, dtype=bool)
    for leap_jd in LEAP_JDS:
        near |= (utc.jd1 > leap_jd - 2) & (utc.jd1 < leap_jd + 4)
    assert near.any() and (~near).sum() > 90_000
    far = ~near
    assert np.abs(((back.jd1 - f1) + (back.jd2 - f2))[far] * 86400.0).max() <= TOL_S


def test_constant_dut1_next_to_a_leap_second() -> None:
    # 1996-01-01 07:00 UTC, the day after a leap second: UT1 = UTC + DUT1
    # exactly, both ways.
    ts = TimeScales(ut1_minus_utc=-0.4321)
    utc = ts.utc(1996, 1, 1, 7)
    ut1 = ts.convert(utc, "ut1")
    assert ((ut1.jd1 - utc.jd1) + (ut1.jd2 - utc.jd2)) * 86400 == pytest.approx(-0.4321, abs=1e-9)
    back = ts.convert(ut1, "utc")
    assert abs(((back.jd1 - utc.jd1) + (back.jd2 - utc.jd2)) * 86400) <= TOL_S


def test_constant_delta_t_matches_erfa() -> None:
    rng = np.random.default_rng(2)
    n = 100_000
    tt = Time(rng.integers(0, 4_000_000, size=n) + 0.5, rng.random(n), scale="tt")
    dt = 12345.678
    ts = TimeScales(delta_t=dt)
    ut1 = ts.convert(tt, "ut1")
    e1, e2 = erfa.ttut1(tt.jd1, tt.jd2, dt)
    assert diff_s(ut1, e1, e2) <= TOL_S
    back = ts.convert(ut1, "tt")
    f1, f2 = erfa.ut1tt(ut1.jd1, ut1.jd2, dt)
    assert diff_s(back, f1, f2) <= TOL_S
    tai = ts.convert(ut1, "tai")
    g1, g2 = erfa.ut1tai(ut1.jd1, ut1.jd2, -(dt - 32.184))
    assert diff_s(tai, g1, g2) <= TOL_S
    d = ts.delta_t(tt)
    assert np.all(d.seconds == dt) and np.all(d.regime == "user-supplied")


def test_eop_table() -> None:
    # A smooth UT1 - TAI (a quadratic, which 4-point interpolation
    # reproduces exactly), tabulated as UT1 - UTC across leap seconds.
    ts0 = TimeScales()
    mjd = np.arange(57000.0, 58000.0)  # 2014-12-09 to 2017-09-04
    tai_of_nodes = ts0.convert(Time(mjd + 2400000.5, scale="utc"), "tai")
    dat = ((tai_of_nodes.jd1 - 2400000.5 - mjd) + tai_of_nodes.jd2) * 86400.0

    def ut1_minus_tai(tai_mjd: FloatArray) -> FloatArray:
        u = (tai_mjd - 57500.0) / 1000.0
        return -35.6 - 0.8 * u + 0.1 * u * u

    nodes_tai = mjd + dat / 86400.0
    dut1 = ut1_minus_tai(nodes_tai) + dat
    ts = TimeScales(ut1_minus_utc=EopTable(mjd, dut1, name="synthetic"))
    rng = np.random.default_rng(3)
    tai_mjd = rng.uniform(57000.01, 57998.99, 50_000)
    tai = Time(2400000.5, tai_mjd, scale="tai")
    ut1 = ts.convert(tai, "ut1")
    expect = ut1_minus_tai(tai_mjd)
    got = ((ut1.jd1 - tai.jd1) + (ut1.jd2 - tai.jd2)) * 86400.0
    # Interpolation is exact for a quadratic; what remains is rounding of
    # the day fraction (4 ulps) and of the interpolation weights.
    assert np.abs(got - expect).max() <= TOL_S + 1e-12
    back = ts.convert(ut1, "tai")
    assert diff_s(back, tai.jd1, tai.jd2) <= TOL_S
    assert "synthetic" in ts.describe().ut1
    with pytest.raises(EopRangeError, match="outside the UT1 - UTC table"):
        ts.convert(Time(2400000.5 + 58100.0, scale="tai"), "ut1")


def year_to_tt(year: float | FloatArray) -> Time[FloatArray]:
    return Time(2451545.0, (np.asarray(year, dtype=np.float64) - 2000.0) * 365.25, scale="tt")


def test_builtin_matches_published_spline_knots() -> None:
    # Morrison et al. (2021), Table S15: ΔT at knot K_i is a_0 of row i.
    knots = {
        -720.0: 20371.848,
        -100.0: 11557.668,
        400.0: 6535.116,
        1000.0: 1650.393,
        1600.0: 109.127,
        1800.0: 18.367,
        1900.0: -1.977,
        1950.0: 28.932,
        1953.0: 30.002,
    }
    ts = TimeScales()
    d = ts.delta_t(year_to_tt(np.array(list(knots))))
    np.testing.assert_allclose(d.seconds, list(knots.values()), rtol=0, atol=1e-9)
    assert set(d.regime) == {"reconstructed"}


DELTA_T_FIXTURE = Path(__file__).resolve().parents[3] / "fixtures" / "delta_t" / "measured.csv"


def test_builtin_matches_measured_delta_t() -> None:
    """The shared measured-ΔT fixture (tools/build_delta_t.py), also read by
    the Rust and JavaScript tests: IERS EOP 20 C04 every 30 days from 1962
    (within 2 ms) and the USNO half-yearly values 1955.0-1961.5 (0.02 s)."""
    lines = [x for x in DELTA_T_FIXTURE.read_text().splitlines() if not x.startswith("#")]
    assert lines[0] == "source,date,mjd_tt,delta_t,tolerance"
    rows = [x.split(",") for x in lines[1:]]
    mjd_tt, measured, tol = (np.array([float(r[k]) for r in rows]) for k in (2, 3, 4))
    d = TimeScales().delta_t(Time(2400000.5, mjd_tt, scale="tt"))
    bad = np.abs(d.seconds - measured) > tol
    assert not bad.any(), [r[1] for r, b in zip(rows, bad, strict=True) if b]
    assert set(d.regime) <= {"observed", "predicted"}
    assert sum(r[0] == "usno" for r in rows) == 14


def test_builtin_regimes_and_policy() -> None:
    strict = TimeScales(delta_t_extrapolation=False)
    assert (
        strict.delta_t(year_to_tt(2000.0)[()] if False else Time(2451545.0, scale="tt")).regime
        == "observed"
    )
    with pytest.raises(DeltaTRangeError, match="extrapolated"):
        strict.delta_t(Time(2488070.0, scale="tt"))  # 2100
    with pytest.raises(DeltaTRangeError):
        strict.convert(Time(1000000.0, scale="tt"), "ut1")  # -1975
    lenient = TimeScales()  # the default: extrapolation allowed
    d = lenient.delta_t(Time([1000000.0, 2488070.0], scale="tt"))
    assert list(d.regime) == ["extrapolated", "extrapolated"]
    assert lenient.describe().delta_t_policy == "allow extrapolation"
    assert strict.describe().delta_t_policy == "strict"
    assert strict.describe().ut1.startswith("TT - ΔT, ΔT model ephetron-")


def test_espenak_meeus_and_tables() -> None:
    em = TimeScales(delta_t="espenak-meeus-2006")
    # The 1900-1920 polynomial's constant term (NASA, Polynomial
    # Expressions for Delta T).
    assert em.delta_t(Time(2415020.0, scale="tt")).seconds == pytest.approx(-2.79, abs=0.01)
    table = DeltaTTable([2000.0, 2010.0, 2020.0, 2030.0], [63.8, 66.1, 69.4, 70.0], name="mine")
    ts = TimeScales(delta_t=table)
    d = ts.delta_t(Time(2451545.0 + 3652.5, scale="tt"))
    assert d.seconds == pytest.approx(66.1, abs=1e-12)
    assert d.regime == "user-supplied"
    with pytest.raises(DeltaTRangeError, match="outside the ΔT table"):
        ts.delta_t(Time(2451545.0 - 1.0, scale="tt"))
    with pytest.raises(ValueError, match="delta_t must be"):
        TimeScales(delta_t="stephenson")  # type: ignore[arg-type]
