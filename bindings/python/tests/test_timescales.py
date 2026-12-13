"""Time-scale conversions, cross-checked against pyerfa.

Tolerances: a normalised two-part Julian date keeps the fraction of the day
in [0, 1), where one ulp is 2**-52 days (19 ps). Each conversion is a few
additions and multiplications of the fraction, each rounding by at most
half an ulp, on both sides of the comparison; ERFA also splits the date
differently. Agreement within 4 ulps (77 ps) therefore means "the same
arithmetic"; any real difference in the algorithm or the leap-second data
shows up as microseconds or more.
"""

from __future__ import annotations

from pathlib import Path

import erfa
import numpy as np
import numpy.typing as npt
import pytest
from ephetron.time import Scale, Time, TimeError, TimeScales, UtcRangeError

ULP_DAY_S = 2.0**-52 * 86400.0
TOL_S = 4 * ULP_DAY_S
UTC_START_JD = 2436934.5  # 1960-01-01
EXPIRY_JD = 2461584.5  # 2027-06-28, built-in table expiry

FloatArray = npt.NDArray[np.float64]


def seconds_between(a1: FloatArray, a2: FloatArray, b1: FloatArray, b2: FloatArray) -> FloatArray:
    return ((a1 - b1) + (a2 - b2)) * 86400.0


@pytest.fixture(scope="module")
def ts() -> TimeScales:
    return TimeScales()


@pytest.fixture(scope="module")
def utc_grid() -> Time[FloatArray]:
    rng = np.random.default_rng(20261211)
    n = 200_000
    jd1 = rng.integers(int(UTC_START_JD), int(EXPIRY_JD), size=n) + 0.5
    return Time(jd1, rng.random(n), scale="utc")


def test_utc_tai_tt_match_erfa(ts: TimeScales, utc_grid: Time[FloatArray]) -> None:
    tai = ts.convert(utc_grid, "tai")
    e1, e2 = erfa.utctai(utc_grid.jd1, utc_grid.jd2)
    assert np.abs(seconds_between(tai.jd1, tai.jd2, e1, e2)).max() <= TOL_S

    utc = ts.convert(tai, Scale.UTC)
    f1, f2 = erfa.taiutc(tai.jd1, tai.jd2)
    assert np.abs(seconds_between(utc.jd1, utc.jd2, f1, f2)).max() <= TOL_S
    assert np.abs(seconds_between(utc.jd1, utc.jd2, utc_grid.jd1, utc_grid.jd2)).max() <= TOL_S

    tt = ts.convert(tai, "tt")
    g1, g2 = erfa.taitt(tai.jd1, tai.jd2)
    assert np.abs(seconds_between(tt.jd1, tt.jd2, g1, g2)).max() <= TOL_S
    h1, h2 = erfa.tttai(tt.jd1, tt.jd2)
    back = ts.convert(tt, "tai")
    assert np.abs(seconds_between(back.jd1, back.jd2, h1, h2)).max() <= TOL_S

    direct = ts.convert(utc_grid, "tt")
    assert np.abs(seconds_between(direct.jd1, direct.jd2, tt.jd1, tt.jd2)).max() <= TOL_S


def _whole_second_leap_days() -> list[float]:
    """Julian dates (midnight) of the UTC days that end in a leap second."""
    days = []
    for jd in np.arange(2441317.5, EXPIRY_JD - 1):  # 1972-01-01 on
        a = erfa.dat(*erfa.jd2cal(jd, 0.0)[:3], 0.0)
        b = erfa.dat(*erfa.jd2cal(jd + 1, 0.0)[:3], 0.0)
        if abs(b - a) > 0.5:
            days.append(float(jd))
    return days


def test_utc_calendar_matches_erfa_dtf2d(ts: TimeScales) -> None:
    rng = np.random.default_rng(7)
    n = 50_000
    jdn = rng.integers(int(UTC_START_JD) + 1, int(EXPIRY_JD), size=n)
    days = np.concatenate([jdn - 0.5, _whole_second_leap_days()])
    y, m, d, _ = erfa.jd2cal(days, 0.0)
    hour = rng.integers(0, 24, size=days.size)
    minute = rng.integers(0, 60, size=days.size)
    second = rng.random(days.size) * 60.0
    t = ts.utc(y, m, d, hour, minute, second)
    e1, e2 = erfa.dtf2d("UTC", y, m, d, hour, minute, second)
    assert np.abs(seconds_between(t.jd1, t.jd2, e1, e2)).max() <= TOL_S


def test_utc_to_calendar_matches_erfa_d2dtf(ts: TimeScales) -> None:
    # 1972 on: before that ERFA's eraD2dtf does not rescale the day for the
    # fractional jumps between the 1960s TAI - UTC expressions, while
    # eraDtf2d and eraUtctai do; this library rescales consistently.
    rng = np.random.default_rng(8)
    n = 50_000
    jd1 = np.concatenate(
        [rng.integers(2441317, int(EXPIRY_JD), size=n) + 0.5, _whole_second_leap_days()]
    )
    jd2 = rng.random(jd1.size)
    ours = ts.utc_to_calendar(Time(jd1, jd2, scale="utc"))
    y, m, d, ihmsf = erfa.d2dtf("UTC", 9, jd1, jd2)
    np.testing.assert_array_equal(ours.year, y)
    np.testing.assert_array_equal(ours.month, m)
    np.testing.assert_array_equal(ours.day, d)
    ours_s = ours.hour * 3600.0 + ours.minute * 60.0 + ours.second
    theirs_s = ihmsf["h"] * 3600.0 + ihmsf["m"] * 60.0 + ihmsf["s"] + ihmsf["f"] * 1e-9
    # ERFA rounds to 1 ns (ndp=9); allow for the rounding and the 4-ulp bound.
    assert np.abs(ours_s - theirs_s).max() <= 0.5e-9 + TOL_S


def test_leap_second_round_trip(ts: TimeScales) -> None:
    t = ts.utc(2016, 12, 31, 23, 59, 60.25)
    c = ts.utc_to_calendar(t)
    assert (c.year, c.month, c.day, c.hour, c.minute) == (2016, 12, 31, 23, 59)
    assert c.second == pytest.approx(60.25, abs=1e-9)
    tai = ts.convert(t, "tai")
    c2 = ts.utc_to_calendar(ts.convert(tai, "utc"))
    assert (c2.hour, c2.minute) == (23, 59) and c2.second == pytest.approx(60.25, abs=1e-9)
    with pytest.raises(TimeError, match="invalid UTC time"):
        ts.utc(2016, 12, 30, 23, 59, 60.0)


def test_utc_range_policy() -> None:
    strict = TimeScales(utc_beyond_table="error")
    with pytest.raises(UtcRangeError, match="before 1960"):
        strict.utc(1959, 12, 31, 23, 59, 59.0)
    with pytest.raises(UtcRangeError, match="expiry 2027-06-28"):
        strict.utc(2027, 6, 28)
    strict.utc(2027, 6, 27, 23, 59, 59.0)
    tt = Time(2470000.5, 0.0, scale="tt")
    with pytest.raises(UtcRangeError, match="element 1"):
        strict.convert(Time([2460000.5, 2470000.5], scale="tt"), "utc")

    lenient = TimeScales()  # the default: assume no new leap seconds
    utc = lenient.convert(tt, "utc")
    assert (tt.jd1 - utc.jd1) + (tt.jd2 - utc.jd2) == pytest.approx(69.184 / 86400, abs=1e-15)
    with pytest.raises(UtcRangeError):
        lenient.utc(1959, 12, 31)
    assert lenient.describe().utc_policy == "assume no new leap seconds"
    assert strict.describe().utc_policy == "strict"
    assert "expires 2027-06-28" in strict.describe().leap_seconds
    with pytest.raises(ValueError, match="utc_beyond_table"):
        TimeScales(utc_beyond_table="ignore")  # type: ignore[arg-type]


LEAP_FILE_HEADER = """#  Updated through IERS Bulletin 99 issued in July 2030
#
#  File expires on 28 June 2031
#
#    MJD        Date        TAI-UTC (s)
"""


def test_newer_leap_second_file(tmp_path: Path) -> None:
    # The built-in history, with a later expiry and no new leap seconds.
    rows = []
    for jd in np.arange(2441317.5, 2457754.5 + 1):
        a = erfa.dat(*erfa.jd2cal(jd - 1, 0.0)[:3], 0.0) if jd > 2441317.5 else None
        b = erfa.dat(*erfa.jd2cal(jd, 0.0)[:3], 0.0)
        if a is None or a != b:
            y, m, d, _ = erfa.jd2cal(jd, 0.0)
            rows.append(f"    {jd - 2400000.5:.1f}  {d:2d} {m:2d} {y}  {b:6.0f}\n")
    path = tmp_path / "Leap_Second.dat"
    path.write_text(LEAP_FILE_HEADER + "".join(rows), encoding="utf-8")
    ts = TimeScales(leap_second_file=path, utc_beyond_table="error")
    assert ts.describe().leap_seconds == (
        "IERS Leap_Second.dat, Bulletin 99 issued in July 2030; expires 2031-06-28"
    )
    ts.utc(2030, 1, 1)
    with pytest.raises(UtcRangeError):
        ts.utc(2031, 6, 28)
    path.write_text(LEAP_FILE_HEADER, encoding="utf-8")
    with pytest.raises(TimeError, match="no leap seconds"):
        TimeScales(leap_second_file=path)


def test_time_object() -> None:
    t = Time(2451545.0, scale="tt")
    assert (t.jd1, t.jd2, t.scale) == (2451544.5, 0.5, Scale.TT)
    assert t.jd == 2451545.0 and t.mjd == 51544.5 and t.shape == ()
    assert t == Time(2451544.5, 0.5, scale=Scale.TT)
    assert t != Time(2451544.5, 0.5, scale="tai")
    a = Time(np.array([[2451545.0, 2451546.25]]), scale="utc")
    assert a.shape == (1, 2)
    np.testing.assert_array_equal(a.jd2, [[0.5, 0.75]])
    assert str(Scale.TT) == "TT"
    with pytest.raises(ValueError):
        Time(0.0, scale="gps")  # type: ignore[call-overload]


def test_time_from_calendar() -> None:
    t = Time.from_calendar(2000, 1, 1, 12, scale="tt")
    assert (t.jd1, t.jd2, t.scale) == (2451544.5, 0.5, Scale.TT)
    # Before the 1582 reform the mixed calendar is Julian.
    assert Time.from_calendar(1582, 10, 4, scale="ut1").jd == 2299159.5
    assert Time.from_calendar(1582, 10, 4, scale="ut1", calendar="gregorian").jd == 2299149.5
    days = Time.from_calendar(2024, 1, np.arange(1, 4), 6, scale="tdb")
    assert days.shape == (3,)
    np.testing.assert_array_equal(days.jd2, 0.25)
    with pytest.raises(TimeError, match=r"TimeScales\.utc"):
        Time.from_calendar(2024, 1, 1, scale="utc")
