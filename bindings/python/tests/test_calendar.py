"""Calendar and Julian date functions, cross-checked against pyerfa."""

from __future__ import annotations

import erfa
import numpy as np
import pytest
from ephetron.time import (
    Calendar,
    TimeError,
    calendar_from_jd,
    jd_from_calendar,
    normalize_jd,
)

RNG_SEED = 20261211
# ERFA's eraCal2jd accepts Gregorian years from -4799 and eraJd2cal Julian
# dates from -68569.5; the tests stay inside those ranges.


def test_gregorian_matches_erfa_cal2jd() -> None:
    rng = np.random.default_rng(RNG_SEED)
    first = jd_from_calendar(-4799, 1, 1, calendar="gregorian")[0] + 0.5
    jdn = rng.integers(int(first), 5_000_000, size=200_000)
    c = calendar_from_jd(jdn - 0.5, calendar="gregorian")
    y, m, d = c.year, c.month, c.day
    djm0, djm = erfa.cal2jd(y, m, d)
    # Both sides are integer algorithms on exactly representable values.
    np.testing.assert_array_equal(djm0 + djm, jdn - 0.5)
    jd1, jd2 = jd_from_calendar(y, m, d, calendar="gregorian")
    np.testing.assert_array_equal(jd1, jdn - 0.5)
    np.testing.assert_array_equal(jd2, 0.0)


def test_jd2cal_matches_erfa() -> None:
    rng = np.random.default_rng(RNG_SEED + 1)
    n = 200_000
    jd1 = rng.integers(-68569, 5_000_000, size=n) + 0.5
    jd2 = rng.random(n)
    ours = calendar_from_jd(jd1, jd2, calendar="gregorian")
    iy, im, iday, fd = erfa.jd2cal(jd1, jd2)
    np.testing.assert_array_equal(ours.year, iy)
    np.testing.assert_array_equal(ours.month, im)
    np.testing.assert_array_equal(ours.day, iday)
    # Our input is already normalised, so our fraction is jd2 exactly;
    # ERFA recombines the parts with a compensated sum, which can be off by
    # one ulp of the day fraction (1.1e-16).
    frac = (ours.hour * 3600 + ours.minute * 60 + ours.second) / 86400.0
    np.testing.assert_allclose(frac, fd, rtol=0, atol=2.3e-16)


def test_round_trip_all_calendars() -> None:
    rng = np.random.default_rng(RNG_SEED + 2)
    n = 100_000
    jd1 = rng.integers(-360_000_000, 360_000_000, size=n) + 0.5
    jd2 = rng.random(n)
    for cal in ("gregorian", "julian", "mixed"):
        c = calendar_from_jd(jd1, jd2, calendar=cal)
        a, b = jd_from_calendar(c.year, c.month, c.day, c.hour, c.minute, c.second, calendar=cal)
        np.testing.assert_array_equal(a, jd1)
        # seconds → fraction of day: one rounding each way.
        np.testing.assert_allclose(b, jd2, rtol=0, atol=2.3e-16)


def test_scalars_and_known_dates() -> None:
    assert jd_from_calendar(2000, 1, 1, 12) == (2451544.5, 0.5)
    # Meeus, Astronomical Algorithms, 2nd ed., examples 7.a and 7.b.
    jd1, jd2 = jd_from_calendar(1957, 10, 4, 19, 26, 24.0)
    assert jd1 + jd2 == pytest.approx(2436116.31, abs=1e-9)
    assert jd_from_calendar(333, 1, 27, 12) == (1842712.5, 0.5)
    c = calendar_from_jd(2299160.5)
    assert (c.year, c.month, c.day) == (1582, 10, 15)
    c = calendar_from_jd(2299159.5)
    assert (c.year, c.month, c.day) == (1582, 10, 4)
    c = calendar_from_jd(2299159.5, calendar="gregorian")
    assert (c.year, c.month, c.day) == (1582, 10, 14)
    assert isinstance(c.year, int) and isinstance(c.second, float)


def test_custom_switch() -> None:
    britain = Calendar.mixed(2361222)  # 1752-09-14 Gregorian
    assert jd_from_calendar(1752, 9, 2, calendar=britain)[0] + 0.5 == 2361221
    with pytest.raises(TimeError, match="does not exist"):
        jd_from_calendar(1752, 9, 10, calendar=britain)
    # 1700 was a leap year in Britain (Julian) but not in the 1582 calendar.
    jd_from_calendar(1700, 2, 29, calendar=britain)
    with pytest.raises(TimeError):
        jd_from_calendar(1700, 2, 29)


def test_errors_name_the_element() -> None:
    with pytest.raises(TimeError, match="element 2: 2001-02-29"):
        jd_from_calendar(2001, 2, [27, 28, 29])
    with pytest.raises(TimeError, match="month must be an integer"):
        jd_from_calendar(2001, 2.5, 1)
    with pytest.raises(TimeError, match="time of day"):
        jd_from_calendar(2001, 2, 1, 24)
    with pytest.raises(TimeError, match="finite"):
        normalize_jd(float("nan"))
    with pytest.raises(ValueError, match="unknown calendar"):
        Calendar("coptic")  # type: ignore[arg-type]


def test_shapes_broadcast() -> None:
    jd1, jd2 = jd_from_calendar(np.array([[2000], [2001]]), 1, [1, 2, 3])
    assert jd1.shape == (2, 3) and jd2.shape == (2, 3)
    a, b = normalize_jd(np.array([2451545.25, 2451545.75]))
    np.testing.assert_array_equal(a, [2451544.5, 2451545.5])
    np.testing.assert_array_equal(b, [0.75, 0.25])
    assert normalize_jd(2400000.5, 51544.5) == (2451544.5, 0.5)
