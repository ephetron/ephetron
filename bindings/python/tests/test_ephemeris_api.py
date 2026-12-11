"""Ephemeris API behaviour: errors, options and reports."""

from __future__ import annotations

from pathlib import Path

import pytest
from ephetron import Corrections, Ephemeris, KernelError, SpkKernel, Time, TimeScales


@pytest.fixture(scope="module")
def eph(de440s: Path) -> Ephemeris:
    return Ephemeris(de440s)


def test_body_centres_need_satellite_kernels(de440s: Path) -> None:
    eph = Ephemeris(SpkKernel(de440s), planet_center="body")
    with pytest.raises(KernelError, match="599"):
        eph.position("jupiter", Time(2451545.0, scale="tt"))
    # The Moon, Mercury and Venus are bodies in DE440s itself.
    eph.position("venus", Time(2451545.0, scale="tt"))
    assert "499-999" in eph.describe().planet_center


def test_dates_outside_the_kernel_raise(eph: Ephemeris) -> None:
    with pytest.raises(KernelError, match="outside the kernel"):
        eph.position("mars", Time(2600000.5, scale="tt"))
    with pytest.raises(KernelError, match="element 1"):
        eph.position("mars", Time([2451545.0, 2600000.5], scale="tt"))


def test_unknown_names_raise(eph: Ephemeris) -> None:
    t = Time(2451545.0, scale="tt")
    with pytest.raises(ValueError, match="unknown body"):
        eph.position("vulcan", t)  # type: ignore[call-overload]
    with pytest.raises(ValueError, match="unknown frame"):
        eph.position("mars", t, frame="galactic")  # type: ignore[call-overload]
    with pytest.raises(ValueError, match="unknown corrections"):
        eph.position("mars", t, corrections="partial")  # type: ignore[call-overload]


def test_time_errors_propagate(eph: Ephemeris) -> None:
    with pytest.raises(ValueError, match="1960"):
        eph.position("sun", Time(2430000.5, scale="utc"))


def test_named_corrections() -> None:
    assert Corrections.named("apparent") == Corrections()
    assert Corrections.named("astrometric") == Corrections(True, False, False)
    assert Corrections.named("geometric") == Corrections(False, False, False)


def test_report_names_models(de440s: Path) -> None:
    eph = Ephemeris(de440s, time_scales=TimeScales(nutation="iau2000b"))
    r = eph.describe()
    assert "2000B" in r.time.nutation
    assert "light-time" in r.apparent_place
    assert "4-9" in r.planet_center


def test_geometric_and_apparent_differ_by_aberration(eph: Ephemeris) -> None:
    """The Sun's apparent place trails the geometric one by about 20.5″
    (annual aberration) less the light-time motion, i.e. close to 20″."""
    t = Time(2460310.5, scale="tt")
    g = eph.position("sun", t, corrections="geometric")
    a = eph.position("sun", t)
    lag = (g.longitude - a.longitude) * 206264.806
    assert 19.5 < lag < 21.0
