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


def test_center_arguments(eph: Ephemeris) -> None:
    t = Time(2451545.0, scale="tt")
    with pytest.raises(ValueError, match="needs latitude"):
        eph.position("moon", t, center="topocentric", latitude=0.5)
    with pytest.raises(ValueError, match="only for center='topocentric'"):
        eph.position("moon", t, latitude=0.5, longitude=0.1)
    with pytest.raises(ValueError, match="center must be"):
        eph.position("moon", t, center="selenocentric")  # type: ignore[call-overload]
    with pytest.raises(ValueError, match="centre"):
        eph.position("earth", t)
    with pytest.raises(ValueError, match="centre"):
        eph.position("sun", t, center="heliocentric")
    with pytest.raises(ValueError, match="invalid observer"):
        eph.position("moon", t, center="topocentric", latitude=2.0, longitude=0.0)
    # The Earth seen from the Sun is the Sun seen from the Earth, reversed.
    e = eph.position("earth", t, center="heliocentric", corrections="geometric", frame="icrf")
    s = eph.position("sun", t, corrections="geometric", frame="icrf")
    assert e.distance == pytest.approx(s.distance, abs=1e-15)
    assert e.latitude == pytest.approx(-s.latitude, abs=1e-14)


def test_topocentric_broadcasts_and_differs_by_the_parallax(eph: Ephemeris) -> None:
    t = Time([2451545.0, 2451545.25], scale="tt")
    geo = eph.position("moon", t)
    topo = eph.position("moon", t, center="topocentric", latitude=[0.0, 0.9], longitude=0.0)
    assert topo.longitude.shape == (2,)
    # The lunar horizontal parallax is about 1 degree.
    diff = abs(topo.longitude - geo.longitude) + abs(topo.latitude - geo.latitude)
    assert ((diff > 1e-4) & (diff < 0.03)).all()


def test_j2000_frames(eph: Ephemeris) -> None:
    t = Time(2460310.5, scale="tt")
    icrf = eph.position("mars", t, frame="icrf")
    j2000 = eph.position("mars", t, frame="mean-equator-j2000")
    # The frame bias is about 23 mas.
    assert 0 < abs(icrf.longitude - j2000.longitude) < 1.5e-7
    ecl = eph.position("mars", t, frame="mean-ecliptic-j2000")
    date = eph.position("mars", t, frame="mean-ecliptic-of-date")
    # 24 years of precession in longitude, about 50.3 arcseconds a year.
    assert (date.longitude - ecl.longitude) * 206264.8 / 24.0 == pytest.approx(50.3, abs=0.2)
