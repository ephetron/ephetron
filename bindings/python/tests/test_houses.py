"""House systems, checked against classical formulations of each definition.

The library finds cusps as intersections of great circles with the
ecliptic (vectors), iterates Placidus on hour angles, and builds Koch from
shifted Ascendants. These tests use the textbook spherical-trigonometry
forms instead: the Ascendant formula for a "pole height" (Regiomontanus,
Campanus), the semi-arc ratios (Placidus), and the Ascendant at shifted
sidereal times (Koch).
"""

from __future__ import annotations

from pathlib import Path
from typing import cast

import erfa
import numpy as np
import pytest
from ephetron import Ephemeris, Time
from ephetron.houses import HouseError, HouseSystemName, houses

EPS = np.radians(23.4392911)
TOL = 1e-12
SYSTEMS: list[HouseSystemName] = [
    "placidus",
    "koch",
    "porphyry",
    "regiomontanus",
    "campanus",
    "equal",
    "whole-sign",
]
# (ARMC, latitude) pairs, degrees, up to ±60°.
CASES = [
    (armc, lat)
    for armc in (0.0, 47.3, 133.9, 201.0, 289.6, 359.0)
    for lat in (-60.0, -33.9, 0.0, 12.5, 40.7, 51.5, 60.0)
]


def wrap(x: float) -> float:
    return float((x + np.pi) % (2 * np.pi) - np.pi)


def asc(armc: float, lat: float) -> float:
    """The classical Ascendant formula."""
    return float(
        np.arctan2(np.cos(armc), -(np.sin(armc) * np.cos(EPS) + np.tan(lat) * np.sin(EPS)))
    )


def pole_cusp(armc: float, lat: float, h: float) -> float:
    """The cusp of a house circle through the north and south points that
    meets the equator at `h` east of the meridian: the Ascendant of a
    fictitious horizon with pole height atan(tan(lat) sin h)."""
    pole = np.arctan(np.tan(lat) * np.sin(h))
    return asc(armc + h - np.pi / 2, float(pole))


def check(cusp: float, expected: float, label: object) -> None:
    assert abs(wrap(cusp - expected)) <= TOL, (label, np.degrees(cusp), np.degrees(expected))


@pytest.mark.parametrize(("armc_deg", "lat_deg"), CASES)
def test_regiomontanus(armc_deg: float, lat_deg: float) -> None:
    armc, lat = np.radians(armc_deg), np.radians(lat_deg)
    h = houses(armc, lat, EPS, system="regiomontanus")
    for house, offset in ((11, 30), (12, 60), (2, 120), (3, 150)):
        check(h.cusps[house - 1], pole_cusp(armc, lat, np.radians(offset)), house)


@pytest.mark.parametrize(("armc_deg", "lat_deg"), CASES)
def test_campanus(armc_deg: float, lat_deg: float) -> None:
    """A Campanus circle through the prime-vertical point at c from the
    zenith meets the equator at tan h = cos(lat) tan c."""
    armc, lat = np.radians(armc_deg), np.radians(lat_deg)
    h = houses(armc, lat, EPS, system="campanus")
    for house, c_deg in ((11, 30), (12, 60), (2, 120), (3, 150)):
        c = np.radians(c_deg)
        ha = np.arctan2(np.cos(lat) * np.sin(c), np.cos(c))
        check(h.cusps[house - 1], pole_cusp(armc, lat, float(ha)), house)


@pytest.mark.parametrize(("armc_deg", "lat_deg"), CASES)
def test_placidus_semi_arc_ratios(armc_deg: float, lat_deg: float) -> None:
    armc, lat = np.radians(armc_deg), np.radians(lat_deg)
    h = houses(armc, lat, EPS, system="placidus")
    for house, upper, fraction in (
        (11, True, 1 / 3),
        (12, True, 2 / 3),
        (2, False, 2 / 3),
        (3, False, 1 / 3),
    ):
        lon = h.cusps[house - 1]
        dec = np.arcsin(np.sin(EPS) * np.sin(lon))
        ra = np.arctan2(np.sin(lon) * np.cos(EPS), np.cos(lon))
        hour_angle = wrap(armc - ra)
        dsa = np.arccos(-np.tan(lat) * np.tan(dec))
        expected = -fraction * dsa if upper else -np.pi + fraction * (np.pi - dsa)
        assert abs(wrap(hour_angle - expected)) <= 1e-11, (house, hour_angle, expected)


@pytest.mark.parametrize(("armc_deg", "lat_deg"), CASES)
def test_koch_shifted_ascendants(armc_deg: float, lat_deg: float) -> None:
    armc, lat = np.radians(armc_deg), np.radians(lat_deg)
    h = houses(armc, lat, EPS, system="koch")
    dec_mc = np.arcsin(np.sin(EPS) * np.sin(h.midheaven))
    d = np.arccos(-np.tan(lat) * np.tan(dec_mc))
    for house, shift in ((11, -2 * d / 3), (12, -d / 3), (2, d / 3), (3, 2 * d / 3)):
        check(h.cusps[house - 1], asc(armc + shift, lat), house)


@pytest.mark.parametrize(("armc_deg", "lat_deg"), CASES)
def test_angles_porphyry_equal_whole_sign(armc_deg: float, lat_deg: float) -> None:
    armc, lat = np.radians(armc_deg), np.radians(lat_deg)
    mc = np.arctan2(np.sin(armc), np.cos(armc) * np.cos(EPS))
    a = asc(armc, lat)
    for system in SYSTEMS:
        h = houses(armc, lat, EPS, system=system)
        check(h.ascendant, a, "asc")
        check(h.midheaven, mc, "mc")
        # The Vertex is on the prime vertical (perpendicular to the north
        # point of the horizon), west of the meridian. (The classical form
        # Asc(ARMC + 180°, 90° - φ) uses a fictitious latitude beyond the
        # polar circle for |φ| < 23.4°, where it can give the opposite point.)
        lv = h.vertex
        v = np.array([np.cos(lv), np.sin(lv) * np.cos(EPS), np.sin(lv) * np.sin(EPS)])
        north = np.array([-np.sin(lat) * np.cos(armc), -np.sin(lat) * np.sin(armc), np.cos(lat)])
        east = np.array([-np.sin(armc), np.cos(armc), 0.0])
        # (At ARMC 0 on the equator both crossings are on the meridian.)
        assert abs(v @ north) <= TOL and v @ east <= TOL
        for k in range(6):
            check(h.cusps[k + 6], h.cusps[k] + np.pi, ("opposite", system, k))
        if system in ("placidus", "koch", "porphyry", "regiomontanus", "campanus"):
            check(h.cusps[0], a, system)
            check(h.cusps[9], mc, system)
    p = houses(armc, lat, EPS, system="porphyry").cusps
    q1, q2 = (a - mc) % (2 * np.pi) / 3, (mc + np.pi - a) % (2 * np.pi) / 3
    for house, value in ((11, mc + q1), (12, mc + 2 * q1), (2, a + q2), (3, a + 2 * q2)):
        check(p[house - 1], value, house)
    e = houses(armc, lat, EPS, system="equal").cusps
    w = houses(armc, lat, EPS, system="whole-sign").cusps
    for k in range(12):
        check(e[k], a + k * np.pi / 6, k)
        check(w[k], np.floor((a % (2 * np.pi)) / (np.pi / 6)) * np.pi / 6 + k * np.pi / 6, k)


@pytest.mark.parametrize("system", SYSTEMS)
def test_southern_hemisphere_symmetry(system: HouseSystemName) -> None:
    """Latitude -φ at ARMC + 180° is the chart for φ turned by 180°."""
    for armc_deg, lat_deg in CASES:
        armc, lat = np.radians(armc_deg), np.radians(lat_deg)
        n = houses(armc, lat, EPS, system=system)
        s = houses(armc + np.pi, -lat, EPS, system=system)
        for k in range(12):
            check(s.cusps[k], n.cusps[k] + np.pi, (system, armc_deg, lat_deg, k))


def test_polar_latitudes() -> None:
    lat = np.radians(70.0)
    for system in ("placidus", "koch"):
        with pytest.raises(HouseError, match="undefined"):
            houses(1.0, lat, EPS, system=system)
    for system in ("porphyry", "regiomontanus", "campanus", "equal", "whole-sign"):
        houses(1.0, lat, EPS, system=system)  # type: ignore[call-overload]
    with pytest.raises(ValueError, match="latitude"):
        houses(1.0, np.pi / 2, EPS, system="equal")
    # Below 90° - ε every ecliptic point rises and sets; at 67° Placidus is
    # defined for some sidereal times and not others.
    for armc in np.radians(np.arange(0, 360, 15)):
        houses(float(armc), np.radians(66.0), EPS, system="placidus")
    ok = 0
    for armc in np.radians(np.arange(0, 360, 15)):
        try:
            houses(float(armc), np.radians(67.0), EPS, system="placidus")
            ok += 1
        except HouseError:
            pass
    assert 0 < ok < 24


def test_array_inputs_broadcast() -> None:
    armc = np.radians([[10.0], [200.0]])
    lat = np.radians([0.0, 30.0, 50.0])
    h = houses(armc, lat, EPS, system="placidus")
    assert h.cusps.shape == (2, 3, 12)
    assert h.ascendant.shape == (2, 3)
    one = houses(float(armc[1, 0]), float(lat[2]), EPS, system="placidus")
    np.testing.assert_array_equal(h.cusps[1, 2], one.cusps)


def test_ephemeris_houses_use_apparent_sidereal_time(de440s: Path) -> None:
    eph = Ephemeris(de440s)
    t = Time(2460310.5, 0.3, scale="utc")
    lat, lon = np.radians(51.4779), np.radians(-0.0015)
    h = eph.houses(t, latitude=lat, longitude=lon, system="placidus")
    tt = eph.time_scales.convert(t, "tt")
    _, deps = erfa.nut06a(tt.jd1, tt.jd2)
    eps = erfa.obl06(tt.jd1, tt.jd2) + deps
    armc = eph.time_scales.gast(t) + lon
    ref = houses(armc, lat, eps, system="placidus")
    np.testing.assert_allclose(h.cusps, ref.cusps, rtol=0, atol=1e-14)
    assert abs(wrap(h.armc - armc)) <= 1e-15
    with pytest.raises(HouseError):
        eph.houses(t, latitude=np.radians(80.0), longitude=lon, system="koch")


FIXTURE = Path(__file__).resolve().parents[3] / "fixtures" / "regression" / "houses.csv"


def test_regression_fixture() -> None:
    """The shared house regression fixture (tools/build_house_fixtures.py),
    also read by the Rust and JavaScript tests."""
    lines = [x for x in FIXTURE.read_text().splitlines() if not x.startswith("#")]
    header, rows = lines[0].split(","), [x.split(",") for x in lines[1:]]
    assert len(header) == 20 and len(rows) == 672
    for f in rows:
        system, status = cast(HouseSystemName, f[0]), f[4]
        armc, lat, eps = (float(x) for x in f[1:4])
        if status == "polar":
            with pytest.raises(HouseError):
                houses(armc, lat, eps, system=system)
            continue
        assert status == "ok"
        h = houses(armc, lat, eps, system=system)
        ours = [*h.cusps, h.ascendant, h.midheaven, h.vertex]
        for a, b in zip(ours, f[5:], strict=True):
            assert abs(wrap(a - float(b))) <= TOL, f
