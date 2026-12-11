"""Heliocentric, barycentric and topocentric positions checked against the
committed JPL Horizons fixture (fixtures/horizons/positions/centers.json,
fetched by tools/fetch_horizons_centers.py).

Horizons uses DE441 and these tests DE440s; seen from the Sun or the
barycentre the two agree for the planets to far better than 0.01 mas, and
for the Moon to 0.01 mas. Horizons orients the Earth with the IERS EOP,
including polar motion, which Ephetron leaves out: the site then differs
by up to about 15 m, which moves the topocentric Moon by up to about 6 mas.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, cast

import numpy as np
import pytest
from ephetron import Corrections, Ephemeris, Time
from ephetron.ephemeris import CenterName, CorrectionsName

FIXTURES = Path(__file__).resolve().parents[3] / "fixtures" / "horizons" / "positions"
FIXTURE = FIXTURES / "centers.json"
MAS = np.degrees(1.0) * 3.6e6
AU_KM = 149597870.7
LT_S = Corrections(light_time=True, deflection=False, aberration=True)
CORRECTIONS: dict[str, CorrectionsName | Corrections] = {"NONE": "geometric", "LT+S": LT_S}

# Angle (mas) and distance (km) tolerances.
PLANET_TOL = (0.01, 1e-3)
MOON_TOL = (0.02, 0.02)
TOPO_TOL = (0.02, 0.015)
TOPO_MOON_TOL = (6.0, 0.015)


@pytest.fixture(scope="module")
def eph(de440s: Path) -> Ephemeris:
    return Ephemeris(de440s)


@pytest.fixture(scope="module")
def data() -> dict[str, Any]:
    d: dict[str, Any] = json.loads(FIXTURE.read_text(encoding="utf-8"))
    return d


def errors(lon: float, lat: float, distance: float, row: dict[str, Any]) -> tuple[float, float]:
    """Angle (mas) and distance (km) between a position and a Horizons row."""
    ours = np.array([math.cos(lon) * math.cos(lat), math.sin(lon) * math.cos(lat), math.sin(lat)])
    ref = np.array(row["position_au"])
    r = float(np.linalg.norm(ref))
    angle = float(np.linalg.norm(np.cross(ours, ref / r))) * MAS
    return angle, abs(distance - r) * AU_KM


@pytest.mark.parametrize("center", ["heliocentric", "barycentric"])
@pytest.mark.parametrize("corr", ["NONE", "LT+S"])
def test_heliocentric_and_barycentric(
    eph: Ephemeris, data: dict[str, Any], center: str, corr: str
) -> None:
    for body, rows in data[center][corr].items():
        tol = MOON_TOL if body == "moon" else PLANET_TOL
        for row in rows:
            t = Time(row["jd_tdb"], scale="tdb")
            p = eph.position(
                cast(Any, body),
                t,
                frame="icrf",
                corrections=CORRECTIONS[corr],
                center=cast(CenterName, center),
            )
            angle, dist = errors(p.longitude, p.latitude, p.distance, row)
            assert angle < tol[0], (body, row["jd_tdb"], angle)
            assert dist < tol[1], (body, row["jd_tdb"], dist)


def test_topocentric(eph: Ephemeris, data: dict[str, Any]) -> None:
    for site in data["topocentric"].values():
        lat = math.radians(site["latitude_deg"])
        lon = math.radians(site["east_longitude_deg"])
        h = site["height_km"] * 1000.0
        for body, rows in site["bodies"].items():
            tol = TOPO_MOON_TOL if body == "moon" else TOPO_TOL
            jd = np.array([r["jd_tdb"] for r in rows])
            p = eph.position(
                cast(Any, body),
                Time(jd, scale="tdb"),
                frame="icrf",
                corrections=LT_S,
                center="topocentric",
                latitude=lat,
                longitude=lon,
                height=h,
            )
            for i, row in enumerate(rows):
                angle, dist = errors(p.longitude[i], p.latitude[i], p.distance[i], row)
                assert angle < tol[0], (body, row["jd_tdb"], angle)
                assert dist < tol[1], (body, row["jd_tdb"], dist)


def test_heliocentric_speeds_match_horizons_velocity(eph: Ephemeris, data: dict[str, Any]) -> None:
    """The range rate of a geometric heliocentric position is the radial
    component of the Horizons velocity."""
    for body, rows in data["heliocentric"]["NONE"].items():
        for row in rows:
            p = eph.position(
                cast(Any, body),
                Time(row["jd_tdb"], scale="tdb"),
                frame="icrf",
                corrections="geometric",
                center="heliocentric",
            )
            r = np.array(row["position_au"])
            v = np.array(row["velocity_au_per_day"])
            rdot = float(r @ v) / float(np.linalg.norm(r))
            assert abs(p.distance_speed - rdot) < 1e-9, (body, row["jd_tdb"])
