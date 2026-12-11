"""Positions checked against the committed JPL Horizons fixtures
(fixtures/horizons/positions/, fetched by tools/fetch_horizons_positions.py).

Horizons uses DE441 and these tests DE440s. The two agree for the planets to
far better than 0.01 mas over 1900-2100; for the Moon they differ by up to
6 mas (at 2100), growing away from the present.

Horizons refers its apparent RA/Dec and ecliptic coordinates of date to the
EOP-corrected IAU 1976/1980 equator and equinox (and the IAU 1976 ecliptic),
not to the IAU 2006/2000A frame of date used here. Its documentation states
that its equinox is offset -53 mas from the IAU 2006/2000A one. Those
quantities are therefore checked only where the conventions can be compared:
the declination, and the right ascension less that offset, during the years
covered by EOP data.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from ephetron import Corrections, Ephemeris, Time

FIXTURES = Path(__file__).resolve().parents[3] / "fixtures" / "horizons" / "positions"
MAS = np.degrees(1.0) * 3.6e6  # milliarcseconds per radian
AU_KM = 149597870.7

# DE441 - DE440 differences seen from the Earth, 1900-2100.
PLANET_TOL_MAS = 0.01
MOON_TOL_MAS = 6.0
DISTANCE_TOL_KM = 1e-3
# Range rates, km/s: Horizons prints 7 decimals; the DE441 - DE440 lunar
# difference reaches a few mm/s.
RANGE_RATE_TOL = 1e-6
MOON_RANGE_RATE_TOL = 1e-5
C_KM_S = 299792.458
# Horizons' stated offset of its equinox of date from the IAU 2006/2000A
# one, and the spread seen around it 1980-2025 (EOP corrections vary).
HORIZONS_EQUINOX_OFFSET_MAS = 53.0
EQUINOX_SPREAD_MAS = 4.0
APPARENT_DEC_TOL_MAS = 1.5
# Horizons has EOP data from 1962-01-20; later than the last fixture date
# its EOP are predictions, which are fine for the frame.
EOP_START_JD, EOP_END_JD = 2437684.5, 2461100.5


def load(name: str) -> dict[str, Any]:
    data: dict[str, Any] = json.loads((FIXTURES / name).read_text(encoding="utf-8"))
    return data


def unit_vector(lon: float, lat: float) -> np.ndarray[Any, np.dtype[np.float64]]:
    return np.array([np.cos(lon) * np.cos(lat), np.sin(lon) * np.cos(lat), np.sin(lat)])


def tol_rate(body: str) -> float:
    return MOON_RANGE_RATE_TOL if body == "moon" else RANGE_RATE_TOL


def tolerance(body: str) -> float:
    return MOON_TOL_MAS if body == "moon" else PLANET_TOL_MAS


@pytest.fixture(scope="module")
def eph(de440s: Path) -> Ephemeris:
    return Ephemeris(de440s)


def test_light_time_and_aberration_vectors(eph: Ephemeris) -> None:
    """ICRF vectors with light-time and aberration (Horizons LT+S): checks
    those two corrections and the kernel reading, free of frame
    conventions."""
    lt_s = Corrections(light_time=True, deflection=False, aberration=True)
    for body, data in load("vectors_lt_s.json")["bodies"].items():
        for row in data["rows"]:
            p = eph.position(body, Time(row["jd_tdb"], scale="tdb"), frame="icrf", corrections=lt_s)
            ours = unit_vector(p.longitude, p.latitude)
            theirs = np.asarray(row["position_au"])
            angle = np.linalg.norm(np.cross(ours, theirs / np.linalg.norm(theirs))) * MAS
            assert angle <= tolerance(body), (body, row["jd_tdb"], angle)
            dist = abs(p.distance - np.linalg.norm(theirs)) * AU_KM
            assert dist <= DISTANCE_TOL_KM, (body, row["jd_tdb"], dist)


def test_astrometric_icrf(eph: Ephemeris) -> None:
    for body, data in load("observer.json")["bodies"].items():
        for row in data["rows"]:
            t = Time(row["jd_tt"], scale="tt")
            p = eph.position(body, t, frame="icrf", corrections="astrometric")
            ra = np.degrees(p.longitude)
            dra = ((ra - row["ra_icrf_deg"] + 180) % 360 - 180) * 3.6e6 * np.cos(p.latitude)
            ddec = (np.degrees(p.latitude) - row["dec_icrf_deg"]) * 3.6e6
            assert max(abs(dra), abs(ddec)) <= tolerance(body), (body, row["date_tt"], dra, ddec)


def test_apparent_distance_and_range_rate(eph: Ephemeris) -> None:
    """Horizons' range rate is the relative velocity along the line of sight,
    with the body's velocity taken at the light-time corrected instant:
    p̂·(v_body(t - τ) - v_earth(t)). Our distance_speed is the derivative of
    the light-time distance, which differs from that by p̂·v_body · dτ/dt
    (up to 4 m/s for Mercury); both are checked. The second check allows
    1e-6 km/s: DE Chebyshev records meet with jumps of up to about a
    centimetre, and several fixture dates fall on record boundaries, where
    a ±1 minute difference sees the jump."""
    ts = eph.time_scales
    for body, data in load("observer.json")["bodies"].items():
        naif = int(data["command"])
        for row in data["rows"]:
            t = Time(row["jd_tt"], scale="tt")
            p = eph.position(body, t, frame="icrf", corrections="astrometric")
            assert abs(p.distance - row["delta_au"]) * AU_KM <= DISTANCE_TOL_KM
            tdb = ts.convert(t, "tdb")
            et = ((tdb.jd1 - 2451545.0) + tdb.jd2) * 86400
            tau = p.distance * AU_KM / C_KM_S
            target = np.concatenate(eph.barycentric_state(naif, et - tau))
            earth = np.concatenate(eph.barycentric_state(399, et))
            u = (target[:3] - earth[:3]) / np.linalg.norm(target[:3] - earth[:3])
            relative = float(u @ (target[3:] - earth[3:]))
            assert abs(relative - row["deldot_km_s"]) <= tol_rate(body), (body, row["date_tt"])
            rate = p.distance_speed * AU_KM / 86400
            derivative = relative - float(u @ target[3:]) * rate / C_KM_S
            assert abs(rate - derivative) <= 1e-6, (body, row["date_tt"])


def test_apparent_of_date_where_conventions_compare(eph: Ephemeris) -> None:
    rows = 0
    for body, data in load("observer.json")["bodies"].items():
        for row in data["rows"]:
            if not EOP_START_JD <= row["jd_tt"] <= EOP_END_JD:
                continue
            rows += 1
            p = eph.position(body, Time(row["jd_tt"], scale="tt"), frame="true-equator-of-date")
            dra = ((np.degrees(p.longitude) - row["ra_apparent_deg"] + 180) % 360 - 180) * 3.6e6
            ddec = (np.degrees(p.latitude) - row["dec_apparent_deg"]) * 3.6e6
            assert abs(ddec) <= APPARENT_DEC_TOL_MAS, (body, row["date_tt"], ddec)
            assert abs(dra - HORIZONS_EQUINOX_OFFSET_MAS) <= EQUINOX_SPREAD_MAS, (
                body,
                row["date_tt"],
                dra,
            )
    assert rows >= 40


def test_fixtures_record_their_query() -> None:
    for name in ("vectors_lt_s.json", "observer.json"):
        data = load(name)
        assert data["api"].startswith("https://ssd.jpl.nasa.gov/")
        assert {"TLIST", "CENTER", "TIME_TYPE", "EPHEM_TYPE"} <= data["query"].keys()
        n = len(data["query"]["TLIST"].split())
        assert len(data["bodies"]) == 10
        assert all(len(b["rows"]) == n for b in data["bodies"].values())
