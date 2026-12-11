"""Topocentric coordinates, rising, setting and transits, and the equation
of time.

Horizons' own rise/set search is only as accurate as its search step, so
the fixture (fixtures/horizons/riseset/, tools/fetch_horizons_riseset.py)
holds Horizons' airless topocentric azimuth and elevation at the event
times we find. Its residual from the event definition, divided by the rate
of change, is the timing error.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from ephetron import Ephemeris, Time
from ephetron.riseset import STANDARD_REFRACTION, Refraction, refraction

FIXTURE = Path(__file__).resolve().parents[3] / "fixtures" / "horizons" / "riseset" / "events.json"
AS = np.radians(1 / 3600)
AU_KM = 149597870.7
RADII_KM = {"sun": 695700.0, "moon": 1737.4, "venus": 6051.8}
# Horizons includes polar motion (up to ~0.3″ in the zenith) and we do not;
# the azimuth difference (times cos altitude) is larger by up to 1/cos(lat).
ALTITUDE_TOL_AS = 0.5
AZIMUTH_TOL_AS = 1.0
# The target is 1 s; the polar-motion difference alone allows ~0.1 s.
TIMING_TOL_S = 0.2


def load() -> dict[str, Any]:
    data: dict[str, Any] = json.loads(FIXTURE.read_text(encoding="utf-8"))
    return data


@pytest.fixture(scope="module")
def eph(de440s: Path) -> Ephemeris:
    return Ephemeris(de440s)


def site(case: dict[str, Any]) -> tuple[float, float]:
    return float(np.radians(case["latitude_deg"])), float(np.radians(case["longitude_deg"]))


def test_topocentric_coordinates_match_horizons(eph: Ephemeris) -> None:
    for case in load()["cases"]:
        lat, lon = site(case)
        for row in case["rows"]:
            t = Time(row["jd_utc"], scale="utc")
            h = eph.horizontal(case["body"], t, latitude=lat, longitude=lon)
            dalt = (np.degrees(h.altitude) - row["elevation_deg"]) * 3600
            daz = ((np.degrees(h.azimuth) - row["azimuth_deg"] + 180) % 360 - 180) * 3600
            assert abs(dalt) <= ALTITUDE_TOL_AS, (case["site"], case["body"], row["kind"], dalt)
            assert abs(daz * np.cos(h.altitude)) <= AZIMUTH_TOL_AS, (case["site"], row["kind"])


def test_event_times_against_horizons(eph: Ephemeris) -> None:
    """At our rise and set times Horizons' elevation of the centre is the
    one the definition requires (upper limb at apparent altitude 0 with
    standard refraction); at our transits its azimuth is 0° or 180°."""
    goal0 = -refraction(0.0)
    checked = 0
    for case in load()["cases"]:
        lat, lon = site(case)
        for row in case["rows"]:
            kind = row["kind"]
            if kind.startswith("sample"):
                continue
            t = Time(row["jd_utc"], scale="utc")
            t1 = Time(row["jd_utc"] + 1 / 86400, scale="utc")
            h = eph.horizontal(case["body"], t, latitude=lat, longitude=lon)
            h1 = eph.horizontal(case["body"], t1, latitude=lat, longitude=lon)
            if kind in ("rise", "set"):
                sd = np.arcsin(RADII_KM[case["body"]] / (h.distance * AU_KM))
                residual = np.radians(row["elevation_deg"]) - (goal0 - sd)
                dt = residual / (h1.altitude - h.altitude)
            else:
                az = row["azimuth_deg"]
                residual = min((az + 180) % 360 - 180, az % 360 - 180, key=abs)
                rate = (np.degrees(h1.azimuth - h.azimuth) + 180) % 360 - 180
                dt = residual / rate
            assert abs(dt) <= TIMING_TOL_S, (case["site"], case["date"], case["body"], kind, dt)
            checked += 1
    assert checked > 100


def test_fixture_events_are_reproduced(eph: Ephemeris) -> None:
    ts = eph.time_scales
    for case in load()["cases"]:
        lat, lon = site(case)
        y, m, d = (int(x) for x in case["date"].split("-"))
        r = eph.rise_transit_set(case["body"], ts.utc(y, m, d), latitude=lat, longitude=lon)
        for row in case["rows"]:
            if row["kind"].startswith("sample"):
                continue
            t = getattr(r, row["kind"])
            assert t is not None
            assert abs((t.jd1 - row["jd_utc"]) + t.jd2) * 86400 <= 1e-3


def test_event_definition_is_met(eph: Ephemeris) -> None:
    """Our own altitude at our rise time meets the definition, for each limb
    and refraction choice."""
    ts = eph.time_scales
    lat, lon = np.radians(40.0), np.radians(-74.0)
    for limb, sign in (("upper", 1), ("center", 0), ("lower", -1)):
        for model in (STANDARD_REFRACTION, Refraction(980.0, 25.0), None):
            r = eph.rise_transit_set(
                "moon",
                ts.utc(2024, 9, 1),
                latitude=lat,
                longitude=lon,
                limb=limb,  # type: ignore[arg-type]
                refraction=model,
                horizon=np.radians(-0.5),
            )
            for t in (r.rise, r.set):
                assert t is not None
                h = eph.horizontal("moon", t, latitude=lat, longitude=lon)
                sd = np.arcsin(RADII_KM["moon"] / (h.distance * AU_KM))
                ref = 0.0 if model is None else refraction(np.radians(-0.5), model)
                goal = np.radians(-0.5) - ref - sign * sd
                assert abs(h.altitude - goal) <= 0.01 * AS, (limb, model)


def test_polar_day_and_night(eph: Ephemeris) -> None:
    ts = eph.time_scales
    lat = np.radians(78.2)
    summer = eph.rise_transit_set("sun", ts.utc(2024, 6, 21), latitude=lat, longitude=0.27)
    assert summer.rise is None and summer.set is None
    assert summer.always_above and not summer.always_below
    assert summer.transit is not None and summer.lower_transit is not None
    winter = eph.rise_transit_set("sun", ts.utc(2024, 12, 21), latitude=lat, longitude=0.27)
    assert winter.always_below and not winter.always_above


def test_equation_of_time_meeus(eph: Ephemeris) -> None:
    """Meeus, *Astronomical Algorithms* (2nd ed.), example 28.a: 1992
    October 13.0 TD, E = +13m 42.6s (VSOP87 with the FK5 mean equinox;
    the difference in models is well below 0.5 s)."""
    e = eph.equation_of_time(Time(2448908.5, scale="tt"))
    seconds = e * 43200 / np.pi
    assert abs(seconds - (13 * 60 + 42.6)) <= 0.5


def test_equation_of_time_matches_solar_transit(eph: Ephemeris) -> None:
    """At Greenwich the Sun transits at 12h UT1 minus the equation of time
    (topocentric parallax shifts the transit by milliseconds)."""
    ts = eph.time_scales
    for y, m, d in ((2024, 2, 11), (2024, 5, 14), (2024, 11, 3)):
        r = eph.rise_transit_set("sun", ts.utc(y, m, d), latitude=0.8985, longitude=0.0)
        assert r.transit is not None
        ut1 = ts.convert(r.transit, "ut1")
        e = eph.equation_of_time(r.transit) * 43200 / np.pi
        assert abs((ut1.jd2 - 0.5) * 86400 + e) <= 0.05


def test_refraction_formula() -> None:
    h = np.radians([0.0, 5.0, 30.0])
    hd = np.degrees(h)
    bennett = np.radians(1 / np.tan(np.radians(hd + 7.31 / (hd + 4.4))) / 60)
    np.testing.assert_allclose(refraction(h), bennett, rtol=1e-12)
    scaled = refraction(0.0, Refraction(pressure_hpa=505.0, temperature_c=10.0))
    assert scaled == pytest.approx(refraction(0.0) / 2)
    with pytest.raises(ValueError, match="-2"):
        refraction(np.radians(-3.0))


def test_horizontal_broadcasts(eph: Ephemeris) -> None:
    t = Time(np.array([2460310.5, 2460310.75]), scale="utc")
    h = eph.horizontal("sun", t, latitude=np.radians([[10.0], [50.0]]), longitude=0.0)
    assert h.altitude.shape == (2, 2)
