"""Checks against the committed JPL Horizons fixtures (fixtures/horizons/).

The fixtures record their query parameters; tools/fetch_horizons_fixtures.py
re-fetches them. Horizons is an independent implementation with its own
conventions, so these are coarse cross-checks; the precise checks are the
pyerfa comparisons in the other test files.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from ephetron.time import Time, TimeScales, tdb_minus_tt

FIXTURES = Path(__file__).resolve().parents[3] / "fixtures" / "horizons"
SECONDS_OF_TIME_PER_RADIAN = 12 * 3600 / np.pi
EARTH_EQUATORIAL_RADIUS_KM = 6378.137  # site on the equator, height 0

# Bound on our UT1 - UTC interpolation error from the 5-day samples of the
# USNO series (tools/build_delta_t.py); in seconds of time it is the same
# bound on GAST.
UT1_SAMPLING_BOUND_S = 0.85e-3
# Horizons prints LAST to 0.0001 s and TDB - UT to 1e-6 s.
LAST_ROUNDING_S = 0.5e-4
TDB_ROUNDING_S = 0.5e-6
# Horizons' LAST at an equatorial site is behind our IAU 2006/2000A GAST
# by a constant 3.31 ms of time (about 50 mas) at every epoch from 1980 to
# 2025 and at both longitudes, measured from these fixtures (2026-12).
# Horizons measures sidereal time from its EOP-corrected IAU 1976/1980
# equinox, which its documentation states is offset -53 mas from the IAU
# 2006/2000A equinox; the apparent right ascensions in
# fixtures/horizons/positions/ show the same offset (50-53 mas). Before
# 1962 Horizons has no EOP corrections and its IAU 1976/1980 frame drifts
# from IAU 2006/2000A (32 ms at 1800), so those rows are not tested.
HORIZONS_LAST_OFFSET_S = 3.31e-3
# Horizons drops periodic TDB - TT terms below 1e-6 s. The sum of the
# absolute amplitudes of all such Fairhead & Bretagnon terms for |t| <= 0.26
# Julian centuries (1974-2026) is 9.9e-6 s (from the coefficient table).
TDB_TRUNCATION_BOUND_S = 9.9e-6
# Horizons does not keep TDB - TT (at most 1.7e-3 s) before 1962.
TDB_MINUS_TT_MAX_S = 1.7e-3


def load(name: str) -> dict[str, Any]:
    data: dict[str, Any] = json.loads((FIXTURES / name).read_text(encoding="utf-8"))
    return data


def site_longitude(data: dict[str, Any]) -> float:
    return float(np.radians(float(data["query"]["SITE_COORD"].strip("'").split(",")[0])))


@pytest.mark.parametrize(
    "name", ["time_equator_lon0_modern.json", "time_equator_lon90_modern.json"]
)
def test_apparent_sidereal_time(name: str) -> None:
    data = load(name)
    ts = TimeScales()
    elong = site_longitude(data)
    for row in data["rows"]:
        t = Time(row["jd_ut"], scale="utc")
        last = (ts.gast(t) + elong) % (2 * np.pi) * SECONDS_OF_TIME_PER_RADIAN
        diff = (last - row["last_seconds_of_time"] + 43200) % 86400 - 43200
        assert abs(diff - HORIZONS_LAST_OFFSET_S) <= UT1_SAMPLING_BOUND_S + LAST_ROUNDING_S, (
            row["date_ut"],
            diff,
        )


@pytest.mark.parametrize(
    "name", ["time_equator_lon0_modern.json", "time_equator_lon90_modern.json"]
)
def test_tdb_minus_utc(name: str) -> None:
    """TDB - UTC at the site: TT - UTC from the leap-second table plus the
    topocentric TDB - TT series. Errors in leap seconds (1 s) or TT - TAI
    would show at once."""
    data = load(name)
    ts = TimeScales()
    elong = site_longitude(data)
    for row in data["rows"]:
        t = Time(row["jd_ut"], scale="utc")
        tt = ts.convert(t, "tt")
        ut1 = ts.convert(t, "ut1")
        tt_minus_utc = ((tt.jd1 - t.jd1) + (tt.jd2 - t.jd2)) * 86400
        ours = tt_minus_utc + tdb_minus_tt(
            tt.jd1, tt.jd2, ut=ut1.jd2, elong=elong, u=EARTH_EQUATORIAL_RADIUS_KM, v=0.0
        )
        tol = TDB_TRUNCATION_BOUND_S + TDB_ROUNDING_S
        assert abs(ours - row["tdb_minus_ut_s"]) <= tol, (row["date_ut"], ours)


def test_historical_delta_t() -> None:
    """Before 1962 Horizons gives TDB - UT1, i.e. its own ΔT. Historical ΔT
    reconstructions differ; where ours is reconstructed (before 1955),
    Horizons must lie within the spread of the two published reconstructions
    shipped here (the built-in Morrison et al. 2021 spline and Espenak &
    Meeus 2006) around ours. From 1955 ours is measured (USNO); Horizons
    still uses a reconstruction there, 0.078 s below the measured value at
    1960.0."""
    data = load("time_equator_lon0_historical.json")
    ours = TimeScales()
    other = TimeScales(delta_t="espenak-meeus-2006")
    for row in data["rows"]:
        t = Time(row["jd_ut"], scale="ut1")
        d = ours.delta_t(t)
        dt = d.seconds
        if d.regime == "observed":
            assert row["date_ut"].startswith("1960")
            assert abs(dt - row["tdb_minus_ut_s"] - 0.078) <= 0.002, (row["date_ut"], dt)
            continue
        spread = abs(dt - other.delta_t(t).seconds)
        tol = spread + TDB_MINUS_TT_MAX_S + TDB_ROUNDING_S
        assert abs(dt - row["tdb_minus_ut_s"]) <= tol, (row["date_ut"], dt)


def test_fixtures_record_their_query() -> None:
    for path in sorted(FIXTURES.glob("*.json")):
        data = load(path.name)
        assert data["api"].startswith("https://ssd.jpl.nasa.gov/")
        assert {"QUANTITIES", "TLIST", "SITE_COORD", "TIME_TYPE"} <= data["query"].keys()
        assert data["retrieved_utc"]
        assert len(data["rows"]) == len(data["query"]["TLIST"].split())
