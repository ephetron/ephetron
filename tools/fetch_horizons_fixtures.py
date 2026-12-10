"""Fetch the JPL Horizons time-scale fixtures in fixtures/horizons/.

Each fixture records the exact query parameters, the Horizons API URL, the
retrieval time, the EOP file Horizons reported, and the rows: the local
apparent sidereal time (quantity 7) and TDB - UT (quantity 30) at a list of
UT instants, for a user-defined site on the equator (latitude 0, where polar
motion does not change local sidereal time to first order).

Usage (from the repository root):

    python tools/fetch_horizons_fixtures.py

Uses only the standard library.
"""

from __future__ import annotations

import datetime as dt
import json
import re
import urllib.parse
import urllib.request
from pathlib import Path

API = "https://ssd.jpl.nasa.gov/api/horizons.api"
OUT = Path(__file__).resolve().parent.parent / "fixtures" / "horizons"

# Julian dates (UT): 0h near 1 January of 1980, 1990, 2000, 2010, 2020, 2024,
# and 2025-11-21 06:00; then 1800, 1850, 1900, 1920, 1940, 1950, 1960.
MODERN = [
    "2444239.5",
    "2447892.5",
    "2451544.5",
    "2455197.5",
    "2458849.5",
    "2460310.5",
    "2461000.75",
]
HISTORICAL = [
    "2378496.5",
    "2396758.5",
    "2415020.5",
    "2422325.5",
    "2429630.5",
    "2433282.5",
    "2436934.5",
]

FIXTURES = {
    "time_equator_lon0_modern.json": ("0,0,0", MODERN),
    "time_equator_lon90_modern.json": ("90,0,0", MODERN),
    "time_equator_lon0_historical.json": ("0,0,0", HISTORICAL),
}


def params(site: str, tlist: list[str]) -> dict[str, str]:
    return {
        "format": "text",
        "COMMAND": "'10'",
        "OBJ_DATA": "'NO'",
        "MAKE_EPHEM": "'YES'",
        "EPHEM_TYPE": "'OBSERVER'",
        "CENTER": "'coord@399'",
        "COORD_TYPE": "'GEODETIC'",
        "SITE_COORD": f"'{site}'",
        "TLIST_TYPE": "'JD'",
        "TIME_TYPE": "'UT'",
        "TLIST": " ".join(f"'{t}'" for t in tlist),
        "QUANTITIES": "'7,30'",
        "EXTRA_PREC": "'YES'",
        "CSV_FORMAT": "'YES'",
    }


def fetch(site: str, tlist: list[str]) -> dict[str, object]:
    query = params(site, tlist)
    url = API + "?" + urllib.parse.urlencode(query)
    with urllib.request.urlopen(url, timeout=120) as r:
        text = r.read().decode("utf-8")
    body = text[text.index("$$SOE") + 5 : text.index("$$EOE")]
    eop = re.search(r"^EOP file\s*:\s*(\S+)", text, re.M)
    site_line = re.search(r"^Center geodetic\s*:\s*(.+?)\s{2,}", text, re.M)
    rows = []
    for jd, line in zip(tlist, (ln for ln in body.splitlines() if ln.strip()), strict=True):
        fields = [f.strip() for f in line.split(",")]
        hh, mm, ss = fields[3].split()
        rows.append(
            {
                "jd_ut": float(jd),
                "date_ut": fields[0],
                "last_hms": fields[3],
                "last_seconds_of_time": int(hh) * 3600 + int(mm) * 60 + float(ss),
                "tdb_minus_ut_s": float(fields[4]),
            }
        )
    return {
        "source": "JPL Horizons API (public; https://ssd.jpl.nasa.gov/horizons/)",
        "api": API,
        "query": query,
        "retrieved_utc": dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "eop_file": eop.group(1) if eop else None,
        "site_geodetic": site_line.group(1) if site_line else None,
        "notes": [
            "Times are UT: UTC from 1962, UT1 before.",
            "last: local apparent sidereal time, HH MM SS.ffff of time.",
            "tdb_minus_ut: TDB - UTC from 1962, TDB - UT1 before (Horizons does not "
            "keep TDB - TT before 1962). Horizons drops periodic TDB terms below 1e-6 s.",
        ],
        "rows": rows,
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for name, (site, tlist) in FIXTURES.items():
        data = fetch(site, tlist)
        (OUT / name).write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n")
        print("wrote", OUT / name)


if __name__ == "__main__":
    main()
