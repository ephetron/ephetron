"""Fetch the JPL Horizons rise/set fixture in fixtures/horizons/riseset/.

Horizons' own rise/transit/set search is only accurate to its search step
(minutes), so the fixture instead records Horizons' airless topocentric
azimuth and elevation (quantity 4, APPARENT='AIRLESS') at the event times
Ephetron finds, plus a few other instants. The tests then check (1) our
topocentric altitude and azimuth against Horizons and (2) that Horizons'
own elevation (or azimuth, for transits) at our event times is the one the
event definition requires, converted to a timing error.

Needs the ephetron package (built from this repository) and DE440s:

    cd bindings/python && uv run python ../../tools/fetch_horizons_riseset.py
"""

from __future__ import annotations

import datetime as dt
import json
import ssl
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
from ephetron import Ephemeris

API = "https://ssd.jpl.nasa.gov/api/horizons.api"
OUT = Path(__file__).resolve().parent.parent / "fixtures" / "horizons" / "riseset"

# name: (east longitude, latitude), degrees; height 0 on the ellipsoid.
SITES = {
    "greenwich": (-0.0015, 51.4779),
    "sydney": (151.2093, -33.8688),
    "quito": (-78.4678, -0.1807),
    "lat60": (10.75, 60.0),
}
DAYS = [(2024, 3, 20), (2024, 6, 21), (2025, 12, 21)]
BODIES = {"sun": "10", "moon": "301", "venus": "299"}
EXTRA_FRACTIONS = [0.13, 0.47, 0.81]


def _context() -> ssl.SSLContext | None:
    try:
        import truststore
    except ImportError:
        return None
    return truststore.SSLContext(ssl.PROTOCOL_TLS_CLIENT)


def query(command: str, site: tuple[float, float], jds: list[float]) -> dict[str, str]:
    return {
        "format": "text",
        "COMMAND": f"'{command}'",
        "OBJ_DATA": "'NO'",
        "MAKE_EPHEM": "'YES'",
        "EPHEM_TYPE": "'OBSERVER'",
        "CENTER": "'coord@399'",
        "COORD_TYPE": "'GEODETIC'",
        "SITE_COORD": f"'{site[0]},{site[1]},0'",
        "TLIST_TYPE": "'JD'",
        "TIME_TYPE": "'UT'",
        "TLIST": " ".join(f"'{jd:.10f}'" for jd in jds),
        "QUANTITIES": "'4'",
        "APPARENT": "'AIRLESS'",
        "ANG_FORMAT": "'DEG'",
        "EXTRA_PREC": "'YES'",
        "CSV_FORMAT": "'YES'",
    }


def fetch(q: dict[str, str]) -> list[list[str]]:
    url = API + "?" + urllib.parse.urlencode(q)
    with urllib.request.urlopen(url, timeout=120, context=_context()) as r:
        text: str = r.read().decode("utf-8")
    body = text[text.index("$$SOE") + 5 : text.index("$$EOE")]
    return [[f.strip() for f in ln.split(",")] for ln in body.splitlines() if ln.strip()]


def main() -> None:
    eph = Ephemeris()
    ts = eph.time_scales
    cases: list[dict[str, Any]] = []
    for site_name, (lon, lat) in SITES.items():
        for y, m, d in DAYS:
            start = ts.utc(y, m, d)
            for body, command in BODIES.items():
                r = eph.rise_transit_set(
                    body,  # type: ignore[arg-type]
                    start,
                    latitude=float(np.radians(lat)),
                    longitude=float(np.radians(lon)),
                )
                events = {
                    k: getattr(r, k)
                    for k in ("rise", "transit", "set", "lower_transit")
                    if getattr(r, k) is not None
                }
                points = [(k, float(t.jd1 + t.jd2)) for k, t in events.items()]
                points += [(f"sample{i}", start.jd1 + f) for i, f in enumerate(EXTRA_FRACTIONS)]
                # Horizons returns a time list sorted by time.
                points.sort(key=lambda p: p[1])
                q = query(command, (lon, lat), [jd for _, jd in points])
                rows = fetch(q)
                cases.append(
                    {
                        "site": site_name,
                        "longitude_deg": lon,
                        "latitude_deg": lat,
                        "body": body,
                        "date": f"{y:04d}-{m:02d}-{d:02d}",
                        "rows": [
                            {
                                "kind": kind,
                                "jd_utc": float(f"{jd:.10f}"),
                                "date_utc": row[0],
                                "azimuth_deg": float(row[3]),
                                "elevation_deg": float(row[4]),
                            }
                            for (kind, jd), row in zip(points, rows, strict=True)
                        ],
                    }
                )
                print(site_name, y, m, d, body, len(rows))
    data = {
        "source": "JPL Horizons API (public; https://ssd.jpl.nasa.gov/horizons/)",
        "api": API,
        "query": query("<COMMAND>", (0.0, 0.0), [0.0]) | {"TLIST": "<event times>"},
        "retrieved_utc": dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "notes": [
            "Airless apparent topocentric azimuth (from north through east) and elevation "
            "of the target centre, degrees, at UTC instants; geodetic sites at height 0.",
            "kind: the Ephetron event (upper limb, Bennett refraction at 1010 hPa and 10 C, "
            "apparent horizon 0) whose time the row is at, or a sample instant.",
            "Horizons includes polar motion; Ephetron neglects it.",
        ],
        "cases": cases,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "events.json").write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n")
    print("wrote", OUT / "events.json")


if __name__ == "__main__":
    main()
