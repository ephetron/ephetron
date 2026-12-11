"""Fetch the JPL Horizons position fixtures in fixtures/horizons/positions/.

Two fixture files, each recording the exact query parameters, the Horizons
API URL, the retrieval time and the rows:

- ``vectors_lt_s.json``: geocentric ICRF state vectors (au, au/day) corrected
  for light-time and stellar aberration (VEC_CORR='LT+S'), at TDB instants.
  Horizons applies no gravitational deflection to vectors, so these check
  light-time and aberration without any frame convention.
- ``observer.json``: geocentric observer quantities at TT instants:
  astrometric ICRF RA/Dec (1), airless apparent RA/Dec (2), range and range
  rate (20) and the ecliptic-of-date longitude and latitude (31). Horizons
  refers quantities 2 and 31 to its EOP-corrected IAU 1976/1980 equator,
  equinox and ecliptic, whose equinox it states is offset -53 mas from the
  IAU 2006/2000A frame of date.

Bodies: the Sun, the Moon, Mercury, Venus, and the system barycentres of
Mars to Pluto (NAIF 4-9), as in the DE kernels. Horizons uses DE441.

Usage (from the repository root):

    python tools/fetch_horizons_positions.py

Uses only the standard library (and ``truststore``, if installed, for the
operating system's certificate store).
"""

from __future__ import annotations

import datetime as dt
import json
import ssl
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

API = "https://ssd.jpl.nasa.gov/api/horizons.api"
OUT = Path(__file__).resolve().parent.parent / "fixtures" / "horizons" / "positions"

BODIES = {
    "sun": "10",
    "moon": "301",
    "mercury": "199",
    "venus": "299",
    "mars": "4",
    "jupiter": "5",
    "saturn": "6",
    "uranus": "7",
    "neptune": "8",
    "pluto": "9",
}

# Julian dates: 1900-01-01, 1950-01-01, 1980-01-01, J2000.0, 2010-06-15
# 06:00, 2024-01-01, 2025-11-21 18:00, 2050-01-01, 2100-01-01.
EPOCHS = [
    "2415020.5",
    "2433282.5",
    "2444239.5",
    "2451545.0",
    "2455362.75",
    "2460310.5",
    "2461001.25",
    "2469807.5",
    "2488069.5",
]


def _context() -> ssl.SSLContext | None:
    try:
        import truststore
    except ImportError:
        return None
    return truststore.SSLContext(ssl.PROTOCOL_TLS_CLIENT)


def _get(query: dict[str, str]) -> str:
    url = API + "?" + urllib.parse.urlencode(query)
    with urllib.request.urlopen(url, timeout=120, context=_context()) as r:
        text: str = r.read().decode("utf-8")
    return text


def _rows(text: str) -> list[list[str]]:
    body = text[text.index("$$SOE") + 5 : text.index("$$EOE")]
    return [[f.strip() for f in ln.split(",")] for ln in body.splitlines() if ln.strip()]


def _common(command: str) -> dict[str, str]:
    return {
        "format": "text",
        "COMMAND": f"'{command}'",
        "OBJ_DATA": "'NO'",
        "MAKE_EPHEM": "'YES'",
        "CENTER": "'500@399'",
        "TLIST_TYPE": "'JD'",
        "TLIST": " ".join(f"'{t}'" for t in EPOCHS),
        "CSV_FORMAT": "'YES'",
    }


def vectors_query(command: str) -> dict[str, str]:
    return {
        **_common(command),
        "EPHEM_TYPE": "'VECTORS'",
        "TIME_TYPE": "'TDB'",
        "VEC_CORR": "'LT+S'",
        "REF_PLANE": "'FRAME'",
        "REF_SYSTEM": "'ICRF'",
        "OUT_UNITS": "'AU-D'",
        "VEC_TABLE": "'2'",
        "VEC_LABELS": "'NO'",
    }


def observer_query(command: str) -> dict[str, str]:
    return {
        **_common(command),
        "EPHEM_TYPE": "'OBSERVER'",
        "TIME_TYPE": "'TT'",
        "QUANTITIES": "'1,2,20,31'",
        "ANG_FORMAT": "'DEG'",
        "EXTRA_PREC": "'YES'",
    }


def fetch_vectors() -> dict[str, Any]:
    bodies: dict[str, Any] = {}
    for name, command in BODIES.items():
        query = vectors_query(command)
        rows = _rows(_get(query))
        bodies[name] = {
            "command": command,
            "rows": [
                {
                    "jd_tdb": float(r[0]),
                    "position_au": [float(x) for x in r[2:5]],
                    "velocity_au_per_day": [float(x) for x in r[5:8]],
                }
                for r in rows
            ],
        }
    return {
        "source": "JPL Horizons API (public; https://ssd.jpl.nasa.gov/horizons/)",
        "api": API,
        "query": {k: v for k, v in vectors_query("<COMMAND>").items()},
        "retrieved_utc": dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "notes": [
            "Geocentric ICRF state vectors, au and au/day, corrected for light-time and "
            "relativistic stellar aberration (no gravitational deflection). Planetary "
            "ephemeris DE441.",
        ],
        "bodies": bodies,
    }


def fetch_observer() -> dict[str, Any]:
    bodies: dict[str, Any] = {}
    for name, command in BODIES.items():
        query = observer_query(command)
        rows = _rows(_get(query))
        bodies[name] = {
            "command": command,
            "rows": [
                {
                    "jd_tt": float(jd),
                    "date_tt": r[0],
                    "ra_icrf_deg": float(r[3]),
                    "dec_icrf_deg": float(r[4]),
                    "ra_apparent_deg": float(r[5]),
                    "dec_apparent_deg": float(r[6]),
                    "delta_au": float(r[7]),
                    "deldot_km_s": float(r[8]),
                    "ecliptic_lon_deg": float(r[9]),
                    "ecliptic_lat_deg": float(r[10]),
                }
                for jd, r in zip(EPOCHS, rows, strict=True)
            ],
        }
    return {
        "source": "JPL Horizons API (public; https://ssd.jpl.nasa.gov/horizons/)",
        "api": API,
        "query": {k: v for k, v in observer_query("<COMMAND>").items()},
        "retrieved_utc": dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "notes": [
            "ra/dec_icrf: astrometric (light-time only), ICRF.",
            "ra/dec_apparent: airless apparent, true equator and EOP-corrected IAU 1976/1980 "
            "equinox of date; Horizons states this equinox is offset -53 mas from the IAU "
            "2006/2000A frame of date.",
            "ecliptic_lon/lat: apparent, IAU 1976/1980 ecliptic and equinox of date.",
            "delta: light-time distance (au); deldot: range rate (km/s).",
            "Planetary ephemeris DE441.",
        ],
        "bodies": bodies,
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for name, data in (
        ("vectors_lt_s.json", fetch_vectors()),
        ("observer.json", fetch_observer()),
    ):
        (OUT / name).write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n")
        print("wrote", OUT / name)


if __name__ == "__main__":
    main()
