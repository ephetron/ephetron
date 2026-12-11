"""Fetch the JPL Horizons fixture for positions seen from other centres:
fixtures/horizons/positions/centers.json.

ICRF state vectors (au, au/day) at TDB instants, geometric (VEC_CORR='NONE')
and corrected for light-time and stellar aberration (VEC_CORR='LT+S'),
seen from:

- the Sun's centre (CENTER='500@10'): the Moon, the planets and the Earth;
- the solar-system barycentre (CENTER='500@0'): the same and the Sun;
- two places on the Earth (CENTER='coord@399', geodetic, WGS 84): the Sun,
  the Moon, Mars and Jupiter, at the dates of the position fixtures that
  Horizons covers with Earth-orientation data (1980-2025). Horizons orients
  the Earth with the IERS EOP, including polar motion.

Horizons applies no gravitational deflection to vectors. Bodies as in
fetch_horizons_positions.py (system barycentres for Mars to Pluto). Horizons
uses DE441.

Usage (from the repository root):

    python tools/fetch_horizons_centers.py
"""

from __future__ import annotations

import datetime as dt
import json
from typing import Any

from fetch_horizons_positions import API, BODIES, EPOCHS, OUT, _get, _rows

HELIO_BODIES = {**{k: v for k, v in BODIES.items() if k != "sun"}, "earth": "399"}
BARY_BODIES = {**BODIES, "earth": "399"}
TOPO_BODIES = {k: BODIES[k] for k in ("sun", "moon", "mars", "jupiter")}
# 1980-01-01, J2000.0, 2010-06-15 06:00, 2024-01-01, 2025-11-21 18:00.
TOPO_EPOCHS = ["2444239.5", "2451545.0", "2455362.75", "2460310.5", "2461001.25"]
# Name: (east longitude deg, geodetic latitude deg, height km).
SITES = {
    "greenwich": (-0.0015, 51.4779, 0.046),
    "sydney": (151.2093, -33.8688, 0.058),
}
CORRECTIONS = ("NONE", "LT+S")


def query(command: str, center: str, corr: str, epochs: list[str]) -> dict[str, str]:
    return {
        "format": "text",
        "COMMAND": f"'{command}'",
        "OBJ_DATA": "'NO'",
        "MAKE_EPHEM": "'YES'",
        "CENTER": f"'{center}'",
        "TLIST_TYPE": "'JD'",
        "TLIST": " ".join(f"'{t}'" for t in epochs),
        "CSV_FORMAT": "'YES'",
        "EPHEM_TYPE": "'VECTORS'",
        "TIME_TYPE": "'TDB'",
        "VEC_CORR": f"'{corr}'",
        "REF_PLANE": "'FRAME'",
        "REF_SYSTEM": "'ICRF'",
        "OUT_UNITS": "'AU-D'",
        "VEC_TABLE": "'2'",
        "VEC_LABELS": "'NO'",
    }


def rows(q: dict[str, str]) -> list[dict[str, Any]]:
    return [
        {
            "jd_tdb": float(r[0]),
            "position_au": [float(x) for x in r[2:5]],
            "velocity_au_per_day": [float(x) for x in r[5:8]],
        }
        for r in _rows(_get(q))
    ]


def fetch_center(center: str, bodies: dict[str, str], extra: dict[str, str]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for corr in CORRECTIONS:
        out[corr] = {}
        for name, command in bodies.items():
            out[corr][name] = rows({**query(command, center, corr, EPOCHS), **extra})
    return out


def main() -> None:
    sites: dict[str, Any] = {}
    for site, (lon, lat, h) in SITES.items():
        extra = {"COORD_TYPE": "'GEODETIC'", "SITE_COORD": f"'{lon},{lat},{h}'"}
        bodies = {
            name: rows({**query(command, "coord@399", "LT+S", TOPO_EPOCHS), **extra})
            for name, command in TOPO_BODIES.items()
        }
        sites[site] = {
            "east_longitude_deg": lon,
            "latitude_deg": lat,
            "height_km": h,
            "bodies": bodies,
        }
    data = {
        "source": "JPL Horizons API (public; https://ssd.jpl.nasa.gov/horizons/)",
        "api": API,
        "query": query("<COMMAND>", "<CENTER>", "<VEC_CORR>", ["<TLIST>"]),
        "retrieved_utc": dt.datetime.now(dt.UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "notes": [
            "ICRF state vectors, au and au/day, from the centre to the body. NONE: "
            "geometric; LT+S: light-time and relativistic stellar aberration with the "
            "centre's barycentric velocity (no gravitational deflection). DE441.",
            "topocentric: CENTER='coord@399', COORD_TYPE='GEODETIC', SITE_COORD="
            "'lon,lat,h_km'; LT+S only.",
        ],
        "heliocentric": fetch_center("500@10", HELIO_BODIES, {}),
        "barycentric": fetch_center("500@0", BARY_BODIES, {}),
        "topocentric": sites,
    }
    path = OUT / "centers.json"
    path.write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n")
    print("wrote", path)


if __name__ == "__main__":
    main()
