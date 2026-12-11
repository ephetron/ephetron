"""Write the house regression fixture, fixtures/regression/houses.csv.

The cusps and angles of every house system on a grid of sidereal times
and latitudes, at the J2000 mean obliquity, as computed by this library.
The values are not an outside reference: the house formulas are checked
against the classical spherical-trigonometry forms in
bindings/python/tests/test_houses.py. The fixture pins the results, so that
the Rust, Python and JavaScript tests see any change to them.

All angles are radians, written with the shortest representation that
reads back to the same double. Rows where Placidus or Koch is undefined
(a point they need is circumpolar) have the status `polar` and no values.

Regenerate only for an intended change of the house results (and list it
in CHANGELOG.md):

    cd bindings/python && uv run python ../../tools/build_house_fixtures.py
"""

from __future__ import annotations

import math
from pathlib import Path

from ephetron.houses import HouseError, HouseSystemName, houses

OUT = Path(__file__).resolve().parent.parent / "fixtures" / "regression" / "houses.csv"

SYSTEMS: list[HouseSystemName] = [
    "placidus",
    "koch",
    "porphyry",
    "regiomontanus",
    "campanus",
    "equal",
    "whole-sign",
]
# Degrees: the four cardinal sidereal times and eight others.
ARMC = [0.0, 13.7, 47.3, 90.0, 133.9, 166.0, 180.0, 201.0, 238.4, 270.0, 289.6, 331.2]
# Degrees: both hemispheres, the equator, up to the polar circle and beyond.
LATITUDE = [-75.0, -60.0, -35.0, 0.0, 12.5, 51.5, 66.0, 70.0]
OBLIQUITY = 23.4392911  # J2000 mean obliquity, degrees

HEADER = (
    ["system", "armc", "latitude", "obliquity", "status"]
    + [f"cusp{k}" for k in range(1, 13)]
    + ["ascendant", "midheaven", "vertex"]
)


def main() -> None:
    eps = math.radians(OBLIQUITY)
    lines = [
        "# House regression fixture; written by tools/build_house_fixtures.py,",
        "# which explains it. Angles in radians.",
        ",".join(HEADER),
    ]
    for system in SYSTEMS:
        for armc_deg in ARMC:
            for lat_deg in LATITUDE:
                armc, lat = math.radians(armc_deg), math.radians(lat_deg)
                inputs = [system, repr(armc), repr(lat), repr(eps)]
                try:
                    h = houses(armc, lat, eps, system=system)
                except HouseError:
                    lines.append(",".join([*inputs, "polar"] + [""] * 15))
                    continue
                values = [*h.cusps, h.ascendant, h.midheaven, h.vertex]
                lines.append(",".join([*inputs, "ok"] + [repr(float(v)) for v in values]))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(lines) + "\n")
    print(f"{OUT}: {len(lines) - 3} rows")


if __name__ == "__main__":
    main()
