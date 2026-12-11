"""A daily ephemeris: the planets' apparent longitudes at 0h UTC for a month.

Usage:
    python ephemeris_table.py [--year 2025] [--month 3] [--ayanamsa lahiri]

Without --ayanamsa the longitudes are tropical (true equinox of date). An R
marks retrograde motion. All days are computed in one call per body.
"""

from __future__ import annotations

import argparse
import calendar
from typing import get_args

import ephetron
import numpy as np
from ephetron.ephemeris import AyanamsaName, BodyName

DESCRIPTION = "A daily ephemeris: the planets' apparent longitudes at 0h UTC for a month."


def main() -> None:
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    parser.add_argument("--year", type=int, default=2025)
    parser.add_argument("--month", type=int, default=3)
    parser.add_argument("--ayanamsa", choices=get_args(AyanamsaName))
    args = parser.parse_args()

    eph = ephetron.Ephemeris()
    days = np.arange(1, calendar.monthrange(args.year, args.month)[1] + 1)
    t = eph.time_scales.utc(args.year, args.month, days)

    bodies = get_args(BodyName)
    columns = []
    for body in bodies:
        if args.ayanamsa:
            p = eph.sidereal_position(body, t, ayanamsa=args.ayanamsa)
        else:
            p = eph.position(body, t)
        columns.append((np.degrees(p.longitude), p.longitude_speed < 0))

    print(("sidereal (" + args.ayanamsa + ")") if args.ayanamsa else "tropical")
    print("day " + "".join(f"{b[:7]:>9}" for b in bodies))
    for i, day in enumerate(days):
        cells = "".join(f"{lon[i]:8.3f}{'R' if retro[i] else ' '}" for lon, retro in columns)
        print(f"{day:3d} {cells}")


if __name__ == "__main__":
    main()
