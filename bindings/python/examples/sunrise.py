"""Sunrise, sunset and day length for every day of a month.

Usage:
    python sunrise.py [--year 2025] [--month 6] [--lat 51.4779] [--lon -0.0015]

Times are UTC. Latitude is north-positive and longitude east-positive, in
degrees.
"""

from __future__ import annotations

import argparse
import calendar
import math

import ephetron

DESCRIPTION = "Sunrise, sunset and day length for every day of a month."


def main() -> None:
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    parser.add_argument("--year", type=int, default=2025)
    parser.add_argument("--month", type=int, default=6)
    parser.add_argument("--lat", type=float, default=51.4779, help="degrees north")
    parser.add_argument("--lon", type=float, default=-0.0015, help="degrees east")
    args = parser.parse_args()

    eph = ephetron.Ephemeris()
    ts = eph.time_scales
    lat, lon = math.radians(args.lat), math.radians(args.lon)

    def clock(t: ephetron.Time[float] | None) -> str:
        if t is None:
            return "  --:--"
        c = ts.utc_to_calendar(t)
        return f"  {c.hour:02d}:{c.minute:02d}"

    print(f"Sun at {args.lat:.4f}°, {args.lon:.4f}° (UTC)")
    print("date          rise   noon    set   day")
    for day in range(1, calendar.monthrange(args.year, args.month)[1] + 1):
        start = ts.utc(args.year, args.month, day)
        e = eph.rise_transit_set("sun", start, latitude=lat, longitude=lon)
        if e.rise is not None and e.set is not None:
            hours = ((e.set.jd1 - e.rise.jd1) + (e.set.jd2 - e.rise.jd2)) * 24
            length = f"{int(hours):2d}h{round(hours % 1 * 60):02d}"
            if e.set.jd < e.rise.jd:  # sets before it rises within this UTC day
                length = "    "
        else:
            length = "24h " if e.always_above else " 0h "
        print(
            f"{args.year}-{args.month:02d}-{day:02d}"
            f"{clock(e.rise)}{clock(e.transit)}{clock(e.set)}  {length}"
        )


if __name__ == "__main__":
    main()
