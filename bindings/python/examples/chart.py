"""A chart: tropical and sidereal positions, lunar nodes and house cusps.

Usage:
    python chart.py [--date 1990-07-15T14:30] [--utc-offset 5.5]
                    [--lat 28.61] [--lon 77.21] [--ayanamsa lahiri]
                    [--houses placidus]

The date is local civil time at a fixed offset from UTC, in hours (look up
the offset in force at the time and place). Latitude is north-positive and
longitude east-positive, in degrees.
"""

from __future__ import annotations

import argparse
import math
from datetime import UTC, datetime, timedelta, timezone
from typing import get_args

import ephetron
from ephetron.ephemeris import AyanamsaName, BodyName
from ephetron.houses import HouseSystemName

SIGNS = ("Ari", "Tau", "Gem", "Can", "Leo", "Vir", "Lib", "Sco", "Sag", "Cap", "Aqu", "Pis")

DESCRIPTION = "A chart: tropical and sidereal positions, lunar nodes and house cusps."


def zodiac(longitude: float) -> str:
    """A longitude in radians as degrees and minutes within a sign."""
    minutes = round(math.degrees(longitude) * 60) % (360 * 60)
    sign, rest = divmod(minutes, 30 * 60)
    return f"{rest // 60:2d}°{rest % 60:02d}' {SIGNS[sign]}"


def main() -> None:
    parser = argparse.ArgumentParser(description=DESCRIPTION)
    parser.add_argument("--date", default="1990-07-15T14:30", help="local date and time")
    parser.add_argument("--utc-offset", type=float, default=5.5, help="hours east of UTC")
    parser.add_argument("--lat", type=float, default=28.61, help="degrees north")
    parser.add_argument("--lon", type=float, default=77.21, help="degrees east")
    parser.add_argument("--ayanamsa", default="lahiri", choices=get_args(AyanamsaName))
    parser.add_argument("--houses", default="placidus", choices=get_args(HouseSystemName))
    args = parser.parse_args()

    zone = timezone(timedelta(hours=args.utc_offset))
    u = datetime.fromisoformat(args.date).replace(tzinfo=zone).astimezone(UTC)

    eph = ephetron.Ephemeris()
    ts = eph.time_scales
    if u.year >= 1960:
        t = ts.utc(u.year, u.month, u.day, u.hour, u.minute, u.second)
    else:
        # There is no UTC before 1960; civil time then was UT.
        t = ephetron.Time.from_calendar(
            u.year, u.month, u.day, u.hour, u.minute, u.second, scale="ut1"
        )
    lat, lon = math.radians(args.lat), math.radians(args.lon)
    ayanamsa = eph.ayanamsa(args.ayanamsa, t).true_equinox

    print(f"{u:%Y-%m-%d %H:%M} UTC, {args.lat:.2f}°, {args.lon:.2f}°")
    print(f"Ayanamsa ({args.ayanamsa}): {math.degrees(ayanamsa):.6f}°\n")
    print(f"{'':10} {'tropical':>12} {'sidereal':>12}  speed °/day")
    for body in get_args(BodyName):
        p = eph.position(body, t)
        sidereal = p.longitude - ayanamsa
        retro = "R" if p.longitude_speed < 0 else " "
        print(
            f"{body:10} {zodiac(p.longitude):>12} {zodiac(sidereal):>12}"
            f"  {math.degrees(p.longitude_speed):+8.4f} {retro}"
        )
    node = eph.lunar_point("true-node", t)
    print(f"{'true node':10} {zodiac(node.longitude):>12} {zodiac(node.longitude - ayanamsa):>12}")

    try:
        h = eph.houses(t, latitude=lat, longitude=lon, system=args.houses)
    except ephetron.HouseError as e:
        print(f"\n{e}")
        return
    print(f"\nHouses ({args.houses}): tropical, sidereal")
    print(f"{'Asc':10} {zodiac(h.ascendant):>12} {zodiac(h.ascendant - ayanamsa):>12}")
    print(f"{'MC':10} {zodiac(h.midheaven):>12} {zodiac(h.midheaven - ayanamsa):>12}")
    for i, cusp in enumerate(h.cusps, start=1):
        print(f"{i:<10} {zodiac(cusp):>12} {zodiac(cusp - ayanamsa):>12}")


if __name__ == "__main__":
    main()
