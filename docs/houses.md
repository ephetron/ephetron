# Houses

`Ephemeris.houses(t, latitude=..., longitude=..., system=...)` gives the
twelve house cusps and the angles for a time and place. Latitude is
geographic (geodetic), longitude east-positive, both radians.

```pycon
>>> import math
>>> import numpy as np
>>> import ephetron
>>> eph = ephetron.Ephemeris()
>>> ts = eph.time_scales
>>> t = ts.utc(2025, 6, 21, 12)
>>> lat, lon = math.radians(51.4779), math.radians(-0.0015)
>>> h = eph.houses(t, latitude=lat, longitude=lon, system="placidus")
>>> np.degrees(h.cusps).round(2)
array([179.96, 203.84, 233.9 , 269.94, 305.99, 336.06, 359.96,  23.84,
        53.9 ,  89.94, 125.99, 156.06])
>>> round(math.degrees(h.ascendant), 4), round(math.degrees(h.midheaven), 4)
(179.9557, 89.9424)
>>> round(math.degrees(h.vertex), 4), round(math.degrees(h.armc), 4)
(359.8955, 89.9372)
```

`cusps[0]` is the cusp of house 1. The angles are the **Ascendant**
(rising on the eastern horizon), the **Midheaven** (on the upper
meridian), the **Vertex** (on the prime vertical in the west) and the
**ARMC** (the local apparent sidereal time as an angle). ARMC comes from
apparent sidereal time and the obliquity is the true obliquity, so the
cusps are longitudes in the ecliptic and true equinox of date, the same
frame as `Ephemeris.position`.

## Systems

| `system` | |
|----------|---|
| `"placidus"` | Trisection of the diurnal and nocturnal semi-arcs. |
| `"koch"` | Ascendants at sidereal times dividing the MC degree's semi-arc. |
| `"porphyry"` | Each quadrant of the ecliptic between the angles divided in three. |
| `"regiomontanus"` | Great circles through the north and south points dividing the equator. |
| `"campanus"` | Great circles dividing the prime vertical. |
| `"equal"` | 30° steps from the Ascendant (the Midheaven is separate). |
| `"whole-sign"` | The sign containing the Ascendant is house 1. |

```pycon
>>> for system in ("koch", "porphyry", "regiomontanus", "campanus", "equal", "whole-sign"):
...     c = eph.houses(t, latitude=lat, longitude=lon, system=system).cusps
...     print(f"{system:14}", " ".join(f"{x:6.2f}" for x in np.degrees(c[:4])))
koch           179.96 208.78 237.60 269.94
porphyry       179.96 209.95 239.95 269.94
regiomontanus  179.96 202.12 230.66 269.94
campanus       179.96 213.14 242.94 269.94
equal          179.96 209.96 239.96 269.96
whole-sign     150.00 180.00 210.00 240.00
```

## Polar latitudes

Placidus and Koch are undefined where a point they need never rises or
never sets: beyond about ±66° latitude, depending on the time. There they
raise `HouseError` instead of returning a value. The other systems work at
any latitude short of the poles.

```pycon
>>> tromso = math.radians(69.65), math.radians(18.96)
>>> eph.houses(t, latitude=tromso[0], longitude=tromso[1], system="placidus")
Traceback (most recent call last):
  ...
ephetron.HouseError: placidus houses are undefined at latitude 69.6500° at this time: an ecliptic point they need is circumpolar
>>> polar = eph.houses(t, latitude=tromso[0], longitude=tromso[1], system="porphyry")
>>> round(math.degrees(polar.ascendant), 4)
189.4764
```

The Ascendant is always the point on the eastern horizon and the Vertex
always the one in the west, also beyond the polar circles, where the
classical formulas can return the opposite point.

## Many charts at once

Times and places broadcast; `cusps` gains a last axis of 12:

```pycon
>>> places = np.radians([10.0, 30.0, 50.0])
>>> many = eph.houses(t, latitude=places, longitude=0.0, system="campanus")
>>> many.cusps.shape, many.ascendant.shape
((3, 12), (3,))
```

## Sidereal cusps

Subtract the true-equinox ayanamsa from the cusps (here those of the
Placidus chart above):

```pycon
>>> ay = eph.ayanamsa("lahiri", t).true_equinox
>>> sidereal = np.mod(h.cusps - ay, 2 * math.pi)
>>> round(math.degrees(sidereal[0]), 4)
155.7423
```

## From sidereal time

`ephetron.houses.houses(armc, latitude, obliquity, system=...)` takes the
ARMC and the obliquity directly, without an ephemeris:

```pycon
>>> from ephetron.houses import houses
>>> h = houses(math.radians(90.0), math.radians(45.0), math.radians(23.44), system="regiomontanus")
>>> round(math.degrees(h.midheaven), 4), round(math.degrees(h.ascendant), 4)
(90.0, 180.0)
```

Next: [Rising and setting](rise-set.md).
