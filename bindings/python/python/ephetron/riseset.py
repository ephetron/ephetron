"""Topocentric horizontal coordinates, rising, setting and transits, and
refraction.

See :meth:`ephetron.Ephemeris.horizontal`,
:meth:`ephetron.Ephemeris.rise_transit_set` and
:meth:`ephetron.Ephemeris.equation_of_time`.

Observers are given by geodetic latitude, east longitude (radians) and
height above the WGS 84 ellipsoid (metres). Polar motion is neglected (at
most about 0.3″ in the zenith).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Generic, Literal, TypeAlias, TypeVar, overload

import numpy.typing as npt

from ephetron import _core
from ephetron._array import FloatArray, flatten, shaped
from ephetron.time import Time

__all__ = [
    "STANDARD_REFRACTION",
    "Horizontal",
    "LimbName",
    "Refraction",
    "RiseTransitSet",
    "refraction",
]

LimbName: TypeAlias = Literal["center", "upper", "lower"]

F = TypeVar("F", float, FloatArray)


@dataclass(frozen=True)
class Refraction:
    """Bennett (1982) refraction for air pressure (hPa) and temperature
    (°C) at the observer."""

    pressure_hpa: float = 1010.0
    temperature_c: float = 10.0


STANDARD_REFRACTION = Refraction()
"""Bennett refraction at 1010 hPa and 10 °C: about 34.5' at the horizon."""


@dataclass(frozen=True)
class Horizontal(Generic[F]):
    """Topocentric horizontal coordinates (no refraction)."""

    azimuth: F
    """From north through east, radians in [0, 2π)."""
    altitude: F
    """Above the plane perpendicular to the geodetic zenith, radians."""
    distance: F
    """From the observer, au."""


@dataclass(frozen=True)
class RiseTransitSet:
    """The events of one day; times are in the time scale of the start, or
    ``None`` if the event does not happen in the day."""

    rise: Time[float] | None
    transit: Time[float] | None
    """Upper meridian transit."""
    set: Time[float] | None
    lower_transit: Time[float] | None
    always_above: bool
    """The point stayed above the horizon all day (circumpolar)."""
    always_below: bool
    """The point stayed below the horizon all day."""


@overload
def refraction(apparent_altitude: float, model: Refraction = ...) -> float: ...
@overload
def refraction(apparent_altitude: npt.ArrayLike, model: Refraction = ...) -> FloatArray: ...
def refraction(apparent_altitude: npt.ArrayLike, model: Refraction = STANDARD_REFRACTION) -> Any:
    """Bennett refraction, apparent minus true altitude (radians), at an
    apparent altitude (radians, at least -2°)."""
    shape, (h,) = flatten(apparent_altitude)
    return shaped(_core.refraction(h, model.pressure_hpa, model.temperature_c), shape)
