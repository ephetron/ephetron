"""House cusps, Ascendant, Midheaven and Vertex.

Angles are radians; longitudes are ecliptic longitudes of date in [0, 2π).
:meth:`ephetron.Ephemeris.houses` computes houses for a time and place
(ARMC from the local apparent sidereal time, true obliquity); the
:func:`houses` function takes ARMC, latitude and obliquity directly.

Placidus and Koch are undefined where a point they need never rises or
never sets (beyond about ±66° latitude, depending on the time); they raise
:class:`HouseError` there instead of returning a value.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Generic, Literal, TypeAlias, TypeVar, overload

import numpy as np
import numpy.typing as npt

from ephetron import _core
from ephetron._array import FloatArray, flatten
from ephetron._core import HouseError

__all__ = ["HouseError", "HouseSystemName", "Houses", "houses"]

HouseSystemName: TypeAlias = Literal[
    "placidus", "koch", "porphyry", "regiomontanus", "campanus", "equal", "whole-sign"
]

F = TypeVar("F", float, FloatArray)


@dataclass(frozen=True)
class Houses(Generic[F]):
    """House cusps and angles, radians: scalars (``cusps`` a 12-element
    array), or arrays of the broadcast shape (``cusps`` with a last axis of
    12)."""

    cusps: FloatArray
    """Cusps of houses 1 to 12 (index 0 is house 1)."""
    ascendant: F
    midheaven: F
    armc: F
    """Sidereal time of the meridian."""
    vertex: F


def _result(shape: tuple[int, ...], out: list[FloatArray]) -> Houses[Any]:
    cusps = np.stack(out[:12], axis=-1).reshape(*shape, 12)
    rest = [float(x[0]) if shape == () else x.reshape(shape) for x in out[12:]]
    return Houses(cusps, *rest)


@overload
def houses(
    armc: float, latitude: float, obliquity: float, *, system: HouseSystemName
) -> Houses[float]: ...
@overload
def houses(
    armc: npt.ArrayLike,
    latitude: npt.ArrayLike,
    obliquity: npt.ArrayLike,
    *,
    system: HouseSystemName,
) -> Houses[FloatArray]: ...
def houses(
    armc: npt.ArrayLike,
    latitude: npt.ArrayLike,
    obliquity: npt.ArrayLike,
    *,
    system: HouseSystemName,
) -> Houses[Any]:
    """Houses from the sidereal time of the meridian, the geographic
    latitude and the obliquity of the ecliptic (radians; arguments
    broadcast)."""
    shape, (a, b, c) = flatten(armc, latitude, obliquity)
    return _result(shape, _core.houses_from_armc(a, b, c, system))
