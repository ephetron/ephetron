"""Earth orientation: nutation, and (with precession) the Earth rotation
angle and sidereal time.

Angles are in radians. Dates are two-part Julian dates (see
:mod:`ephetron.time`), in TT unless stated otherwise.
"""

from __future__ import annotations

from typing import Literal, TypeAlias, overload

import numpy.typing as npt

from ephetron import _core
from ephetron._array import FloatArray, flatten, shaped

__all__ = ["NutationModelName", "nutation"]

NutationModelName: TypeAlias = Literal["iau2000a", "iau2000b"]


@overload
def nutation(
    jd1: float, jd2: float = 0.0, *, model: NutationModelName = "iau2000a"
) -> tuple[float, float]: ...
@overload
def nutation(
    jd1: npt.ArrayLike, jd2: npt.ArrayLike = 0.0, *, model: NutationModelName = "iau2000a"
) -> tuple[FloatArray, FloatArray]: ...
def nutation(
    jd1: npt.ArrayLike, jd2: npt.ArrayLike = 0.0, *, model: NutationModelName = "iau2000a"
) -> tuple[float, float] | tuple[FloatArray, FloatArray]:
    """Nutation in longitude and obliquity ``(dpsi, deps)``, radians, at the
    TT Julian date ``jd1 + jd2``.

    ``"iau2000a"`` is IAU 2000A with the IAU 2006 adjustments (as ERFA's
    eraNut06a); ``"iau2000b"`` is the abridged IAU 2000B series: it places the
    pole within about 1 mas of 2000A over 1995-2050 (Δψ within 2.5 mas).
    """
    shape, (a, b) = flatten(jd1, jd2)
    dpsi, deps = _core.nutation(a, b, model)
    return shaped(dpsi, shape), shaped(deps, shape)  # type: ignore[return-value]
