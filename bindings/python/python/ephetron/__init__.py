"""Ephetron: a high-precision ephemeris library.

The names used most are available here; the submodules hold the rest:
:mod:`ephetron.time` (calendars, time scales, ΔT), :mod:`ephetron.ephemeris`
(positions, lunar points, ayanamsas), :mod:`ephetron.houses`,
:mod:`ephetron.riseset`, :mod:`ephetron.earth` (nutation) and
:mod:`ephetron.kernels` (downloads).
"""

from ephetron import earth, ephemeris, houses, kernels, riseset, time
from ephetron._core import KernelError, SpkKernel, SpkSegment, __version__
from ephetron.ephemeris import (
    AyanamsaValue,
    Corrections,
    Ephemeris,
    LinearAyanamsa,
    Position,
    PrecessingAyanamsa,
    QuadraticAyanamsa,
    Star,
    StarAyanamsa,
)
from ephetron.houses import HouseError, Houses
from ephetron.kernels import download, open_kernel
from ephetron.riseset import Horizontal, Refraction, RiseTransitSet
from ephetron.time import (
    Calendar,
    DeltaTRangeError,
    DeltaTTable,
    EopRangeError,
    EopTable,
    Scale,
    Time,
    TimeError,
    TimeScales,
    UtcRangeError,
)

__all__ = [
    "AyanamsaValue",
    "Calendar",
    "Corrections",
    "DeltaTRangeError",
    "DeltaTTable",
    "EopRangeError",
    "EopTable",
    "Ephemeris",
    "Horizontal",
    "HouseError",
    "Houses",
    "KernelError",
    "LinearAyanamsa",
    "Position",
    "PrecessingAyanamsa",
    "QuadraticAyanamsa",
    "Refraction",
    "RiseTransitSet",
    "Scale",
    "SpkKernel",
    "SpkSegment",
    "Star",
    "StarAyanamsa",
    "Time",
    "TimeError",
    "TimeScales",
    "UtcRangeError",
    "__version__",
    "download",
    "earth",
    "ephemeris",
    "houses",
    "kernels",
    "open_kernel",
    "riseset",
    "time",
]
