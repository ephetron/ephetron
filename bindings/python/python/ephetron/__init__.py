"""Ephetron: a high-precision ephemeris library."""

from ephetron import earth, time
from ephetron._core import KernelError, SpkKernel, SpkSegment, __version__
from ephetron.kernels import download, open_kernel
from ephetron.time import (
    DeltaTRangeError,
    EopRangeError,
    Scale,
    Time,
    TimeError,
    TimeScales,
    UtcRangeError,
)

__all__ = [
    "DeltaTRangeError",
    "EopRangeError",
    "KernelError",
    "Scale",
    "SpkKernel",
    "SpkSegment",
    "Time",
    "TimeError",
    "TimeScales",
    "UtcRangeError",
    "__version__",
    "download",
    "earth",
    "open_kernel",
    "time",
]
