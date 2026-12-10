"""Ephetron: a high-precision ephemeris library."""

from ephetron import time
from ephetron._core import KernelError, SpkKernel, SpkSegment, __version__
from ephetron.kernels import download, open_kernel
from ephetron.time import Scale, Time, TimeError, TimeScales, UtcRangeError

__all__ = [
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
    "open_kernel",
    "time",
]
