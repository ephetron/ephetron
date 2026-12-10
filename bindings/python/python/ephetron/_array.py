"""The batch pattern shared by every vectorised function.

Arguments are broadcast against each other, flattened to contiguous float64
arrays and passed to the native core. Results come back flat and are
reshaped to the broadcast shape: a ``float`` when every argument was a
scalar, otherwise an ``ndarray``.
"""

from __future__ import annotations

from typing import TypeAlias

import numpy as np
import numpy.typing as npt

FloatArray: TypeAlias = npt.NDArray[np.float64]
IntArray: TypeAlias = npt.NDArray[np.int64]


def flatten(*args: npt.ArrayLike) -> tuple[tuple[int, ...], list[FloatArray]]:
    """Broadcasts `args` and returns their shape and flat float64 copies."""
    arrays = np.broadcast_arrays(*(np.asarray(a, dtype=np.float64) for a in args))
    shape = arrays[0].shape
    return shape, [np.ascontiguousarray(a, dtype=np.float64).reshape(-1) for a in arrays]


def shaped(flat: FloatArray, shape: tuple[int, ...]) -> float | FloatArray:
    """A flat result as a ``float`` (scalar shape) or an array of `shape`."""
    if shape == ():
        return float(flat[0])
    return flat.reshape(shape)
