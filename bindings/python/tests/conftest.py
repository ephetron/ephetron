from __future__ import annotations

import os
from pathlib import Path

import pytest
from ephetron.kernels import KNOWN_KERNELS, _is_valid, cache_dir, download


@pytest.fixture(scope="session")
def de440s() -> Path:
    """Path to a verified DE440s kernel.

    Uses the cached copy if present. Downloads it only when
    EPHETRON_DOWNLOAD_KERNELS=1 (set in CI); otherwise the test is skipped.
    """
    info = KNOWN_KERNELS["de440s.bsp"]
    path = cache_dir() / info.name
    if _is_valid(path, info):
        return path
    if os.environ.get("EPHETRON_DOWNLOAD_KERNELS") == "1":
        return download(info.name)
    pytest.skip("DE440s not cached; set EPHETRON_DOWNLOAD_KERNELS=1 to download it")
