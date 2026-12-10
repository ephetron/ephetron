"""Downloader tests that do not touch the network."""

from __future__ import annotations

from pathlib import Path

import pytest
from ephetron import KernelError, kernels
from ephetron.kernels import KernelInfo


def test_cache_dir_override(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.setenv("EPHETRON_DATA_DIR", str(tmp_path))
    assert kernels.cache_dir() == tmp_path


def test_unknown_kernel() -> None:
    with pytest.raises(KernelError, match="unknown kernel"):
        kernels.download("nope.bsp")


def test_reuses_valid_file_without_network(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    data = b"x" * 1000
    import hashlib

    info = KernelInfo("t.bsp", len(data), hashlib.sha256(data).hexdigest(), (), "test")
    monkeypatch.setitem(kernels.KNOWN_KERNELS, "t.bsp", info)
    (tmp_path / "t.bsp").write_bytes(data)
    assert kernels.download("t.bsp", directory=tmp_path) == tmp_path / "t.bsp"


def test_rejects_hash_mismatch(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    source = tmp_path / "src.bsp"
    source.write_bytes(b"y" * 1000)
    info = KernelInfo("t.bsp", 1000, "0" * 64, (source.as_uri(),), "test")
    monkeypatch.setitem(kernels.KNOWN_KERNELS, "t.bsp", info)
    dest_dir = tmp_path / "cache"
    with pytest.raises(KernelError, match="SHA-256 mismatch"):
        kernels.download("t.bsp", directory=dest_dir)
    # Nothing, not even a partial file, is left behind.
    assert not any(dest_dir.iterdir())
