"""Download, verify and open JPL SPK kernels.

Kernels are not shipped with the package. :func:`download` fetches a known
kernel from JPL, checks its size and pinned SHA-256, and stores it in a user
cache directory. Any kernel file can also be opened directly with
:func:`open_kernel`, which works offline.
"""

from __future__ import annotations

import hashlib
import os
import ssl
import sys
import tempfile
import urllib.request
from dataclasses import dataclass
from pathlib import Path

from ephetron._core import KernelError, SpkKernel

__all__ = ["KNOWN_KERNELS", "KernelInfo", "cache_dir", "download", "open_kernel"]

_CHUNK = 1 << 20


@dataclass(frozen=True)
class KernelInfo:
    """A kernel the library knows how to download and verify."""

    name: str
    size: int
    sha256: str
    urls: tuple[str, ...]
    description: str


KNOWN_KERNELS: dict[str, KernelInfo] = {
    info.name: info
    for info in (
        KernelInfo(
            name="de440s.bsp",
            size=32_726_016,
            sha256="c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2",
            urls=(
                "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp",
                "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp",
            ),
            description="JPL DE440s planetary ephemeris, 1849-2150",
        ),
    )
}


def cache_dir() -> Path:
    """Directory where downloaded kernels are stored.

    Set the ``EPHETRON_DATA_DIR`` environment variable to use another
    location.
    """
    override = os.environ.get("EPHETRON_DATA_DIR")
    if override:
        return Path(override).expanduser()
    home = Path.home()
    if sys.platform == "win32":
        base = os.environ.get("LOCALAPPDATA")
        return (Path(base) if base else home / "AppData" / "Local") / "ephetron" / "Cache"
    if sys.platform == "darwin":
        return home / "Library" / "Caches" / "ephetron"
    xdg = os.environ.get("XDG_CACHE_HOME")
    return (Path(xdg) if xdg else home / ".cache") / "ephetron"


def _ssl_context() -> ssl.SSLContext:
    """TLS context that trusts the operating system's certificate store.

    JPL's certificate chain ends at a recent root that some Python
    certificate bundles lack, so the OS store (through the optional
    ``truststore`` package) is used when available.
    """
    try:
        import truststore
    except ImportError:
        return ssl.create_default_context()
    return truststore.SSLContext(ssl.PROTOCOL_TLS_CLIENT)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(_CHUNK):
            h.update(chunk)
    return h.hexdigest()


def _is_valid(path: Path, info: KernelInfo) -> bool:
    return path.is_file() and path.stat().st_size == info.size and _sha256(path) == info.sha256


def _fetch(url: str, dest: Path, info: KernelInfo) -> None:
    """Downloads `url` to `dest`, verifying size and hash before moving it in."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{info.name}.", suffix=".part", dir=dest.parent)
    tmp = Path(tmp_name)
    try:
        h = hashlib.sha256()
        size = 0
        request = urllib.request.Request(url, headers={"User-Agent": "ephetron"})
        with (
            os.fdopen(fd, "wb") as out,
            urllib.request.urlopen(request, timeout=60, context=_ssl_context()) as resp,
        ):
            while chunk := resp.read(_CHUNK):
                size += len(chunk)
                if size > info.size:
                    raise KernelError(f"{url}: larger than the expected {info.size} bytes")
                h.update(chunk)
                out.write(chunk)
        if size != info.size:
            raise KernelError(f"{url}: got {size} bytes, expected {info.size}")
        if h.hexdigest() != info.sha256:
            raise KernelError(f"{url}: SHA-256 mismatch; the file was not saved")
        os.replace(tmp, dest)
    finally:
        tmp.unlink(missing_ok=True)


def download(
    name: str = "de440s.bsp",
    *,
    directory: str | os.PathLike[str] | None = None,
    force: bool = False,
) -> Path:
    """Returns the path of a verified copy of a known kernel, downloading it
    from JPL if needed.

    An existing file is reused only if its size and SHA-256 match. Raises
    :class:`KernelError` if no download source gives a matching file.
    """
    try:
        info = KNOWN_KERNELS[name]
    except KeyError:
        known = ", ".join(sorted(KNOWN_KERNELS))
        raise KernelError(f"unknown kernel {name!r}; known kernels: {known}") from None
    dest = (Path(directory) if directory is not None else cache_dir()) / info.name
    if not force and _is_valid(dest, info):
        return dest
    errors: list[str] = []
    for url in info.urls:
        try:
            _fetch(url, dest, info)
            return dest
        except (OSError, KernelError) as e:
            errors.append(f"{url}: {e}")
    hint = ""
    if any("CERTIFICATE_VERIFY_FAILED" in e for e in errors):
        hint = (
            "\nHint: install the 'truststore' package (pip install truststore) so "
            "Python uses your operating system's certificates, or download the "
            "file yourself and pass its path to open_kernel()."
        )
    raise KernelError(f"could not download {name}:\n" + "\n".join(errors) + hint)


def open_kernel(source: str | os.PathLike[str]) -> SpkKernel:
    """Opens a kernel.

    `source` is either a file path or the name of a known kernel (for
    example ``"de440s.bsp"``), which is downloaded and verified if needed.
    """
    if isinstance(source, str) and source in KNOWN_KERNELS and not Path(source).exists():
        return SpkKernel(download(source))
    return SpkKernel(source)
