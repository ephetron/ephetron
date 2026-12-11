"""Download, verify, open and subset JPL SPK kernels.

Kernels are not shipped with the package. :func:`download` fetches a known
kernel from JPL, checks its size and pinned SHA-256, and stores it in a user
cache directory. Any kernel file can also be opened directly with
:func:`open_kernel`, which works offline. :func:`subset` writes a smaller
kernel with fewer bodies and a shorter time span.
"""

from __future__ import annotations

import hashlib
import math
import os
import ssl
import sys
import tempfile
import urllib.request
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

import truststore

from ephetron._core import KernelError, SpkKernel

if TYPE_CHECKING:
    from ephetron.ephemeris import BodyName
    from ephetron.time import Time

__all__ = ["KNOWN_KERNELS", "KernelInfo", "cache_dir", "download", "open_kernel", "subset"]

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
    certificate bundles lack, so the OS store is used through ``truststore``.
    """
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
    raise KernelError(f"could not download {name}:\n" + "\n".join(errors))


def open_kernel(source: str | os.PathLike[str]) -> SpkKernel:
    """Opens a kernel.

    `source` is either a file path or the name of a known kernel (for
    example ``"de440s.bsp"``), which is downloaded and verified if needed.
    """
    if isinstance(source, str) and source in KNOWN_KERNELS and not Path(source).exists():
        return SpkKernel(download(source))
    return SpkKernel(source)


# The NAIF IDs Ephemeris reads for each body (planet_center="barycenter").
_NAIF_IDS = {
    "sun": 10,
    "moon": 301,
    "mercury": 199,
    "venus": 299,
    "mars": 4,
    "jupiter": 5,
    "saturn": 6,
    "uranus": 7,
    "neptune": 8,
    "pluto": 9,
    "earth": 399,
}


def _et(t: Time[Any]) -> float:
    from ephetron.time import TimeScales

    if t.shape != ():
        raise ValueError("start and end must be single times")
    tdb = TimeScales().convert(t, "tdb")
    return float(((tdb.jd1 - 2451545.0) + tdb.jd2) * 86400.0)


def subset(
    source: str | os.PathLike[str] | SpkKernel,
    destination: str | os.PathLike[str],
    *,
    bodies: Sequence[BodyName | Literal["earth"] | int] | None = None,
    start: Time[float] | None = None,
    end: Time[float] | None = None,
) -> Path:
    """Writes a kernel with only some bodies and dates of ``source``, and
    returns its path.

    ``bodies`` are body names (as for :meth:`ephetron.Ephemeris.position`,
    or ``"earth"``) or NAIF IDs; by default every body is kept. The Earth is
    always kept, since positions are geocentric, and so are the segments
    that chain each body to the solar-system barycentre. ``start`` and
    ``end`` (any time scale) bound the dates kept; by default the source's.

    The Chebyshev records are copied unchanged, so positions from the
    subset are identical to those from ``source`` wherever the subset has
    data. Raises :class:`KernelError` if a body is missing or has no data
    in the span.
    """
    kernel = source if isinstance(source, SpkKernel) else open_kernel(source)
    targets: list[int] | None = None
    if bodies is not None:
        targets = []
        for b in bodies:
            if isinstance(b, str):
                try:
                    targets.append(_NAIF_IDS[b])
                except KeyError:
                    raise ValueError(f"unknown body {b!r}") from None
            else:
                targets.append(int(b))
        if 399 not in targets:
            targets.append(399)
    start_et = -math.inf if start is None else _et(start)
    end_et = math.inf if end is None else _et(end)
    data = kernel.subset(targets, start_et, end_et)
    dest = Path(destination)
    dest.write_bytes(data)
    return dest
