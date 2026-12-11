"""Geocentric positions of the Sun, Moon and planets, and apparent places of
stars.

An :class:`Ephemeris` reads JPL SPK kernels (by default DE440s, downloaded
and verified on first use) and computes geocentric positions with explicit
corrections and frames. Angles are radians; distances are au; speeds are
per day.

The apparent place is computed in documented steps: iterated light-time,
gravitational deflection of light by the Sun, relativistic stellar
aberration, then frame bias, IAU 2006 precession and (for the true frames)
the nutation model of the :class:`~ephetron.time.TimeScales`.
"""

from __future__ import annotations

import os
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Generic, Literal, TypeAlias, TypeVar, overload

from ephetron import _core
from ephetron._array import FloatArray, flatten, shaped
from ephetron._core import SpkKernel
from ephetron.kernels import open_kernel
from ephetron.time import ModelReport, Time, TimeScales

__all__ = [
    "HIPPARCOS_EPOCH_JD",
    "BodyName",
    "Corrections",
    "CorrectionsName",
    "Ephemeris",
    "EphemerisReport",
    "FrameName",
    "PlanetCenterName",
    "Position",
    "Star",
]

BodyName: TypeAlias = Literal[
    "sun", "moon", "mercury", "venus", "mars", "jupiter", "saturn", "uranus", "neptune", "pluto"
]
FrameName: TypeAlias = Literal[
    "icrf",
    "mean-equator-of-date",
    "true-equator-of-date",
    "mean-ecliptic-of-date",
    "true-ecliptic-of-date",
]
CorrectionsName: TypeAlias = Literal["apparent", "astrometric", "geometric"]
PlanetCenterName: TypeAlias = Literal["barycenter", "body"]
KernelSource: TypeAlias = "str | os.PathLike[str] | SpkKernel"

HIPPARCOS_EPOCH_JD = 2448349.0625
"""Julian date (TT) of the Hipparcos catalogue epoch, J1991.25."""


@dataclass(frozen=True)
class Corrections:
    """The corrections applied to a geocentric position."""

    light_time: bool = True
    """Take the body where it was when the light left it."""
    deflection: bool = True
    """Gravitational deflection of light by the Sun."""
    aberration: bool = True
    """Stellar aberration from the Earth's barycentric velocity."""

    @classmethod
    def named(cls, name: CorrectionsName | Corrections) -> Corrections:
        """``"apparent"`` (all three), ``"astrometric"`` (light-time only)
        or ``"geometric"`` (none)."""
        if isinstance(name, Corrections):
            return name
        if name == "apparent":
            return cls()
        if name == "astrometric":
            return cls(True, False, False)
        if name == "geometric":
            return cls(False, False, False)
        raise ValueError(f"unknown corrections {name!r}")


F = TypeVar("F", float, FloatArray)


@dataclass(frozen=True)
class Position(Generic[F]):
    """A position in spherical coordinates with its rates of change:
    scalars, or arrays of the shape of the times.

    In equatorial frames ``longitude`` is the right ascension and
    ``latitude`` the declination.
    """

    longitude: F
    """Longitude or right ascension, radians in [0, 2π)."""
    latitude: F
    """Latitude or declination, radians."""
    distance: F
    """Distance, au (light-time corrected positions: the distance the light
    travelled)."""
    longitude_speed: F
    """Radians per day."""
    latitude_speed: F
    """Radians per day."""
    distance_speed: F
    """Au per day."""


@dataclass(frozen=True)
class Star:
    """A star's ICRS catalogue data.

    ``pm_ra_cos_dec`` and ``pm_dec`` are radians per Julian year (the right
    ascension rate multiplied by cos δ, as catalogues give it); parallax is
    in arcseconds, radial velocity in km/s (positive receding), and the
    epoch a Julian date (TDB).
    """

    name: str
    ra: float
    dec: float
    pm_ra_cos_dec: float = 0.0
    pm_dec: float = 0.0
    parallax: float = 0.0
    radial_velocity: float = 0.0
    epoch_jd: float = HIPPARCOS_EPOCH_JD

    @classmethod
    def spica(cls) -> Star:
        """Spica (HIP 65474) from the Hipparcos new reduction (van Leeuwen
        2007, CDS I/311)."""
        return cls(*_core.spica())

    def _tuple(self) -> tuple[str, float, float, float, float, float, float, float]:
        return (
            self.name,
            float(self.ra),
            float(self.dec),
            float(self.pm_ra_cos_dec),
            float(self.pm_dec),
            float(self.parallax),
            float(self.radial_velocity),
            float(self.epoch_jd),
        )


@dataclass(frozen=True)
class EphemerisReport:
    """The models an :class:`Ephemeris` uses."""

    time: ModelReport
    """Time-scale and Earth-orientation models."""
    planet_center: str
    """Which point represents Mars to Pluto."""
    apparent_place: str
    """The apparent-place chain."""


def _kernel(source: KernelSource) -> SpkKernel:
    return source if isinstance(source, SpkKernel) else open_kernel(source)


class Ephemeris:
    """Geocentric positions from JPL kernels.

    Args:
        kernels: one kernel or a sequence of kernels: paths, names of known
            kernels (downloaded and verified if needed) or opened
            :class:`~ephetron.SpkKernel` objects. When several cover the same
            body and time, the later one is used.
        time_scales: the time-scale models (default: ``TimeScales()``).
        planet_center: which point represents Mars to Pluto:
            ``"barycenter"`` (default; the system barycentre, as in the DE
            kernels, within 0.07″ of the planet's centre) or ``"body"`` (the
            planet's centre; needs the JPL satellite kernels).
    """

    __slots__ = ("_core", "_time_scales")

    def __init__(
        self,
        kernels: KernelSource | Sequence[KernelSource] = "de440s.bsp",
        *,
        time_scales: TimeScales | None = None,
        planet_center: PlanetCenterName = "barycenter",
    ) -> None:
        if isinstance(kernels, str | os.PathLike | SpkKernel):
            sources: Sequence[KernelSource] = [kernels]
        else:
            sources = kernels
        self._time_scales = time_scales if time_scales is not None else TimeScales()
        self._core = _core.Ephemeris(
            [_kernel(k) for k in sources], self._time_scales._core, planet_center
        )

    @property
    def time_scales(self) -> TimeScales:
        """The time-scale models."""
        return self._time_scales

    def describe(self) -> EphemerisReport:
        """The names and versions of the models in use."""
        return EphemerisReport(time=self._time_scales.describe(), **self._core.describe())

    def barycentric_state(self, naif_id: int, et: float) -> tuple[float, ...]:
        """Barycentric position (km) and velocity (km/s) of the body with
        NAIF ID ``naif_id`` at ``et``, TDB seconds past J2000, chaining
        kernel segments to the solar-system barycentre."""
        return tuple(self._core.barycentric_state(naif_id, et))

    @overload
    def position(
        self,
        body: BodyName,
        t: Time[float],
        *,
        frame: FrameName = ...,
        corrections: CorrectionsName | Corrections = ...,
    ) -> Position[float]: ...
    @overload
    def position(
        self,
        body: BodyName,
        t: Time[FloatArray],
        *,
        frame: FrameName = ...,
        corrections: CorrectionsName | Corrections = ...,
    ) -> Position[FloatArray]: ...
    def position(
        self,
        body: BodyName,
        t: Time[Any],
        *,
        frame: FrameName = "true-ecliptic-of-date",
        corrections: CorrectionsName | Corrections = "apparent",
    ) -> Position[Any]:
        """The geocentric position of ``body`` at ``t`` (any time scale).

        The default is the apparent position in the ecliptic and true
        equinox of date. Raises :class:`~ephetron.KernelError` if the
        kernels do not cover the body at that time.
        """
        c = Corrections.named(corrections)
        shape, (a, b) = flatten(t.jd1, t.jd2)
        out = self._core.position(
            body, a, b, t.scale.value, c.light_time, c.deflection, c.aberration, frame
        )
        return Position(*(shaped(x, shape) for x in out))

    @overload
    def star_position(
        self,
        star: Star,
        t: Time[float],
        *,
        frame: FrameName = ...,
        corrections: CorrectionsName | Corrections = ...,
    ) -> Position[float]: ...
    @overload
    def star_position(
        self,
        star: Star,
        t: Time[FloatArray],
        *,
        frame: FrameName = ...,
        corrections: CorrectionsName | Corrections = ...,
    ) -> Position[FloatArray]: ...
    def star_position(
        self,
        star: Star,
        t: Time[Any],
        *,
        frame: FrameName = "true-ecliptic-of-date",
        corrections: CorrectionsName | Corrections = "apparent",
    ) -> Position[Any]:
        """The geocentric place of ``star`` at ``t``.

        Proper motion, radial velocity and parallax are always applied
        (light-time is part of them); ``corrections`` selects deflection and
        aberration. The distance is 1/parallax in au (infinite without a
        parallax).
        """
        c = Corrections.named(corrections)
        shape, (a, b) = flatten(t.jd1, t.jd2)
        out = self._core.star_position(
            star._tuple(), a, b, t.scale.value, c.deflection, c.aberration, frame
        )
        return Position(*(shaped(x, shape) for x in out))
