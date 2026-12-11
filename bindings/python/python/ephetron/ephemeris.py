"""Positions of the Sun, Moon and planets, and apparent places of stars.

An :class:`Ephemeris` reads JPL SPK kernels (by default DE440s, downloaded
and verified on first use) and computes geocentric, topocentric,
heliocentric and barycentric positions with explicit corrections and
frames. Angles are radians; distances are au; speeds are per day.

The apparent place is computed in documented steps: iterated light-time,
gravitational deflection of light by the Sun, relativistic stellar
aberration, then frame bias, IAU 2006 precession and (for the true frames)
the nutation model of the :class:`~ephetron.time.TimeScales`.
"""

from __future__ import annotations

import os
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any, Generic, Literal, TypeAlias, TypeVar, overload

import numpy as np
import numpy.typing as npt

from ephetron import _core
from ephetron._array import FloatArray, flatten, shaped
from ephetron._core import SpkKernel
from ephetron.earth import nutation
from ephetron.houses import Houses, HouseSystemName, _result
from ephetron.kernels import open_kernel
from ephetron.riseset import (
    STANDARD_REFRACTION,
    Horizontal,
    LimbName,
    Refraction,
    RiseTransitSet,
)
from ephetron.time import ModelReport, Time, TimeScales

__all__ = [
    "HIPPARCOS_EPOCH_JD",
    "AyanamsaName",
    "AyanamsaSpec",
    "AyanamsaValue",
    "BodyName",
    "CenterName",
    "Corrections",
    "CorrectionsName",
    "Ephemeris",
    "EphemerisReport",
    "FrameName",
    "LinearAyanamsa",
    "LunarPointName",
    "PlanetCenterName",
    "Position",
    "PrecessingAyanamsa",
    "QuadraticAyanamsa",
    "Star",
    "StarAyanamsa",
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
    "mean-equator-j2000",
    "mean-ecliptic-j2000",
]
CenterName: TypeAlias = Literal["geocentric", "topocentric", "heliocentric", "barycentric"]
CorrectionsName: TypeAlias = Literal["apparent", "astrometric", "geometric"]
PlanetCenterName: TypeAlias = Literal["barycenter", "body"]
LunarPointName: TypeAlias = Literal["mean-node", "true-node", "mean-apogee", "osculating-apogee"]
AyanamsaName: TypeAlias = Literal[
    "lahiri", "krishnamurti", "new-kp", "raman", "fagan-bradley", "yukteshwar", "true-chitra"
]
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


@dataclass(frozen=True)
class AyanamsaValue(Generic[F]):
    """An ayanamsa's value, radians: scalars, or arrays of the shape of the
    times."""

    mean: F
    """From the mean equinox of date: subtract it from mean-ecliptic
    longitudes."""
    true_equinox: F
    """From the true equinox of date (mean + Δψ): subtract it from
    true-ecliptic longitudes."""


@dataclass(frozen=True)
class PrecessingAyanamsa:
    """A user-defined ayanamsa: ``value`` (radians) at ``epoch_jd`` (TT),
    carried with the IAU 2006 general precession in longitude.

    ``equinox`` says what ``value`` is measured from: ``"mean"`` (the mean
    ayanamsa at the epoch) or ``"true"`` (the true ayanamsa, from the true
    equinox; the mean value at the epoch is then ``value`` minus the
    nutation in longitude there)."""

    epoch_jd: float
    value: float
    name: str = "user"
    equinox: Literal["mean", "true"] = "mean"


@dataclass(frozen=True)
class LinearAyanamsa:
    """A user-defined ayanamsa: ``rate`` (radians per Julian year) times the
    Julian years since ``zero_year``."""

    zero_year: float
    rate: float
    name: str = "user"


@dataclass(frozen=True)
class QuadraticAyanamsa:
    """A user-defined ayanamsa: ``value + rate·T + acceleration·T²``
    (radians), with ``T`` the Julian years since ``epoch_jd`` (TT)."""

    epoch_jd: float
    value: float
    rate: float
    acceleration: float = 0.0
    name: str = "user"


@dataclass(frozen=True)
class StarAyanamsa:
    """A user-defined ayanamsa holding ``star`` at sidereal ``longitude``
    (radians), from its apparent place in the true ecliptic of date."""

    star: Star
    longitude: float
    name: str = "user"


AyanamsaSpec: TypeAlias = (
    AyanamsaName
    | PrecessingAyanamsa
    | LinearAyanamsa
    | QuadraticAyanamsa
    | StarAyanamsa
    | Callable[[Time[Any]], Any]
)
"""A built-in ayanamsa's name, a user definition, or a function of a
:class:`~ephetron.time.Time` returning the mean ayanamsa in radians."""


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

    def barycentric_state(self, naif_id: int, et: float) -> tuple[list[float], list[float]]:
        """Barycentric ``(position, velocity)``, km and km/s, of the body with
        NAIF ID ``naif_id`` at ``et``, TDB seconds past J2000, chaining
        kernel segments to the solar-system barycentre. The same form as
        :meth:`ephetron.SpkKernel.state`."""
        return self._core.barycentric_state(naif_id, et)

    @overload
    def position(
        self,
        body: BodyName | Literal["earth"],
        t: Time[float],
        *,
        frame: FrameName = ...,
        corrections: CorrectionsName | Corrections = ...,
        center: CenterName = ...,
        latitude: float | None = ...,
        longitude: float | None = ...,
        height: float = ...,
    ) -> Position[float]: ...
    @overload
    def position(
        self,
        body: BodyName | Literal["earth"],
        t: Time[FloatArray],
        *,
        frame: FrameName = ...,
        corrections: CorrectionsName | Corrections = ...,
        center: CenterName = ...,
        latitude: npt.ArrayLike | None = ...,
        longitude: npt.ArrayLike | None = ...,
        height: npt.ArrayLike = ...,
    ) -> Position[FloatArray]: ...
    def position(
        self,
        body: BodyName | Literal["earth"],
        t: Time[Any],
        *,
        frame: FrameName = "true-ecliptic-of-date",
        corrections: CorrectionsName | Corrections = "apparent",
        center: CenterName = "geocentric",
        latitude: npt.ArrayLike | None = None,
        longitude: npt.ArrayLike | None = None,
        height: npt.ArrayLike = 0.0,
    ) -> Position[Any]:
        """The position of ``body`` at ``t`` (any time scale).

        The default is the apparent geocentric position in the ecliptic and
        true equinox of date. ``center`` chooses where the body is seen
        from: ``"geocentric"`` (default), ``"topocentric"`` (an observer at
        geodetic ``latitude``, east ``longitude``, radians, and ``height``,
        metres, WGS 84; arguments broadcast), ``"heliocentric"`` or
        ``"barycentric"``. The corrections are those of an observer at the
        centre; deflection by the Sun is applied only from the Earth.
        ``"earth"`` is a body only for the heliocentric and barycentric
        centres.

        Raises :class:`~ephetron.KernelError` if the kernels do not cover the
        body at that time.
        """
        c = Corrections.named(corrections)
        if center == "topocentric":
            if latitude is None or longitude is None:
                msg = "center='topocentric' needs latitude and longitude"
                raise ValueError(msg)
        elif latitude is not None or longitude is not None:
            msg = "latitude and longitude are only for center='topocentric'"
            raise ValueError(msg)
        corr = (c.light_time, c.deflection, c.aberration)
        if center == "geocentric":
            shape, (a, b) = flatten(t.jd1, t.jd2)
            out = self._core.position(body, a, b, t.scale.value, *corr, frame)
        else:
            lat = 0.0 if latitude is None else latitude
            lon = 0.0 if longitude is None else longitude
            shape, (a, b, la, lo, h) = flatten(t.jd1, t.jd2, lat, lon, height)
            out = self._core.position_from(
                body, a, b, t.scale.value, center, la, lo, h, *corr, frame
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

    @overload
    def lunar_point(
        self, point: LunarPointName, t: Time[float], *, frame: FrameName = ...
    ) -> Position[float]: ...
    @overload
    def lunar_point(
        self, point: LunarPointName, t: Time[FloatArray], *, frame: FrameName = ...
    ) -> Position[FloatArray]: ...
    def lunar_point(
        self,
        point: LunarPointName,
        t: Time[Any],
        *,
        frame: FrameName = "true-ecliptic-of-date",
    ) -> Position[Any]:
        """A point of the Moon's orbit at ``t``, in the mean or true ecliptic
        of date.

        ``"mean-node"`` and ``"mean-apogee"`` are the mean elements of Simon
        et al. (1994) (IERS Conventions); latitude 0, distance NaN.
        ``"true-node"`` and ``"osculating-apogee"`` come from the osculating
        orbit of the geometric geocentric Moon; the node has latitude 0 and
        distance NaN, the apogee its own latitude and distance a(1 + e).
        """
        shape, (a, b) = flatten(t.jd1, t.jd2)
        out = self._core.lunar_point(point, a, b, t.scale.value, frame)
        return Position(*(shaped(x, shape) for x in out))

    @overload
    def ayanamsa(self, ayanamsa: AyanamsaSpec, t: Time[float]) -> AyanamsaValue[float]: ...
    @overload
    def ayanamsa(
        self, ayanamsa: AyanamsaSpec, t: Time[FloatArray]
    ) -> AyanamsaValue[FloatArray]: ...
    def ayanamsa(self, ayanamsa: AyanamsaSpec, t: Time[Any]) -> AyanamsaValue[Any]:
        """The ayanamsa at ``t``, from the mean and the true equinox of date.

        Built-in names: ``"lahiri"`` (23°15'00.658" from the true equinox
        on 1956-03-21, Indian Astronomical Ephemeris), ``"fagan-bradley"`` (24°02'31.36" at B1950.0)
        and ``"krishnamurti"`` (zero on 291-03-23, KP), all carried with
        IAU 2006 precession; ``"new-kp"`` (22°22'30" on 1900-04-15 +
        50.2388475" T + 0.000111" T², T in years; KP & Astrology Year Book
        2003); ``"raman"`` (zero in 397, 50 1/3"/yr) and ``"yukteshwar"``
        (20°54'36" at the 1894 vernal equinox, 54"/yr), linear as defined;
        ``"true-chitra"`` (Spica's apparent longitude minus 180°).
        """
        shape, (a, b) = flatten(t.jd1, t.jd2)
        if callable(ayanamsa):
            mean = np.asarray(ayanamsa(t), dtype=np.float64)
            tt = self._time_scales.convert(t, "tt")
            dpsi, _ = nutation(tt.jd1, tt.jd2, model=self._time_scales.nutation)
            true = mean + dpsi
            if shape == ():
                return AyanamsaValue(float(mean), float(true))
            return AyanamsaValue(mean * np.ones(shape), np.asarray(true))
        kind, name, x, y, rate, accel, star = "named", "", 0.0, 0.0, 0.0, 0.0, None
        if isinstance(ayanamsa, str):
            name = ayanamsa
        elif isinstance(ayanamsa, PrecessingAyanamsa):
            if ayanamsa.equinox not in ("mean", "true"):
                raise ValueError(f"equinox must be 'mean' or 'true', not {ayanamsa.equinox!r}")
            kind = "precessing" if ayanamsa.equinox == "mean" else "precessing-true"
            name, x, y = ayanamsa.name, ayanamsa.epoch_jd, ayanamsa.value
        elif isinstance(ayanamsa, LinearAyanamsa):
            kind, name, x, y = "linear", ayanamsa.name, ayanamsa.zero_year, ayanamsa.rate
        elif isinstance(ayanamsa, QuadraticAyanamsa):
            kind, name, x, y = "quadratic", ayanamsa.name, ayanamsa.epoch_jd, ayanamsa.value
            rate, accel = ayanamsa.rate, ayanamsa.acceleration
        elif isinstance(ayanamsa, StarAyanamsa):
            kind, name, y = "star", ayanamsa.name, ayanamsa.longitude
            star = ayanamsa.star._tuple()
        else:
            raise TypeError(f"not an ayanamsa: {ayanamsa!r}")
        mean, true = self._core.ayanamsa(kind, name, x, y, rate, accel, star, a, b, t.scale.value)
        return AyanamsaValue(shaped(mean, shape), shaped(true, shape))

    @overload
    def sidereal_position(
        self,
        body: BodyName,
        t: Time[float],
        *,
        ayanamsa: AyanamsaSpec,
        corrections: CorrectionsName | Corrections = ...,
    ) -> Position[float]: ...
    @overload
    def sidereal_position(
        self,
        body: BodyName,
        t: Time[FloatArray],
        *,
        ayanamsa: AyanamsaSpec,
        corrections: CorrectionsName | Corrections = ...,
    ) -> Position[FloatArray]: ...
    def sidereal_position(
        self,
        body: BodyName,
        t: Time[Any],
        *,
        ayanamsa: AyanamsaSpec,
        corrections: CorrectionsName | Corrections = "apparent",
    ) -> Position[Any]:
        """The position of ``body`` in the sidereal zodiac of ``ayanamsa``:
        the true-ecliptic position with the true-equinox ayanamsa
        subtracted from the longitude and from its speed."""
        p = self.position(body, t, frame="true-ecliptic-of-date", corrections=corrections)
        h = 1.0 / 1440.0
        ay = self.ayanamsa(ayanamsa, t).true_equinox
        before = self.ayanamsa(ayanamsa, Time(t.jd1, t.jd2 - h, scale=t.scale)).true_equinox
        after = self.ayanamsa(ayanamsa, Time(t.jd1, t.jd2 + h, scale=t.scale)).true_equinox
        lon = np.mod(np.asarray(p.longitude) - ay, 2 * np.pi)
        speed = np.asarray(p.longitude_speed) - (np.asarray(after) - np.asarray(before)) / (2 * h)
        shape = np.shape(p.longitude)
        return Position(
            float(lon) if shape == () else lon,
            p.latitude,
            p.distance,
            float(speed) if shape == () else speed,
            p.latitude_speed,
            p.distance_speed,
        )

    @overload
    def houses(
        self,
        t: Time[float],
        *,
        latitude: float,
        longitude: float,
        system: HouseSystemName,
    ) -> Houses[float]: ...
    @overload
    def houses(
        self,
        t: Time[FloatArray],
        *,
        latitude: npt.ArrayLike,
        longitude: npt.ArrayLike,
        system: HouseSystemName,
    ) -> Houses[FloatArray]: ...
    def houses(
        self,
        t: Time[Any],
        *,
        latitude: npt.ArrayLike,
        longitude: npt.ArrayLike,
        system: HouseSystemName,
    ) -> Houses[Any]:
        """House cusps and angles at ``t`` for geographic ``latitude`` and east
        ``longitude`` (radians; arguments broadcast). ARMC is the local
        apparent sidereal time and the obliquity the true obliquity, so the
        cusps are in the true ecliptic of date.

        Raises :class:`~ephetron.houses.HouseError` where the system is
        undefined (Placidus and Koch at polar latitudes).
        """
        shape, (a, b, lat, lon) = flatten(t.jd1, t.jd2, latitude, longitude)
        out = self._core.houses(system, a, b, t.scale.value, lat, lon)
        return _result(shape, out)

    @overload
    def horizontal(
        self,
        body: BodyName,
        t: Time[float],
        *,
        latitude: float,
        longitude: float,
        height: float = ...,
        corrections: CorrectionsName | Corrections = ...,
    ) -> Horizontal[float]: ...
    @overload
    def horizontal(
        self,
        body: BodyName,
        t: Time[FloatArray],
        *,
        latitude: npt.ArrayLike,
        longitude: npt.ArrayLike,
        height: npt.ArrayLike = ...,
        corrections: CorrectionsName | Corrections = ...,
    ) -> Horizontal[FloatArray]: ...
    def horizontal(
        self,
        body: BodyName,
        t: Time[Any],
        *,
        latitude: npt.ArrayLike,
        longitude: npt.ArrayLike,
        height: npt.ArrayLike = 0.0,
        corrections: CorrectionsName | Corrections = "apparent",
    ) -> Horizontal[Any]:
        """Topocentric azimuth and altitude (no refraction) of ``body`` at
        ``t`` for an observer at geodetic ``latitude``, east ``longitude``
        (radians) and ``height`` (metres, WGS 84). Arguments broadcast."""
        c = Corrections.named(corrections)
        shape, (a, b, lat, lon, h) = flatten(t.jd1, t.jd2, latitude, longitude, height)
        az, alt, dist = self._core.horizontal(
            body, a, b, t.scale.value, lat, lon, h, c.light_time, c.deflection, c.aberration
        )
        return Horizontal(shaped(az, shape), shaped(alt, shape), shaped(dist, shape))

    def rise_transit_set(
        self,
        body: BodyName,
        start: Time[float],
        *,
        latitude: float,
        longitude: float,
        height: float = 0.0,
        limb: LimbName = "upper",
        refraction: Refraction | None = STANDARD_REFRACTION,
        horizon: float = 0.0,
    ) -> RiseTransitSet:
        """Rising, transits and setting of ``body`` in the day from ``start``.

        An event happens when the ``limb`` (``"upper"`` by default,
        ``"center"`` or ``"lower"``) reaches the apparent altitude
        ``horizon`` (radians; 0 by default, negative for the dip seen from
        a height), with ``refraction`` (Bennett, standard conditions by
        default; ``None`` for airless). Times are found to 0.1 ms; the day is
        sampled every 10 minutes, so a body that only grazes the horizon
        for less than that can be missed. When the body does not rise or
        set, ``always_above`` or ``always_below`` says why.
        """
        ref = None if refraction is None else (refraction.pressure_hpa, refraction.temperature_c)
        rise, transit, set_, lower, above, below = self._core.rise_transit_set(
            body,
            float(start.jd1),
            float(start.jd2),
            start.scale.value,
            float(latitude),
            float(longitude),
            float(height),
            limb,
            ref,
            float(horizon),
        )

        def time(e: tuple[float, float] | None) -> Time[float] | None:
            return None if e is None else Time._from_normalized(e[0], e[1], start.scale)

        return RiseTransitSet(time(rise), time(transit), time(set_), time(lower), above, below)

    @overload
    def equation_of_time(self, t: Time[float]) -> float: ...
    @overload
    def equation_of_time(self, t: Time[FloatArray]) -> FloatArray: ...
    def equation_of_time(self, t: Time[Any]) -> Any:
        """The equation of time at ``t``: apparent minus mean solar time, as
        an angle in radians (multiply by 720/π for minutes)."""
        shape, (a, b) = flatten(t.jd1, t.jd2)
        return shaped(self._core.equation_of_time(a, b, t.scale.value), shape)
