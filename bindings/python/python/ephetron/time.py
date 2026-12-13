"""Calendars, Julian dates and time scales.

Julian dates are held in two parts, ``jd1 + jd2``, as returned by
:func:`jd_from_calendar`: ``jd1`` is the Julian date of a midnight (it ends
in .5) and ``jd2`` is the fraction of the day, in [0, 1). This keeps the
full precision of a double (about 10 ps) for the time of day.

Years use astronomical numbering: year 0 is 1 BC, year -1 is 2 BC.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from enum import StrEnum
from typing import Any, Generic, Literal, TypeAlias, TypeVar, overload

import numpy as np
import numpy.typing as npt

from ephetron import _core
from ephetron._array import FloatArray, IntArray, flatten, shaped
from ephetron._core import (
    DELTA_T_REGIMES,
    GREGORIAN_REFORM_JDN,
    DeltaTRangeError,
    EopRangeError,
    TimeError,
    UtcRangeError,
)
from ephetron.earth import NutationModelName

__all__ = [
    "GREGORIAN_REFORM_JDN",
    "Calendar",
    "CalendarDateTime",
    "CalendarName",
    "DeltaT",
    "DeltaTModelName",
    "DeltaTRangeError",
    "DeltaTRegimeName",
    "DeltaTTable",
    "EopRangeError",
    "EopTable",
    "ModelReport",
    "Scale",
    "ScaleName",
    "Time",
    "TimeError",
    "TimeScales",
    "UtcPolicyName",
    "UtcRangeError",
    "calendar_from_jd",
    "jd_from_calendar",
    "normalize_jd",
    "tdb_minus_tt",
]

CalendarName: TypeAlias = Literal["gregorian", "julian", "mixed"]


@dataclass(frozen=True)
class Calendar:
    """A calendar: proleptic Gregorian, proleptic Julian, or mixed.

    The mixed calendar is Julian before ``first_gregorian_jdn`` and
    Gregorian from it on. The default switch is the 1582 reform: Thursday
    1582-10-04 (Julian) was followed by Friday 1582-10-15 (Gregorian),
    Julian day number 2299161.
    """

    kind: CalendarName = "mixed"
    first_gregorian_jdn: int = GREGORIAN_REFORM_JDN

    def __post_init__(self) -> None:
        if self.kind not in ("gregorian", "julian", "mixed"):
            raise ValueError(f"unknown calendar {self.kind!r}")

    @classmethod
    def mixed(cls, first_gregorian_jdn: int = GREGORIAN_REFORM_JDN) -> Calendar:
        """The mixed calendar switching on Julian day number
        `first_gregorian_jdn` (for example 2361222 for Great Britain's 1752
        switch, 1752-09-14)."""
        return cls("mixed", first_gregorian_jdn)


def _calendar(calendar: CalendarName | Calendar) -> Calendar:
    return calendar if isinstance(calendar, Calendar) else Calendar(calendar)


T = TypeVar("T", int, IntArray)
F = TypeVar("F", float, FloatArray)


@dataclass(frozen=True)
class CalendarDateTime(Generic[T, F]):
    """A calendar date and time of day: scalars, or arrays of one shape."""

    year: T
    month: T
    day: T
    hour: T
    minute: T
    second: F


@overload
def jd_from_calendar(
    year: int,
    month: int,
    day: int,
    hour: int = 0,
    minute: int = 0,
    second: float = 0.0,
    *,
    calendar: CalendarName | Calendar = "mixed",
) -> tuple[float, float]: ...
@overload
def jd_from_calendar(
    year: npt.ArrayLike,
    month: npt.ArrayLike,
    day: npt.ArrayLike,
    hour: npt.ArrayLike = 0,
    minute: npt.ArrayLike = 0,
    second: npt.ArrayLike = 0.0,
    *,
    calendar: CalendarName | Calendar = "mixed",
) -> tuple[FloatArray, FloatArray]: ...
def jd_from_calendar(
    year: npt.ArrayLike,
    month: npt.ArrayLike,
    day: npt.ArrayLike,
    hour: npt.ArrayLike = 0,
    minute: npt.ArrayLike = 0,
    second: npt.ArrayLike = 0.0,
    *,
    calendar: CalendarName | Calendar = "mixed",
) -> tuple[float, float] | tuple[FloatArray, FloatArray]:
    """Two-part Julian date ``(jd1, jd2)`` of a calendar date and time.

    For time scales with 86 400 s per day (TAI, TT, TDB, UT1); UTC dates
    with leap seconds need the UTC constructor. Arguments broadcast; hour,
    minute and the date must be integers, and second in [0, 60).

    Raises :class:`TimeError` for a date that does not exist in the
    calendar (including the days skipped at a mixed calendar's switch).
    """
    cal = _calendar(calendar)
    shape, flat = flatten(year, month, day, hour, minute, second)
    y, mo, d, h, mi, s = flat
    jd1, jd2 = _core.jd_from_calendar(y, mo, d, h, mi, s, cal.kind, cal.first_gregorian_jdn)
    return shaped(jd1, shape), shaped(jd2, shape)  # type: ignore[return-value]


@overload
def calendar_from_jd(
    jd1: float, jd2: float = 0.0, *, calendar: CalendarName | Calendar = "mixed"
) -> CalendarDateTime[int, float]: ...
@overload
def calendar_from_jd(
    jd1: npt.ArrayLike, jd2: npt.ArrayLike = 0.0, *, calendar: CalendarName | Calendar = "mixed"
) -> CalendarDateTime[IntArray, FloatArray]: ...
def calendar_from_jd(
    jd1: npt.ArrayLike, jd2: npt.ArrayLike = 0.0, *, calendar: CalendarName | Calendar = "mixed"
) -> CalendarDateTime[int, float] | CalendarDateTime[IntArray, FloatArray]:
    """Calendar date and time of day of a Julian date ``jd1 + jd2``.

    For time scales with 86 400 s per day. Arguments broadcast.
    """
    cal = _calendar(calendar)
    shape, (a, b) = flatten(jd1, jd2)
    return _calendar_result(shape, *_core.calendar_from_jd(a, b, cal.kind, cal.first_gregorian_jdn))


def _calendar_result(
    shape: tuple[int, ...],
    y: FloatArray,
    mo: FloatArray,
    d: FloatArray,
    h: FloatArray,
    mi: FloatArray,
    s: FloatArray,
) -> CalendarDateTime[Any, Any]:
    if shape == ():
        return CalendarDateTime(
            int(y[0]), int(mo[0]), int(d[0]), int(h[0]), int(mi[0]), float(s[0])
        )

    def as_int(x: FloatArray) -> IntArray:
        return x.astype(np.int64).reshape(shape)

    return CalendarDateTime(
        as_int(y), as_int(mo), as_int(d), as_int(h), as_int(mi), s.reshape(shape)
    )


@overload
def normalize_jd(jd1: float, jd2: float = 0.0) -> tuple[float, float]: ...
@overload
def normalize_jd(jd1: npt.ArrayLike, jd2: npt.ArrayLike = 0.0) -> tuple[FloatArray, FloatArray]: ...
def normalize_jd(
    jd1: npt.ArrayLike, jd2: npt.ArrayLike = 0.0
) -> tuple[float, float] | tuple[FloatArray, FloatArray]:
    """Splits ``jd1 + jd2`` into a midnight (ending in .5) and a fraction of
    the day in [0, 1), keeping full precision."""
    shape, (a, b) = flatten(jd1, jd2)
    a, b = _core.normalize_jd(a, b)
    return shaped(a, shape), shaped(b, shape)  # type: ignore[return-value]


@overload
def tdb_minus_tt(
    jd1: float,
    jd2: float = 0.0,
    *,
    ut: float = 0.0,
    elong: float = 0.0,
    u: float = 0.0,
    v: float = 0.0,
) -> float: ...
@overload
def tdb_minus_tt(
    jd1: npt.ArrayLike,
    jd2: npt.ArrayLike = 0.0,
    *,
    ut: npt.ArrayLike = 0.0,
    elong: npt.ArrayLike = 0.0,
    u: npt.ArrayLike = 0.0,
    v: npt.ArrayLike = 0.0,
) -> FloatArray: ...
def tdb_minus_tt(
    jd1: npt.ArrayLike,
    jd2: npt.ArrayLike = 0.0,
    *,
    ut: npt.ArrayLike = 0.0,
    elong: npt.ArrayLike = 0.0,
    u: npt.ArrayLike = 0.0,
    v: npt.ArrayLike = 0.0,
) -> float | FloatArray:
    """TDB - TT in seconds at the Julian date ``jd1 + jd2`` (TT or TDB).

    The full Fairhead & Bretagnon (1990) series. With the defaults it is the
    geocentric value used by :meth:`TimeScales.convert`. For an observer on
    the Earth, give ``ut`` (UT1 as a fraction of a day), ``elong`` (east
    longitude, radians), ``u`` (distance from the spin axis, km) and ``v``
    (distance north of the equatorial plane, km); the topocentric terms are
    at most about 2 microseconds.
    """
    shape, (a, b, ut_, el, u_, v_) = flatten(jd1, jd2, ut, elong, u, v)
    return shaped(_core.tdb_minus_tt(a, b, ut_, el, u_, v_), shape)


class Scale(StrEnum):
    """A time scale."""

    UTC = "utc"
    """Coordinated Universal Time."""
    TAI = "tai"
    """International Atomic Time."""
    TT = "tt"
    """Terrestrial Time: TAI + 32.184 s."""
    TDB = "tdb"
    """Barycentric Dynamical Time: TT plus a periodic term under 1.7 ms."""
    UT1 = "ut1"
    """Universal Time, following the Earth's rotation."""

    def __str__(self) -> str:
        return self.value.upper()


ScaleName: TypeAlias = Literal["utc", "tai", "tt", "tdb", "ut1"]
UtcPolicyName: TypeAlias = Literal["error", "assume_no_new_leap_seconds"]
DeltaTModelName: TypeAlias = Literal["builtin", "espenak-meeus-2006"]
DeltaTRegimeName: TypeAlias = Literal[
    "observed", "predicted", "reconstructed", "extrapolated", "user-supplied"
]
StrArray: TypeAlias = npt.NDArray[np.str_]

J = TypeVar("J", float, FloatArray)


class Time(Generic[J]):
    """An instant, or an array of instants, in one time scale.

    Held as a two-part Julian date normalised so that ``jd1`` is a midnight
    (ends in .5) and ``jd2`` is the fraction of the day, in [0, 1). For UTC
    the date is a quasi Julian date: each UTC day spans one unit, whether it
    lasts 86 399, 86 400 or 86 401 seconds.

    A ``Time`` built from scalars holds floats (``Time[float]``); one built
    from arrays holds arrays of their broadcast shape.
    """

    __slots__ = ("_jd1", "_jd2", "_scale")

    _jd1: J
    _jd2: J
    _scale: Scale

    @overload
    def __init__(
        self: Time[float], jd1: float, jd2: float = 0.0, *, scale: Scale | ScaleName
    ) -> None: ...
    @overload
    def __init__(
        self: Time[FloatArray],
        jd1: npt.ArrayLike,
        jd2: npt.ArrayLike = 0.0,
        *,
        scale: Scale | ScaleName,
    ) -> None: ...
    def __init__(
        self, jd1: npt.ArrayLike, jd2: npt.ArrayLike = 0.0, *, scale: Scale | ScaleName
    ) -> None:
        self._scale = Scale(scale)
        a, b = normalize_jd(jd1, jd2)
        self._jd1 = a  # type: ignore[assignment]
        self._jd2 = b  # type: ignore[assignment]

    @overload
    @classmethod
    def from_calendar(
        cls,
        year: int,
        month: int,
        day: int,
        hour: int = 0,
        minute: int = 0,
        second: float = 0.0,
        *,
        scale: Scale | ScaleName,
        calendar: CalendarName | Calendar = "mixed",
    ) -> Time[float]: ...
    @overload
    @classmethod
    def from_calendar(
        cls,
        year: npt.ArrayLike,
        month: npt.ArrayLike,
        day: npt.ArrayLike,
        hour: npt.ArrayLike = 0,
        minute: npt.ArrayLike = 0,
        second: npt.ArrayLike = 0.0,
        *,
        scale: Scale | ScaleName,
        calendar: CalendarName | Calendar = "mixed",
    ) -> Time[FloatArray]: ...
    @classmethod
    def from_calendar(
        cls,
        year: npt.ArrayLike,
        month: npt.ArrayLike,
        day: npt.ArrayLike,
        hour: npt.ArrayLike = 0,
        minute: npt.ArrayLike = 0,
        second: npt.ArrayLike = 0.0,
        *,
        scale: Scale | ScaleName,
        calendar: CalendarName | Calendar = "mixed",
    ) -> Time[Any]:
        """The instant of a calendar date and clock time in ``scale``, for
        the scales with 86 400 s per day (TAI, TT, TDB, UT1); see
        :func:`jd_from_calendar`. Arguments broadcast.

        UTC dates need :meth:`TimeScales.utc`, which knows the leap seconds;
        UTC is undefined before 1960, so earlier civil times are usually
        given in UT1.
        """
        s = Scale(scale)
        if s is Scale.UTC:
            raise TimeError("UTC days can have a leap second; use TimeScales.utc for UTC dates")
        jd1, jd2 = jd_from_calendar(year, month, day, hour, minute, second, calendar=calendar)
        return cls._from_normalized(jd1, jd2, s)

    @classmethod
    def _from_normalized(cls, jd1: Any, jd2: Any, scale: Scale) -> Time[Any]:
        t: Time[Any] = cls.__new__(cls)
        t._jd1, t._jd2, t._scale = jd1, jd2, scale
        return t

    @property
    def scale(self) -> Scale:
        """The time scale."""
        return self._scale

    @property
    def jd1(self) -> J:
        """The midnight part of the Julian date (ends in .5)."""
        return self._jd1

    @property
    def jd2(self) -> J:
        """The fraction of the day since ``jd1``, in [0, 1)."""
        return self._jd2

    @property
    def jd(self) -> J:
        """The Julian date as one number (loses precision: about 40 µs)."""
        return self._jd1 + self._jd2

    @property
    def mjd(self) -> J:
        """The Modified Julian Date as one number (loses some precision)."""
        return (self._jd1 - 2400000.5) + self._jd2

    @property
    def shape(self) -> tuple[int, ...]:
        """The array shape; ``()`` for a scalar time."""
        return np.shape(self._jd1)

    def __repr__(self) -> str:
        return f"Time(jd1={self._jd1!r}, jd2={self._jd2!r}, scale={self._scale.value!r})"

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Time):
            return NotImplemented
        return (
            self._scale == other._scale
            and self.shape == other.shape
            and bool(np.all(self._jd1 == other._jd1))
            and bool(np.all(self._jd2 == other._jd2))
        )

    __hash__ = None  # type: ignore[assignment]


@dataclass(frozen=True)
class ModelReport:
    """The models a :class:`TimeScales` uses."""

    leap_seconds: str
    """The leap-second table and its expiry."""
    utc_policy: str
    """The policy for UTC beyond the table."""
    tdb: str
    """The TDB - TT model."""
    ut1: str
    """The source of UT1: the ΔT model (name and version) or UT1 - UTC."""
    delta_t_policy: str
    """Whether extrapolated ΔT is allowed."""
    precession: str
    """The precession model (for sidereal time)."""
    nutation: str
    """The nutation model (for apparent sidereal time)."""


@dataclass(frozen=True)
class DeltaTTable:
    """A user-supplied ΔT table: ``seconds`` at increasing Julian epochs
    ``years`` (2000.0 + (JD(TT) - 2451545.0) / 365.25), interpolated with
    4-point Lagrange polynomials. Dates outside it raise
    :class:`DeltaTRangeError`."""

    years: npt.ArrayLike
    seconds: npt.ArrayLike
    name: str = "user"


@dataclass(frozen=True)
class EopTable:
    """A user-supplied table of UT1 - UTC (seconds) at 0h UTC on the days
    ``mjd``, for example from the IERS EOP C04 series or Bulletin A.
    Interpolated in UT1 - TAI with 4-point Lagrange polynomials; dates
    outside it raise :class:`EopRangeError`."""

    mjd: npt.ArrayLike
    ut1_minus_utc: npt.ArrayLike
    name: str = "user"


R = TypeVar("R", str, StrArray)


@dataclass(frozen=True)
class DeltaT(Generic[F, R]):
    """ΔT = TT - UT1 in seconds, and how each value was obtained."""

    seconds: F
    regime: R
    """``"observed"``, ``"predicted"``, ``"reconstructed"``,
    ``"extrapolated"`` or ``"user-supplied"``."""


class TimeScales:
    """The models and policies for converting between time scales.

    Nothing is global: each ``TimeScales`` holds its own tables and policies.

    Args:
        utc_beyond_table: what to do with UTC on or after the leap-second
            table's expiry: ``"assume_no_new_leap_seconds"`` (default) keeps
            the last TAI - UTC offset; ``"error"`` raises
            :class:`UtcRangeError`. UTC before 1960 always raises.
        leap_second_file: path to a newer IERS ``Leap_Second.dat`` to use
            instead of the built-in table.
        delta_t: the ΔT model used for UT1: ``"builtin"``
            (measurements from 1955 with USNO's predictions, the Morrison
            et al. 2021 spline from -720, documented extrapolations
            outside),
            ``"espenak-meeus-2006"``, a constant in seconds, or a
            :class:`DeltaTTable`.
        delta_t_extrapolation: use ΔT values outside the model's data
            (before -720 or after USNO's predictions for ``"builtin"``),
            reported with regime ``"extrapolated"``. Default ``True``;
            ``False`` raises :class:`DeltaTRangeError` for them.
        ut1_minus_utc: take UT1 from UT1 - UTC instead of ΔT: a constant in
            seconds, or an :class:`EopTable`.
        nutation: the nutation model for apparent sidereal time:
            ``"iau2000a"`` (default; with the IAU 2006 adjustments) or
            ``"iau2000b"`` (abridged: pole within about 1 mas of
            2000A, GAST within a few mas).
    """

    __slots__ = ("_core", "_nutation")

    def __init__(
        self,
        *,
        utc_beyond_table: UtcPolicyName = "assume_no_new_leap_seconds",
        leap_second_file: str | os.PathLike[str] | None = None,
        delta_t: DeltaTModelName | float | DeltaTTable = "builtin",
        delta_t_extrapolation: bool = True,
        ut1_minus_utc: float | EopTable | None = None,
        nutation: NutationModelName = "iau2000a",
    ) -> None:
        text = None
        if leap_second_file is not None:
            with open(leap_second_file, encoding="utf-8") as f:
                text = f.read()
        model = "builtin"
        constant = None
        table = None
        if isinstance(delta_t, DeltaTTable):
            table = (_float_list(delta_t.years), _float_list(delta_t.seconds), delta_t.name)
        elif isinstance(delta_t, str):
            model = delta_t
        else:
            constant = float(delta_t)
        dut1 = None
        eop = None
        if isinstance(ut1_minus_utc, EopTable):
            t = ut1_minus_utc
            eop = (_float_list(t.mjd), _float_list(t.ut1_minus_utc), t.name)
        elif ut1_minus_utc is not None:
            dut1 = float(ut1_minus_utc)
        self._nutation: NutationModelName = nutation
        self._core = _core.TimeScales(
            utc_beyond_table,
            text,
            model,
            constant,
            table,
            delta_t_extrapolation,
            dut1,
            eop,
            nutation,
        )

    @property
    def nutation(self) -> NutationModelName:
        """The nutation model."""
        return self._nutation

    def describe(self) -> ModelReport:
        """The names and versions of the models in use."""
        return ModelReport(**self._core.describe())

    @overload
    def utc(
        self,
        year: int,
        month: int,
        day: int,
        hour: int = 0,
        minute: int = 0,
        second: float = 0.0,
    ) -> Time[float]: ...
    @overload
    def utc(
        self,
        year: npt.ArrayLike,
        month: npt.ArrayLike,
        day: npt.ArrayLike,
        hour: npt.ArrayLike = 0,
        minute: npt.ArrayLike = 0,
        second: npt.ArrayLike = 0.0,
    ) -> Time[FloatArray]: ...
    def utc(
        self,
        year: npt.ArrayLike,
        month: npt.ArrayLike,
        day: npt.ArrayLike,
        hour: npt.ArrayLike = 0,
        minute: npt.ArrayLike = 0,
        second: npt.ArrayLike = 0.0,
    ) -> Time[Any]:
        """UTC instants from Gregorian dates and clock times.

        During a leap second, ``second`` may be in [60, 61) at 23:59.
        Arguments broadcast.
        """
        shape, (y, mo, d, h, mi, s) = flatten(year, month, day, hour, minute, second)
        a, b = self._core.utc(y, mo, d, h, mi, s)
        return Time._from_normalized(shaped(a, shape), shaped(b, shape), Scale.UTC)

    @overload
    def utc_to_calendar(self, t: Time[float]) -> CalendarDateTime[int, float]: ...
    @overload
    def utc_to_calendar(self, t: Time[FloatArray]) -> CalendarDateTime[IntArray, FloatArray]: ...
    def utc_to_calendar(self, t: Time[Any]) -> CalendarDateTime[Any, Any]:
        """Gregorian date and clock time of UTC instants (23:59:60.x during a
        leap second)."""
        if t.scale is not Scale.UTC:
            raise TimeError(f"expected a UTC time, got {t.scale}")
        shape, (a, b) = flatten(t.jd1, t.jd2)
        return _calendar_result(shape, *self._core.utc_to_calendar(a, b))

    def convert(self, t: Time[J], to: Scale | ScaleName) -> Time[J]:
        """``t`` converted to the time scale ``to``."""
        to = Scale(to)
        if to is t.scale:
            return t
        shape, (a, b) = flatten(t.jd1, t.jd2)
        a, b = self._core.convert(a, b, t.scale.value, to.value)
        return Time._from_normalized(shaped(a, shape), shaped(b, shape), to)

    @overload
    def earth_rotation_angle(self, t: Time[float]) -> float: ...
    @overload
    def earth_rotation_angle(self, t: Time[FloatArray]) -> FloatArray: ...
    def earth_rotation_angle(self, t: Time[Any]) -> Any:
        """Earth rotation angle (IAU 2000), radians in [0, 2π), at ``t``
        (any scale; converted to UT1)."""
        return self._angle(t, "era")

    @overload
    def gmst(self, t: Time[float]) -> float: ...
    @overload
    def gmst(self, t: Time[FloatArray]) -> FloatArray: ...
    def gmst(self, t: Time[Any]) -> Any:
        """Greenwich mean sidereal time (IAU 2006), radians in [0, 2π), at
        ``t`` (any scale; uses UT1 and TT)."""
        return self._angle(t, "gmst")

    @overload
    def gast(self, t: Time[float]) -> float: ...
    @overload
    def gast(self, t: Time[FloatArray]) -> FloatArray: ...
    def gast(self, t: Time[Any]) -> Any:
        """Greenwich apparent sidereal time, radians in [0, 2π), at ``t``
        (any scale): IAU 2006 precession with this object's nutation model,
        computed as ERA minus the equation of the origins."""
        return self._angle(t, "gast")

    @overload
    def equation_of_equinoxes(self, t: Time[float]) -> float: ...
    @overload
    def equation_of_equinoxes(self, t: Time[FloatArray]) -> FloatArray: ...
    def equation_of_equinoxes(self, t: Time[Any]) -> Any:
        """GAST - GMST, radians in [-π, π), at ``t`` (any scale)."""
        return self._angle(t, "ee")

    def _angle(self, t: Time[Any], kind: str) -> Any:
        shape, (a, b) = flatten(t.jd1, t.jd2)
        return shaped(self._core.angle(a, b, t.scale.value, kind), shape)

    @overload
    def delta_t(self, t: Time[float]) -> DeltaT[float, str]: ...
    @overload
    def delta_t(self, t: Time[FloatArray]) -> DeltaT[FloatArray, StrArray]: ...
    def delta_t(self, t: Time[Any]) -> DeltaT[Any, Any]:
        """ΔT = TT - UT1 at ``t`` (any scale), and how it was obtained.

        Raises :class:`DeltaTRangeError` for extrapolated values when
        ``delta_t_extrapolation=False``.
        """
        shape, (a, b) = flatten(t.jd1, t.jd2)
        seconds, codes = self._core.delta_t(a, b, t.scale.value)
        names = np.asarray(DELTA_T_REGIMES)[codes.astype(np.intp)]
        if shape == ():
            return DeltaT(float(seconds[0]), str(names[0]))
        return DeltaT(seconds.reshape(shape), names.reshape(shape))


def _float_list(values: npt.ArrayLike) -> list[float]:
    return [float(v) for v in np.asarray(values, dtype=np.float64).reshape(-1)]
