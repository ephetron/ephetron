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
from enum import Enum
from typing import Any, Generic, Literal, TypeAlias, TypeVar, overload

import numpy as np
import numpy.typing as npt

from ephetron import _core
from ephetron._array import FloatArray, IntArray, flatten, shaped
from ephetron._core import GREGORIAN_REFORM_JDN, TimeError, UtcRangeError

__all__ = [
    "GREGORIAN_REFORM_JDN",
    "Calendar",
    "CalendarDateTime",
    "CalendarName",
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


class Scale(str, Enum):
    """A time scale."""

    UTC = "utc"
    """Coordinated Universal Time."""
    TAI = "tai"
    """International Atomic Time."""
    TT = "tt"
    """Terrestrial Time: TAI + 32.184 s."""
    TDB = "tdb"
    """Barycentric Dynamical Time: TT plus a periodic term under 1.7 ms."""

    def __str__(self) -> str:
        return self.value.upper()


ScaleName: TypeAlias = Literal["utc", "tai", "tt", "tdb"]
UtcPolicyName: TypeAlias = Literal["error", "assume_no_new_leap_seconds"]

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


class TimeScales:
    """The models and policies for converting between time scales.

    Nothing is global: each ``TimeScales`` holds its own tables and policies.

    Args:
        utc_beyond_table: what to do with UTC on or after the leap-second
            table's expiry: ``"error"`` (default) raises
            :class:`UtcRangeError`; ``"assume_no_new_leap_seconds"`` keeps
            the last TAI - UTC offset. UTC before 1960 always raises.
        leap_second_file: path to a newer IERS ``Leap_Second.dat`` to use
            instead of the built-in table.
    """

    __slots__ = ("_core",)

    def __init__(
        self,
        *,
        utc_beyond_table: UtcPolicyName = "error",
        leap_second_file: str | os.PathLike[str] | None = None,
    ) -> None:
        text = None
        if leap_second_file is not None:
            with open(leap_second_file, encoding="utf-8") as f:
                text = f.read()
        self._core = _core.TimeScales(utc_beyond_table, text)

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
