"""Calendars, Julian dates and time scales.

Julian dates are held in two parts, ``jd1 + jd2``, as returned by
:func:`jd_from_calendar`: ``jd1`` is the Julian date of a midnight (it ends
in .5) and ``jd2`` is the fraction of the day, in [0, 1). This keeps the
full precision of a double (about 10 ps) for the time of day.

Years use astronomical numbering: year 0 is 1 BC, year -1 is 2 BC.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Generic, Literal, TypeAlias, TypeVar, overload

import numpy as np
import numpy.typing as npt

from ephetron import _core
from ephetron._array import FloatArray, IntArray, flatten, shaped
from ephetron._core import GREGORIAN_REFORM_JDN, TimeError

__all__ = [
    "GREGORIAN_REFORM_JDN",
    "Calendar",
    "CalendarDateTime",
    "CalendarName",
    "TimeError",
    "calendar_from_jd",
    "jd_from_calendar",
    "normalize_jd",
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
    y, mo, d, h, mi, s = _core.calendar_from_jd(a, b, cal.kind, cal.first_gregorian_jdn)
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
