import os
from collections.abc import Sequence

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]

__version__: str

class KernelError(ValueError): ...

class SpkSegment:
    @property
    def name(self) -> str: ...
    @property
    def target(self) -> int: ...
    @property
    def center(self) -> int: ...
    @property
    def frame(self) -> int: ...
    @property
    def data_type(self) -> int: ...
    @property
    def start_et(self) -> float: ...
    @property
    def end_et(self) -> float: ...
    @property
    def supported(self) -> bool: ...

class SpkKernel:
    def __init__(self, path: str | os.PathLike[str]) -> None: ...
    @staticmethod
    def from_bytes(data: bytes) -> SpkKernel: ...
    def segments(self) -> list[SpkSegment]: ...
    def state(self, target: int, center: int, et: float) -> tuple[list[float], list[float]]:
        """Position (km) and velocity (km/s) of `target` relative to `center`
        at `et`, TDB seconds past J2000."""
    def subset(
        self,
        targets: Sequence[int] | None = None,
        start_et: float = ...,
        end_et: float = ...,
    ) -> bytes:
        """The bytes of a new kernel with only `targets` (NAIF IDs; None for
        all) and the segments chaining them to the barycentre, over
        `start_et` to `end_et` (TDB seconds past J2000). Records are copied
        unchanged."""

class TimeError(ValueError): ...
class UtcRangeError(TimeError): ...
class DeltaTRangeError(TimeError): ...
class EopRangeError(TimeError): ...

DELTA_T_REGIMES: list[str]

GREGORIAN_REFORM_JDN: int

def jd_from_calendar(
    year: FloatArray,
    month: FloatArray,
    day: FloatArray,
    hour: FloatArray,
    minute: FloatArray,
    second: FloatArray,
    calendar_kind: str,
    first_gregorian_jdn: int,
) -> tuple[FloatArray, FloatArray]: ...
def calendar_from_jd(
    jd1: FloatArray, jd2: FloatArray, calendar_kind: str, first_gregorian_jdn: int
) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray, FloatArray, FloatArray]: ...
def normalize_jd(jd1: FloatArray, jd2: FloatArray) -> tuple[FloatArray, FloatArray]: ...

class TimeScales:
    def __init__(
        self,
        utc_policy: str,
        leap_second_file_text: str | None = None,
        delta_t_model: str = "builtin",
        delta_t_constant: float | None = None,
        delta_t_table: tuple[list[float], list[float], str] | None = None,
        delta_t_extrapolation: bool = False,
        dut1: float | None = None,
        eop_table: tuple[list[float], list[float], str] | None = None,
        nutation: str = "iau2000a",
    ) -> None: ...
    def angle(self, jd1: FloatArray, jd2: FloatArray, scale_name: str, kind: str) -> FloatArray: ...
    def delta_t(
        self, jd1: FloatArray, jd2: FloatArray, scale_name: str
    ) -> tuple[FloatArray, FloatArray]: ...
    def describe(self) -> dict[str, str]: ...
    def convert(
        self, jd1: FloatArray, jd2: FloatArray, from_: str, to: str, /
    ) -> tuple[FloatArray, FloatArray]: ...
    def utc(
        self,
        year: FloatArray,
        month: FloatArray,
        day: FloatArray,
        hour: FloatArray,
        minute: FloatArray,
        second: FloatArray,
    ) -> tuple[FloatArray, FloatArray]: ...
    def utc_to_calendar(
        self, jd1: FloatArray, jd2: FloatArray
    ) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray, FloatArray, FloatArray]: ...

def tdb_minus_tt(
    jd1: FloatArray,
    jd2: FloatArray,
    ut: FloatArray,
    elong: FloatArray,
    u: FloatArray,
    v: FloatArray,
) -> FloatArray: ...
def nutation(jd1: FloatArray, jd2: FloatArray, model: str) -> tuple[FloatArray, FloatArray]: ...

StarTuple = tuple[str, float, float, float, float, float, float, float]

def spica() -> StarTuple: ...

class Ephemeris:
    def __init__(
        self, kernels: list[SpkKernel], time_scales: TimeScales, planet_center: str
    ) -> None: ...
    def describe(self) -> dict[str, str]: ...
    def barycentric_state(self, target: int, et: float) -> tuple[list[float], list[float]]: ...
    def position(
        self,
        body_name: str,
        jd1: FloatArray,
        jd2: FloatArray,
        scale_name: str,
        light_time: bool,
        deflection: bool,
        aberration: bool,
        frame_name: str,
    ) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray, FloatArray, FloatArray]: ...
    def position_from(
        self,
        body_name: str,
        jd1: FloatArray,
        jd2: FloatArray,
        scale_name: str,
        center_name: str,
        latitude: FloatArray,
        longitude: FloatArray,
        height: FloatArray,
        light_time: bool,
        deflection: bool,
        aberration: bool,
        frame_name: str,
    ) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray, FloatArray, FloatArray]: ...
    def star_position(
        self,
        star_data: StarTuple,
        jd1: FloatArray,
        jd2: FloatArray,
        scale_name: str,
        deflection: bool,
        aberration: bool,
        frame_name: str,
    ) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray, FloatArray, FloatArray]: ...
    def lunar_point(
        self, point_name: str, jd1: FloatArray, jd2: FloatArray, scale_name: str, frame_name: str
    ) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray, FloatArray, FloatArray]: ...
    def ayanamsa(
        self,
        kind: str,
        name: str,
        a: float,
        b: float,
        c: float,
        d: float,
        star_data: StarTuple | None,
        jd1: FloatArray,
        jd2: FloatArray,
        scale_name: str,
    ) -> tuple[FloatArray, FloatArray]: ...
    def houses(
        self,
        system_name: str,
        jd1: FloatArray,
        jd2: FloatArray,
        scale_name: str,
        latitude: FloatArray,
        longitude: FloatArray,
    ) -> list[FloatArray]: ...
    def horizontal(
        self,
        body_name: str,
        jd1: FloatArray,
        jd2: FloatArray,
        scale_name: str,
        latitude: FloatArray,
        longitude: FloatArray,
        height: FloatArray,
        light_time: bool,
        deflection: bool,
        aberration: bool,
    ) -> tuple[FloatArray, FloatArray, FloatArray]: ...
    def rise_transit_set(
        self,
        body_name: str,
        jd1: float,
        jd2: float,
        scale_name: str,
        latitude: float,
        longitude: float,
        height: float,
        limb: str,
        refraction: tuple[float, float] | None,
        horizon: float,
    ) -> tuple[_Event, _Event, _Event, _Event, bool, bool]: ...
    def equation_of_time(self, jd1: FloatArray, jd2: FloatArray, scale_name: str) -> FloatArray: ...

_Event = tuple[float, float] | None

def refraction(
    apparent_altitude: FloatArray, pressure_hpa: float, temperature_c: float
) -> FloatArray: ...

class HouseError(ValueError): ...

def houses_from_armc(
    armc: FloatArray, latitude: FloatArray, obliquity: FloatArray, system_name: str
) -> list[FloatArray]: ...
