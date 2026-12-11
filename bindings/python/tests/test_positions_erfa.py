"""Positions cross-checked against an independent implementation of the same
models: jplephem for the kernel, pyerfa for deflection, aberration,
precession-nutation and star astrometry (L-D9).

The two implementations share the formulas (ERFA) but not the code, the
kernel reader, the light-time iteration or the frame construction, so
agreement at the microarcsecond level checks the whole chain.
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import Any, cast

import erfa
import numpy as np
import pytest
from ephetron import Ephemeris, Star, Time
from ephetron.ephemeris import BodyName, FrameName
from jplephem.spk import SPK

J2000 = 2451545.0
AU_KM = 149597870.7
C_KM_S = 299792.458
AULT = AU_KM / C_KM_S  # light time for 1 au, seconds
DAY = 86400.0
# 1 microarcsecond. Both sides evaluate the same formulas in double
# precision; the remaining differences come from the order of operations
# (a few ulp of 1 radian, ~1e-15) and jplephem's time argument in days,
# which rounds to ~4e-5 s near JD 2.5 million. At 1 km/s relative speed
# that is 4 cm: up to 1e-10 rad (20 µas) at the Moon's distance, below
# 1 µas for the planets.
UAS = np.radians(1e-6 / 3600)
MOON_TOL = 20 * UAS
FRAMES: list[FrameName] = [
    "icrf",
    "mean-equator-of-date",
    "true-equator-of-date",
    "mean-ecliptic-of-date",
    "true-ecliptic-of-date",
]
CHAINS = {
    "sun": [(0, 10)],
    "moon": [(0, 3), (3, 301)],
    "mercury": [(0, 1), (1, 199)],
    "venus": [(0, 2), (2, 299)],
    "mars": [(0, 4)],
    "jupiter": [(0, 5)],
    "saturn": [(0, 6)],
    "uranus": [(0, 7)],
    "neptune": [(0, 8)],
    "pluto": [(0, 9)],
    "earth": [(0, 3), (3, 399)],
}

Vec = np.ndarray[Any, np.dtype[np.float64]]


class Reference:
    """The apparent-place chain written with jplephem and pyerfa."""

    def __init__(self, kernel: SPK) -> None:
        self.k = kernel

    def bary(self, body: str, tdb1: float, tdb2: float) -> tuple[Vec, Vec]:
        """Barycentric position (au) and velocity (au/day)."""
        pos = np.zeros(3)
        vel = np.zeros(3)
        for c, t in CHAINS[body]:
            p, v = self.k[c, t].compute_and_differentiate(tdb1, tdb2)
            pos += p
            vel += v
        return pos / AU_KM, vel / AU_KM

    def gcrs(self, body: str, tdb1: float, tdb2: float) -> Vec:
        eb, ev = self.bary("earth", tdb1, tdb2)
        sb, _ = self.bary("sun", tdb1, tdb2)
        tau = 0.0
        tb, _ = self.bary(body, tdb1, tdb2)
        for _ in range(10):
            new = float(np.linalg.norm(tb - eb)) * AULT
            done = abs(new - tau) < 1e-10
            tau = new
            tb, _ = self.bary(body, tdb1, tdb2 - tau / DAY)
            if done:
                break
        p = tb - eb
        dist = float(np.linalg.norm(p))
        pn = p / dist
        e = eb - sb
        em = float(np.linalg.norm(e))
        if body != "sun":
            s_then, _ = self.bary("sun", tdb1, tdb2 - tau / DAY)
            q = tb - s_then
            pn = erfa.ld(1.0, pn, q / np.linalg.norm(q), e / em, em, 1e-6 / max(em * em, 1.0))
        v = ev * AULT / DAY
        pn = erfa.ab(pn, v, em, np.sqrt(1.0 - v @ v))
        return np.asarray(pn * dist)

    @staticmethod
    def matrix(frame: str, tt1: float, tt2: float) -> Vec:
        if frame == "icrf":
            return np.eye(3)
        if frame == "mean-equator-of-date":
            return np.asarray(erfa.pmat06(tt1, tt2))
        if frame == "true-equator-of-date":
            return np.asarray(erfa.pnm06a(tt1, tt2))
        if frame == "mean-ecliptic-of-date":
            return np.asarray(erfa.ecm06(tt1, tt2))
        _, deps = erfa.nut06a(tt1, tt2)
        return np.asarray(erfa.rx(erfa.obl06(tt1, tt2) + deps, erfa.pnm06a(tt1, tt2)))


@contextmanager
def reference(path: Path) -> Iterator[Reference]:
    with SPK.open(str(path)) as k:
        yield Reference(k)


def angle(a: Vec, b: Vec) -> float:
    return float(np.arctan2(np.linalg.norm(np.cross(a, b)), a @ b))


def unit_vector(lon: float, lat: float) -> Vec:
    return np.array([np.cos(lon) * np.cos(lat), np.sin(lon) * np.cos(lat), np.sin(lat)])


@pytest.fixture(scope="module")
def eph(de440s: Path) -> Ephemeris:
    return Ephemeris(de440s)


@pytest.mark.parametrize("frame", FRAMES)
def test_apparent_positions_match_erfa(eph: Ephemeris, de440s: Path, frame: FrameName) -> None:
    rng = np.random.default_rng(20261211)
    # TT dates across the DE440s span, 1850-2149.
    jds = rng.uniform(2396758.5, 2506000.5, size=12)
    ts = eph.time_scales
    with reference(de440s) as ref:
        for jd in jds:
            t = Time(jd, scale="tt")
            tdb = ts.convert(t, "tdb")
            m = ref.matrix(frame, t.jd1, t.jd2)
            for body in CHAINS:
                if body == "earth":
                    continue
                v = m @ ref.gcrs(body, tdb.jd1, tdb.jd2)
                p = eph.position(cast(BodyName, body), t, frame=frame)
                ours = unit_vector(p.longitude, p.latitude)
                tol = MOON_TOL if body == "moon" else UAS
                assert angle(ours, v / np.linalg.norm(v)) <= tol, (body, jd)
                assert abs(p.distance - np.linalg.norm(v)) * AU_KM <= 1e-3


def test_speeds_are_derivatives(eph: Ephemeris) -> None:
    """Speeds against wider central differences of the positions. The
    truncation error of a ±0.01 day difference is below 3e-8 rad/day for
    the Moon (largest third derivative of its longitude ~1.4e-3 rad/day³),
    and below 2e-8 au/day for distances (Mercury near inferior conjunction)."""
    h = 0.01
    for jd in (2451545.0, 2460310.5, 2470000.25):
        t = Time(jd, scale="tt")
        tm, tp = Time(jd - h, scale="tt"), Time(jd + h, scale="tt")
        for body in ("sun", "moon", "mercury", "mars", "pluto"):
            p = eph.position(body, t)
            a, b = eph.position(body, tm), eph.position(body, tp)
            dlon = (b.longitude - a.longitude + np.pi) % (2 * np.pi) - np.pi
            assert abs(p.longitude_speed - dlon / (2 * h)) <= 3e-8, body
            assert abs(p.latitude_speed - (b.latitude - a.latitude) / (2 * h)) <= 3e-8
            assert abs(p.distance_speed - (b.distance - a.distance) / (2 * h)) <= 2e-8


def test_array_times_match_scalars(eph: Ephemeris) -> None:
    jd = np.array([[2451545.0, 2455000.5], [2460000.25, 2465000.75]])
    t = Time(jd, scale="tt")
    p = eph.position("moon", t)
    assert p.longitude.shape == (2, 2)
    for idx in np.ndindex(jd.shape):
        q = eph.position("moon", Time(float(jd[idx]), scale="tt"))
        assert p.longitude[idx] == q.longitude
        assert p.distance_speed[idx] == q.distance_speed


def test_spica_matches_erfa_cio_based_chain(eph: Ephemeris, de440s: Path) -> None:
    """Spica's apparent place against ERFA's star pipeline (eraApci +
    eraAtciq), which works in the CIO-based system; its right ascension is
    turned to the equinox with the equation of the origins (eraEo06a)."""
    star = Star.spica()
    ts = eph.time_scales
    with reference(de440s) as ref:
        for jd in (2396758.5, 2433282.5, 2451545.0, 2460310.5, 2488069.5):
            t = Time(jd, scale="tt")
            tdb = ts.convert(t, "tdb")
            eb, ev = ref.bary("earth", tdb.jd1, tdb.jd2)
            sb, _ = ref.bary("sun", tdb.jd1, tdb.jd2)
            x, y = erfa.bpn2xy(erfa.pnm06a(t.jd1, t.jd2))
            s = erfa.s06(t.jd1, t.jd2, x, y)
            ebpv = np.array((eb, ev), dtype=erfa.dt_pv)
            astrom = erfa.apci(tdb.jd1, tdb.jd2, ebpv, eb - sb, x, y, s)
            # ERFA assumes catalogue positions at J2000; this one is at J1991.25.
            astrom["pmt"] = ((tdb.jd1 - star.epoch_jd) + tdb.jd2) / 365.25
            ri, di = erfa.atciq(
                star.ra,
                star.dec,
                star.pm_ra_cos_dec / np.cos(star.dec),
                star.pm_dec,
                star.parallax,
                star.radial_velocity,
                astrom,
            )
            ra = ri - erfa.eo06a(t.jd1, t.jd2)
            p = eph.star_position(star, t, frame="true-equator-of-date")
            assert angle(unit_vector(p.longitude, p.latitude), unit_vector(ra, di)) <= UAS, jd


def test_spica_catalogue_place() -> None:
    star = Star.spica()
    assert np.degrees(star.ra) == pytest.approx(201.29835228, abs=1e-12)
    assert np.degrees(star.dec) == pytest.approx(-11.16124494, abs=1e-12)
    assert star.parallax == pytest.approx(13.06e-3)


def test_spica_without_corrections_is_the_catalogue_direction(eph: Ephemeris) -> None:
    """At the catalogue epoch, with no deflection or aberration, the place is
    the catalogue position shifted only by parallax (at most 13 mas) and
    the Rømer delay in the proper motion (microarcseconds)."""
    star = Star.spica()
    t = Time(star.epoch_jd, scale="tdb")
    p = eph.star_position(star, t, frame="icrf", corrections="astrometric")
    sep = angle(unit_vector(p.longitude, p.latitude), unit_vector(star.ra, star.dec))
    assert sep <= star.parallax * np.radians(1 / 3600) * 1.01
