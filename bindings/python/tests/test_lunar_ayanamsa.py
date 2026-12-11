"""Lunar nodes and apogee, and ayanamsas."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

import erfa
import numpy as np
import pytest
from ephetron import Ephemeris, Star, Time
from ephetron.ephemeris import (
    FrameName,
    LinearAyanamsa,
    PrecessingAyanamsa,
    QuadraticAyanamsa,
    StarAyanamsa,
)
from jplephem.spk import SPK

AS = np.radians(1 / 3600)
J2000 = 2451545.0
AU_KM = 149597870.7
GM_EARTH_MOON = 403503.235625  # km³/s², DE440


@pytest.fixture(scope="module")
def eph(de440s: Path) -> Ephemeris:
    return Ephemeris(de440s)


def wrap(x: float) -> float:
    return float((x + np.pi) % (2 * np.pi) - np.pi)


def tdb_centuries(eph: Ephemeris, t: Time[float]) -> float:
    tdb = eph.time_scales.convert(t, "tdb")
    return ((tdb.jd1 - J2000) + tdb.jd2) / 36525.0


def bisect(f: Callable[[float], float], a: float, b: float) -> float:
    fa = f(a)
    for _ in range(60):
        m = 0.5 * (a + b)
        fm = f(m)
        if (fm < 0) == (fa < 0):
            a, fa = m, fm
        else:
            b = m
    return 0.5 * (a + b)


# --- Mean elements -----------------------------------------------------------


MEAN_INCLINATION = np.radians(5.1453)


def reduced_apogee(node: float, perigee: float) -> tuple[float, float]:
    """The mean apogee (perigee + 180°, measured to the node along the
    ecliptic and then along the mean orbit) reduced to the ecliptic, by
    spherical trigonometry on the unit vector."""
    u = perigee + np.pi - node
    x, y, z = np.cos(u), np.sin(u) * np.cos(MEAN_INCLINATION), np.sin(u) * np.sin(MEAN_INCLINATION)
    lon = node + np.arctan2(y, x)
    return float(lon), float(np.arcsin(z))


def test_mean_node_and_perigee_match_iers_arguments(eph: Ephemeris) -> None:
    """Mean node Ω and mean perigee F + Ω - l, as ERFA's IERS 2003
    fundamental arguments (Simon et al. 1994); the mean apogee is the point
    of the mean orbit opposite the perigee, reduced to the ecliptic."""
    for jd in (2415020.5, 2451545.0, 2460310.5, 2488069.5):
        t = Time(jd, scale="tt")
        tc = tdb_centuries(eph, t)
        node = eph.lunar_point("mean-node", t, frame="mean-ecliptic-of-date")
        assert abs(wrap(node.longitude - erfa.faom03(tc))) <= 1e-12
        assert node.latitude == 0.0 and np.isnan(node.distance)
        apogee = eph.lunar_point("mean-apogee", t, frame="mean-ecliptic-of-date")
        perigee = erfa.faf03(tc) + erfa.faom03(tc) - erfa.fal03(tc)
        lon, lat = reduced_apogee(erfa.faom03(tc), perigee)
        assert abs(wrap(apogee.longitude - lon)) <= 1e-12
        assert abs(apogee.latitude - lat) <= 1e-12
        assert np.isnan(apogee.distance)


def test_mean_apogee_lies_in_the_mean_orbit(eph: Ephemeris) -> None:
    """Over three years (one cycle of 2F - 2l) the latitude reaches ±i and
    the longitude departs from perigee + 180° by up to tan²(i/2) = 416.4″."""
    jd = np.linspace(2451545.0, 2451545.0 + 1100.0, 2201)
    t = Time(jd, scale="tt")
    tc = (jd - 2451545.0) / 36525.0
    apogee = eph.lunar_point("mean-apogee", t, frame="mean-ecliptic-of-date")
    broken = erfa.faf03(tc) + erfa.faom03(tc) - erfa.fal03(tc) + np.pi
    d = np.abs((apogee.longitude - broken + np.pi) % (2 * np.pi) - np.pi) / AS
    assert 416.0 < d.max() < 417.0
    lat = np.abs(apogee.latitude)
    assert abs(lat.max() - MEAN_INCLINATION) < 1e-5


def test_mean_elements_against_meeus(eph: Ephemeris) -> None:
    """Against the ELP-2000/82 expressions in Meeus, *Astronomical
    Algorithms* (2nd ed.), ch. 47, 1900-2100. The two theories differ by
    0.03″ + 0.1″/century (node) and 0.01″ + 0.34″/century (perigee)."""
    for jd in (2415020.5, 2433282.5, 2451545.0, 2469807.5, 2488069.5):
        t = Time(jd, scale="tt")
        tc = tdb_centuries(eph, t)
        om = np.radians(
            125.0445479 - 1934.1362891 * tc + 0.0020754 * tc**2 + tc**3 / 467441 - tc**4 / 60616000
        )
        peri = np.radians(
            83.3532465 + 4069.0137287 * tc - 0.0103200 * tc**2 - tc**3 / 80053 + tc**4 / 18999000
        )
        node = eph.lunar_point("mean-node", t, frame="mean-ecliptic-of-date").longitude
        apogee = eph.lunar_point("mean-apogee", t, frame="mean-ecliptic-of-date").longitude
        assert abs(wrap(node - om)) <= (0.03 + 0.1 * abs(tc)) * AS + 0.01 * AS
        lon, _ = reduced_apogee(om, peri)
        assert abs(wrap(apogee - lon)) <= (0.01 + 0.34 * abs(tc)) * AS + 0.02 * AS


def test_true_frame_adds_nutation_in_longitude(eph: Ephemeris) -> None:
    t = Time(2460310.5, scale="tt")
    dpsi, _ = erfa.nut06a(t.jd1, t.jd2)
    for point in ("mean-node", "true-node", "mean-apogee", "osculating-apogee"):
        mean = eph.lunar_point(point, t, frame="mean-ecliptic-of-date")
        true = eph.lunar_point(point, t)
        assert abs(wrap(true.longitude - mean.longitude - dpsi)) <= 1e-12, point


def test_lunar_points_need_an_ecliptic_frame(eph: Ephemeris) -> None:
    with pytest.raises(ValueError, match="ecliptic of date"):
        eph.lunar_point("mean-node", Time(2451545.0, scale="tt"), frame="icrf")


# --- Osculating elements -----------------------------------------------------


def test_moon_is_on_the_true_node_when_it_crosses_the_ecliptic(eph: Ephemeris) -> None:
    """The Moon lies in its osculating plane, so when its geometric latitude
    is zero it is on the line of nodes: at the ascending crossing its
    longitude is the true node's."""
    frame: FrameName = "mean-ecliptic-of-date"

    def lat(jd: float) -> float:
        p = eph.position("moon", Time(jd, scale="tt"), frame=frame, corrections="geometric")
        return p.latitude

    start = 2460310.5
    found = 0
    jd = start
    while found < 3:
        a, b = jd, jd + 0.5
        if lat(a) < 0 <= lat(b):
            cross = bisect(lat, a, b)
            t = Time(cross, scale="tt")
            moon = eph.position("moon", t, frame=frame, corrections="geometric")
            node = eph.lunar_point("true-node", t, frame=frame)
            assert abs(wrap(moon.longitude - node.longitude)) <= 1e-9
            found += 1
        jd = b


def test_moon_is_at_the_osculating_apogee_when_distance_is_greatest(eph: Ephemeris) -> None:
    """When r·v = 0 the Moon is at an apsis of its osculating orbit: near a
    distance maximum, the osculating apogee is where the Moon is."""
    frame: FrameName = "mean-ecliptic-of-date"

    def rate(jd: float) -> float:
        p = eph.position("moon", Time(jd, scale="tt"), frame=frame, corrections="geometric")
        return p.distance_speed

    jd = 2460310.5
    found = 0
    while found < 2:
        a, b = jd, jd + 0.5
        if rate(a) > 0 >= rate(b):
            apsis = bisect(rate, a, b)
            t = Time(apsis, scale="tt")
            moon = eph.position("moon", t, frame=frame, corrections="geometric")
            apogee = eph.lunar_point("osculating-apogee", t, frame=frame)
            assert abs(wrap(moon.longitude - apogee.longitude)) <= 1e-8
            assert abs(moon.latitude - apogee.latitude) <= 1e-8
            assert abs(moon.distance - apogee.distance) * AU_KM <= 1e-3
            found += 1
        jd = b


def test_osculating_points_match_an_independent_computation(eph: Ephemeris, de440s: Path) -> None:
    rng = np.random.default_rng(7)
    with SPK.open(str(de440s)) as k:
        for jd in rng.uniform(2400000.5, 2500000.5, size=10):
            t = Time(jd, scale="tt")
            tdb = eph.time_scales.convert(t, "tdb")
            rm, vm = k[3, 301].compute_and_differentiate(tdb.jd1, tdb.jd2)
            re, ve = k[3, 399].compute_and_differentiate(tdb.jd1, tdb.jd2)
            m = erfa.ecm06(t.jd1, t.jd2)
            r = m @ (rm - re)  # km
            v = m @ (vm - ve) / 86400  # km/s
            h = np.cross(r, v)
            node = np.arctan2(h[0], -h[1])
            ecc = np.cross(v, h) / GM_EARTH_MOON - r / np.linalg.norm(r)
            apo = -ecc
            ours = eph.lunar_point("true-node", t, frame="mean-ecliptic-of-date")
            assert abs(wrap(ours.longitude - node)) <= 1e-10
            ours = eph.lunar_point("osculating-apogee", t, frame="mean-ecliptic-of-date")
            assert abs(wrap(ours.longitude - np.arctan2(apo[1], apo[0]))) <= 1e-9
            lat = np.arctan2(apo[2], np.hypot(apo[0], apo[1]))
            assert abs(ours.latitude - lat) <= 1e-9


def test_true_node_stays_near_the_mean_node(eph: Ephemeris) -> None:
    """The true node oscillates about the mean node with an amplitude of
    about 1.6°, mainly with half the period of the Sun's passage past the
    node (173 days)."""
    jd = np.arange(2460310.5, 2460310.5 + 400, 2.0)
    t = Time(jd, scale="tt")
    mean = eph.lunar_point("mean-node", t)
    true = eph.lunar_point("true-node", t)
    d = (true.longitude - mean.longitude + np.pi) % (2 * np.pi) - np.pi
    assert 1.0 < np.degrees(np.abs(d).max()) < 2.0


# --- Ayanamsas ---------------------------------------------------------------


def test_general_precession_matches_erfa(eph: Ephemeris) -> None:
    """A precessing user ayanamsa with value 0 at J2000 is p_A, as ERFA's
    eraP06e."""
    ay = PrecessingAyanamsa(epoch_jd=J2000, value=0.0)
    for jd in (2415020.5, 2460310.5, 2488069.5):
        t = Time(jd, scale="tt")
        pa = erfa.p06e(t.jd1, t.jd2)[12]
        assert abs(eph.ayanamsa(ay, t).mean - pa) <= 1e-14


@pytest.mark.parametrize(
    ("name", "epoch_jd", "dms"),
    [
        ("fagan-bradley", 2433282.42345905, (24, 2, 31.36)),
        ("krishnamurti", 1827426.5, (0, 0, 0.0)),
        ("new-kp", 2415124.5, (22, 22, 30.0)),
    ],
)
def test_precessing_ayanamsas_at_their_epoch(
    eph: Ephemeris, name: Any, epoch_jd: float, dms: tuple[int, int, float]
) -> None:
    value = np.radians(dms[0] + dms[1] / 60 + dms[2] / 3600)
    v = eph.ayanamsa(name, Time(epoch_jd, scale="tt"))
    assert abs(v.mean - value) <= 1e-12


def test_lahiri_is_true_at_its_epoch(eph: Ephemeris) -> None:
    """23°15'00.658" from the true equinox on 1956-03-21 0h TT; the mean value
    is that less the nutation in longitude (IAU 2000A with the IAU 2006
    adjustments, as ERFA's nut06a)."""
    jd = 2435553.5
    v = eph.ayanamsa("lahiri", Time(jd, scale="tt"))
    value = np.radians(23.25 + 0.658 / 3600)
    dpsi, _ = erfa.nut06a(jd, 0.0)
    assert abs(v.true_equinox - value) <= 1e-12
    assert abs(v.mean - (value - dpsi)) <= 1e-12
    same = PrecessingAyanamsa(epoch_jd=jd, value=value, equinox="true")
    for when in (2415020.5, 2451545.0, 2488069.5):
        t = Time(when, scale="tt")
        assert eph.ayanamsa(same, t) == eph.ayanamsa("lahiri", t)
    with pytest.raises(ValueError, match="equinox"):
        eph.ayanamsa(PrecessingAyanamsa(jd, value, equinox="apparent"), t)  # type: ignore[arg-type]


def test_linear_ayanamsas(eph: Ephemeris) -> None:
    """Raman's own worked example: 1935 gives (1935 - 397) * 50 1/3" =
    21°30'12.7"; Yukteshwar gives 20°54'36" at the 1894 vernal equinox by
    definition."""

    def at_year(year: float) -> Time[float]:
        return Time(J2000 + (year - 2000.0) * 365.25, scale="tt")

    raman = eph.ayanamsa("raman", at_year(1935.0)).mean
    assert abs(raman - 1538 * (50 + 1 / 3) * AS) <= 1e-9
    equinox = Time(2412908.1245, scale="tt")
    sun = eph.position("sun", equinox, frame="true-ecliptic-of-date").longitude
    assert abs(wrap(sun)) <= 0.5 * AS
    yuk = eph.ayanamsa("yukteshwar", equinox).mean
    assert abs(yuk - np.radians(20 + 54 / 60 + 36 / 3600)) <= 1e-9
    user = LinearAyanamsa(zero_year=1000.0, rate=50 * AS)
    assert abs(eph.ayanamsa(user, at_year(2000.0)).mean - 50000 * AS) <= 1e-9


def test_kp_ayanamsas(eph: Ephemeris) -> None:
    """New KP against its year-book value for 2000-01-01 (23°46'01", to the
    second); KP (zero in 291 with IAU 2006 precession) within a minute of
    New KP in 1900 and 2000."""
    jan_2000 = Time(2451544.5, scale="tt")
    new = eph.ayanamsa("new-kp", jan_2000).mean
    assert abs(new - np.radians(23 + 46 / 60 + 1 / 3600)) <= 1.0 * AS
    for jd in (2415020.5, 2451544.5):
        t = Time(jd, scale="tt")
        diff = eph.ayanamsa("krishnamurti", t).mean - eph.ayanamsa("new-kp", t).mean
        assert abs(diff) <= 60 * AS


def test_quadratic_ayanamsa_reproduces_new_kp(eph: Ephemeris) -> None:
    new_kp = QuadraticAyanamsa(
        epoch_jd=2415124.5,
        value=np.radians(22 + 22 / 60 + 30 / 3600),
        rate=50.2388475 * AS,
        acceleration=0.000111 * AS,
        name="my-kp",
    )
    t = Time(np.array([2415124.5, 2451544.5, 2488069.5]), scale="tt")
    np.testing.assert_allclose(
        eph.ayanamsa(new_kp, t).mean, eph.ayanamsa("new-kp", t).mean, rtol=0, atol=1e-15
    )


def test_true_chitra_puts_spica_at_180(eph: Ephemeris) -> None:
    spica = Star.spica()
    for jd in (2415020.5, 2451545.0, 2460310.5):
        t = Time(jd, scale="tt")
        p = eph.star_position(spica, t)
        v = eph.ayanamsa("true-chitra", t)
        assert abs(wrap(p.longitude - v.true_equinox - np.pi)) <= 1e-12
        dpsi, _ = erfa.nut06a(t.jd1, t.jd2)
        assert abs(v.true_equinox - v.mean - dpsi) <= 1e-12
    star = StarAyanamsa(star=spica, longitude=np.pi)
    t = Time(2460310.5, scale="tt")
    assert eph.ayanamsa(star, t) == eph.ayanamsa("true-chitra", t)


def test_lahiri_is_close_to_true_chitra(eph: Ephemeris) -> None:
    """Lahiri was chosen to put Spica near 180°; its fixed rate and the
    catalogue have since moved Spica by about a minute of arc."""
    for jd in (2435553.5, 2460310.5):
        t = Time(jd, scale="tt")
        d = eph.ayanamsa("lahiri", t).mean - eph.ayanamsa("true-chitra", t).mean
        assert abs(d) < 120 * AS


def test_callable_ayanamsa(eph: Ephemeris) -> None:
    t = Time(np.array([2451545.0, 2460310.5]), scale="tt")
    v = eph.ayanamsa(lambda tt: np.full(tt.shape, 0.4), t)
    dpsi, _ = erfa.nut06a(t.jd1, t.jd2)
    np.testing.assert_allclose(v.mean, 0.4)
    np.testing.assert_allclose(v.true_equinox - 0.4, dpsi, atol=1e-15)


def test_sidereal_position(eph: Ephemeris) -> None:
    t = Time(2460310.5, scale="tt")
    p = eph.position("sun", t)
    s = eph.sidereal_position("sun", t, ayanamsa="lahiri")
    ay = eph.ayanamsa("lahiri", t).true_equinox
    assert abs(wrap(s.longitude - (p.longitude - ay))) <= 1e-15
    # The speed loses the true-equinox ayanamsa's rate: about 50″ a year
    # plus the rate of the nutation in longitude (which has terms of 5 to
    # 14 days, so the step is short).
    h = 0.01
    before = eph.ayanamsa("lahiri", Time(t.jd1, t.jd2 - h, scale="tt")).true_equinox
    after = eph.ayanamsa("lahiri", Time(t.jd1, t.jd2 + h, scale="tt")).true_equinox
    rate = (after - before) / (2 * h)
    assert abs((p.longitude_speed - s.longitude_speed) - rate) <= 1e-10
    assert s.latitude == p.latitude
