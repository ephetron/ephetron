"""Cross-checks the Rust SPK reader against jplephem, an independent reader."""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path

import ephetron
import numpy as np
import numpy.typing as npt
import pytest
from jplephem.spk import SPK

J2000 = 2451545.0
DAY = 86400.0


def test_segments_match_jplephem(de440s: Path) -> None:
    ours = ephetron.SpkKernel(de440s).segments()
    with SPK.open(str(de440s)) as theirs:
        ref = theirs.segments
        assert len(ours) == len(ref)
        for a, b in zip(ours, ref, strict=True):
            assert (a.target, a.center, a.frame, a.data_type) == (
                b.target,
                b.center,
                b.frame,
                b.data_type,
            )
            assert a.start_et == b.start_second
            assert a.end_et == b.end_second
            assert a.supported


def test_states_match_jplephem(de440s: Path) -> None:
    kernel = ephetron.SpkKernel(de440s)
    rng = np.random.default_rng(20261211)
    with SPK.open(str(de440s)) as theirs:
        for seg in theirs.segments:
            # Random times, plus both ends of the segment.
            ets = rng.uniform(seg.start_second, seg.end_second, size=200)
            ets = np.concatenate([[seg.start_second, seg.end_second], ets])
            for et in ets:
                pos, vel = kernel.state(seg.target, seg.center, float(et))
                ref_pos, ref_vel = seg.compute_and_differentiate(J2000, et / DAY)
                # jplephem converts times to days, which costs it up to a few
                # centimetres; test_states_match_exact_arithmetic checks our
                # own accuracy tightly.
                np.testing.assert_allclose(pos, ref_pos, rtol=0, atol=1e-4)
                np.testing.assert_allclose(vel, ref_vel / DAY, rtol=0, atol=1e-10)


def _exact_position(record: npt.NDArray[np.float64], et: float) -> list[Fraction]:
    """Chebyshev sum in exact rational arithmetic for one type 2 record."""
    mid, radius = Fraction(record[0]), Fraction(record[1])
    s = (Fraction(et) - mid) / radius
    n = (len(record) - 2) // 3
    out = []
    for c in range(3):
        cs = [Fraction(x) for x in record[2 + c * n : 2 + (c + 1) * n]]
        t_prev, t = Fraction(1), s
        total = cs[0] + cs[1] * s
        for k in range(2, n):
            t_prev, t = t, 2 * s * t - t_prev
            total += cs[k] * t
        out.append(total)
    return out


def test_states_match_exact_arithmetic(de440s: Path) -> None:
    kernel = ephetron.SpkKernel(de440s)
    rng = np.random.default_rng(7)
    with SPK.open(str(de440s)) as theirs:
        for seg in theirs.segments:
            raw = seg.daf.read_array(seg.start_i, seg.end_i)
            init, interval = float(raw[-4]), float(raw[-3])
            rsize, nrec = int(raw[-2]), int(raw[-1])
            for et in rng.uniform(seg.start_second, seg.end_second, size=10):
                index = min(int((et - init) // interval), nrec - 1)
                record = raw[index * rsize : (index + 1) * rsize]
                exact = _exact_position(record, float(et))
                pos, _ = kernel.state(seg.target, seg.center, float(et))
                for ours, ref in zip(pos, exact, strict=True):
                    # Rounding error stays under 1 mm (about 1e-16 relative
                    # at Pluto distances, the limit of double precision).
                    assert abs(Fraction(ours) - ref) < Fraction(1, 10**6)


def test_out_of_range_and_missing_pair(de440s: Path) -> None:
    kernel = ephetron.SpkKernel(de440s)
    seg = kernel.segments()[0]
    with pytest.raises(ephetron.KernelError, match="outside"):
        kernel.state(seg.target, seg.center, seg.end_et + 1e6)
    with pytest.raises(ephetron.KernelError, match="no segment"):
        kernel.state(12345, 0, 0.0)


def test_from_bytes_matches_file(de440s: Path) -> None:
    a = ephetron.SpkKernel(de440s)
    b = ephetron.SpkKernel.from_bytes(de440s.read_bytes())
    assert a.state(301, 3, 1e8) == b.state(301, 3, 1e8)


def test_rejects_non_kernel(tmp_path: Path) -> None:
    bad = tmp_path / "bad.bsp"
    bad.write_bytes(b"not a kernel" * 200)
    with pytest.raises(ephetron.KernelError, match="not a DAF"):
        ephetron.SpkKernel(bad)
    with pytest.raises(OSError):
        ephetron.SpkKernel(tmp_path / "missing.bsp")


def test_subset_is_read_identically_by_jplephem(de440s: Path, tmp_path: Path) -> None:
    """The subset is a valid SPK for an independent reader, and evaluates to
    the same states as the full kernel within rounding. (jplephem takes the
    Chebyshev argument from the time since the segment's start, which the
    subset moves, so its results change in the last bits; Ephetron takes it
    from each record's midpoint and gives identical results, see
    test_subset_positions_equal_full.)"""
    from ephetron.time import Time

    start = Time.from_calendar(1950, 1, 1, scale="tdb")
    end = Time.from_calendar(2050, 1, 1, scale="tdb")
    path = ephetron.kernels.subset(
        de440s, tmp_path / "web.bsp", bodies=["sun", "moon"], start=start, end=end
    )
    lo, hi = (2433282.5 - J2000) * DAY, (2469807.5 - J2000) * DAY
    rng = np.random.default_rng(1950)
    times = np.concatenate([rng.uniform(lo, hi, 200), [lo, hi]])
    with SPK.open(str(de440s)) as full, SPK.open(str(path)) as sub:
        pairs = [(s.center, s.target) for s in sub.segments]
        assert sorted(pairs) == [(0, 3), (0, 10), (3, 301), (3, 399)]
        for s in sub.segments:
            assert (s.start_second, s.end_second) == (lo, hi)
            ref = full[s.center, s.target]
            for et in times:
                jd = J2000 + et / DAY
                # 0.1 m: about 1e-12 of the distances.
                np.testing.assert_allclose(s.compute(jd), ref.compute(jd), rtol=0, atol=1e-4)


def test_subset_positions_equal_full(de440s: Path, tmp_path: Path) -> None:
    from ephetron.time import Time

    path = ephetron.kernels.subset(
        de440s,
        tmp_path / "web.bsp",
        start=Time.from_calendar(2000, 1, 1, scale="tt"),
        end=Time.from_calendar(2001, 1, 1, scale="tt"),
    )
    assert path.stat().st_size < 200_000
    full, sub = ephetron.Ephemeris(de440s), ephetron.Ephemeris(path)
    t = Time(np.linspace(2451545.5, 2451909.5, 50), scale="tt")
    for body in ("sun", "moon", "mercury", "pluto"):
        a, b = full.position(body, t), sub.position(body, t)
        np.testing.assert_array_equal(a.longitude, b.longitude)
        np.testing.assert_array_equal(a.longitude_speed, b.longitude_speed)
    with pytest.raises(ephetron.KernelError, match="outside the kernel's coverage"):
        sub.position("sun", Time(2452000.5, scale="tt"))


def test_subset_errors(de440s: Path, tmp_path: Path) -> None:
    kernel = ephetron.SpkKernel(de440s)
    with pytest.raises(ValueError, match="unknown body"):
        ephetron.kernels.subset(kernel, tmp_path / "x.bsp", bodies=["vulcan"])  # type: ignore[list-item]
    with pytest.raises(ephetron.KernelError, match="no segment for body 499"):
        kernel.subset([499])
    with pytest.raises(ephetron.KernelError, match="empty"):
        kernel.subset(None, 10.0, 10.0)
    with pytest.raises(ephetron.KernelError, match="no data for body"):
        kernel.subset(None, 1e10, 2e10)
