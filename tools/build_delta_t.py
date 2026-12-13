"""Build the built-in ΔT table (crates/core/src/time/delta_t_data.rs) and the
measured-ΔT fixture (fixtures/delta_t/measured.csv).

Inputs, downloaded by hand and passed by path:

1. ``finals2000A.all`` from the IERS Rapid Service/Prediction Centre at the
   US Naval Observatory, https://maia.usno.navy.mil/ser7/finals2000A.all
   (a work of the US Government, public domain). Daily UT1 - UTC from
   1973-01-02, observed ("I") and predicted ("P").
2. ``Table-S15.2020.txt`` from the electronic supplementary material of
   L. V. Morrison, F. R. Stephenson, C. Y. Hohenkerk & M. Zawilski,
   "Addendum 2020 to 'Measurement of the Earth's rotation: 720 BC to
   AD 2015'", Proc. R. Soc. A 477: 20200776 (2021); figshare
   doi:10.6084/m9.figshare.13885863, licensed CC BY 4.0. Cubic spline
   coefficients for ΔT from -720.0 to 2019.0.
3. ``eopc04.1962-now``, the IERS EOP 20 C04 series from the IERS Earth
   Orientation Centre at Paris Observatory,
   https://hpiers.obspm.fr/iers/eop/eopc04/eopc04.1962-now. Daily
   UT1 - UTC at 0h UTC from 1962-01-01.
4. ``historic_deltat.data`` from the US Naval Observatory,
   https://maia.usno.navy.mil/ser7/historic_deltat.data (public domain).
   Half-yearly TT - UT1; from 1955.5 it rests on atomic time.

The table joins them:

- 1954.0 - 1962-01-01: the USNO half-yearly values, taken at 0h UT on
  1 January and 1 July, ending on the C04 value of 1962-01-01 (USNO's own
  1962.0 value differs from C04 by a few ms, within their mutual spread).
  The core blends from the spline to these values over 1954.0 - 1955.0 and
  uses them alone from 1955.0.
- 1962-01-01 to the last day of C04 (about a month before retrieval): C04.
  After it: finals2000A, its latest observations and then its predictions.
  C04 is the reference series; finals2000A differs from it by up to 6 ms
  in 1973 - 1975, but < 1 ms at the recent join, which is asserted.
  ΔT = 32.184 s + (TAI - UTC) - (UT1 - UTC), computed in decimal so the
  table keeps the published digits (before 1972 TAI - UTC follows the rate
  formulas, exact to 1e-7 s). Every fifth day is kept; 4-point Lagrange
  interpolation of this sampling reproduces the daily values within
  1.6 ms (checked by this script): within 0.85 ms except on a few days of
  1983 - 1989, where C04 varies more sharply from day to day.

The fixture holds the measured values the tests compare against: C04
every 30 days (tolerance 2 ms) and USNO 1955.0 - 1961.5 (tolerance 0.02 s).

Usage:
    python tools/build_delta_t.py finals2000A.all Table-S15.2020.txt \\
        eopc04.1962-now historic_deltat.data YYYY-MM-DD

where the date is the day the files were retrieved. Needs numpy and
pyerfa (dev dependencies of the Python package), for TAI - UTC.
"""

from __future__ import annotations

import hashlib
import itertools
import sys
from decimal import Decimal
from pathlib import Path

import erfa
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "crates/core/src/time/delta_t_data.rs"
FIXTURE = ROOT / "fixtures/delta_t/measured.csv"
STEP_DAYS = 5
C04_FIRST_MJD = 37665  # 1962-01-01, the first row of eopc04.1962-now
FINALS_FIRST_MJD = 41684  # 1973-01-02, the first row of finals2000A.all
HISTORIC_FIRST_YEAR = Decimal("1954.0")  # start of the blend
HISTORIC_OBSERVED_YEAR = Decimal("1955.0")  # measured from here
HISTORIC_LAST_YEAR = Decimal("1961.5")
SLOPE_YEARS = 10.0
MAX_SAMPLING_ERROR_S = 1.6e-3
MAX_JOIN_S = 1e-3  # C04 vs finals2000A on the last day of C04
MAX_USNO_C04_1962_S = 0.01  # USNO vs C04 at 1962.0; replaced by C04
FIXTURE_C04_STEP_DAYS = 30
FIXTURE_C04_TOL = "0.002"
FIXTURE_USNO_TOL = "0.02"


def read_finals(path: Path) -> tuple[list[int], list[str], list[str]]:
    mjds, dut1s, flags = [], [], []
    for line in path.read_text(encoding="ascii").splitlines():
        # Columns (1-based): MJD 8-15, UT1 flag 58, UT1 - UTC 59-68.
        if len(line) < 68 or line[57] not in "IP":
            continue
        mjd = float(line[7:15])
        if mjd != int(mjd):
            raise SystemExit(f"unexpected MJD {mjd}")
        mjds.append(int(mjd))
        flags.append(line[57])
        dut1s.append(line[58:68].strip())
    if mjds[0] != FINALS_FIRST_MJD or any(b - a != 1 for a, b in itertools.pairwise(mjds)):
        raise SystemExit("finals2000A.all: expected consecutive days from MJD 41684")
    return mjds, dut1s, flags


def read_c04(path: Path) -> tuple[list[int], list[str]]:
    mjds, dut1s = [], []
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        # YR MM DD HH MJD x y UT1-UTC ...
        parts = line.split()
        mjd = float(parts[4])
        if mjd != int(mjd) or parts[3] != "0":
            raise SystemExit(f"eopc04: unexpected row {line[:40]!r}")
        mjds.append(int(mjd))
        dut1s.append(parts[7])
    if mjds[0] != C04_FIRST_MJD or any(b - a != 1 for a, b in itertools.pairwise(mjds)):
        raise SystemExit("eopc04: expected consecutive days from MJD 37665")
    return mjds, dut1s


def read_historic(path: Path) -> list[tuple[Decimal, Decimal]]:
    """USNO (year, TT - UT1) rows, HISTORIC_FIRST_YEAR to 1962.0."""
    rows = []
    for line in path.read_text(encoding="ascii").splitlines():
        parts = line.split()
        if len(parts) != 5 or not parts[0][0].isdigit():
            continue
        year = Decimal(parts[0])
        if HISTORIC_FIRST_YEAR <= year <= Decimal("1962.0"):
            rows.append((year, Decimal(parts[1])))
    years = [y for y, _ in rows]
    expected = [HISTORIC_FIRST_YEAR + Decimal("0.5") * k for k in range(17)]
    if years != expected:
        raise SystemExit("historic_deltat.data: expected half-yearly rows 1954.0 to 1962.0")
    return rows


def tai_minus_utc(mjd: int) -> Decimal:
    y, m, d, _ = erfa.jd2cal(2400000.5, float(mjd))
    dat = float(erfa.dat(y, m, d, 0.0))
    # Integer from 1972; before, base + rate x whole days, both to 1e-7 s.
    exact = Decimal(f"{dat:.7f}")
    if abs(float(exact) - dat) > 1e-9:
        raise SystemExit(f"TAI - UTC at MJD {mjd} is not a multiple of 1e-7 s")
    return exact


def lagrange4(xs: np.ndarray, ys: np.ndarray, x: np.ndarray) -> np.ndarray:
    i = np.clip(np.searchsorted(xs, x) - 2, 0, len(xs) - 4)
    out = np.zeros_like(x)
    for k in range(4):
        w = np.ones_like(x)
        for j in range(4):
            if j != k:
                w *= (x - xs[i + j]) / (xs[i + k] - xs[i + j])
        out += w * ys[i + k]
    return out


def read_spline(path: Path) -> list[list[str]]:
    rows = []
    for line in path.read_text(encoding="ascii").splitlines():
        parts = line.split()
        if len(parts) == 7 and parts[0].isdigit():
            if int(parts[0]) != len(rows) + 1:
                raise SystemExit("Table S15: rows out of order")
            rows.append(parts[1:])
    if not rows or rows[0][0] != "-720.0" or rows[-1][1] != "2019.0":
        raise SystemExit("Table S15: expected rows from -720.0 to 2019.0")
    for a, b in itertools.pairwise(rows):
        if a[1] != b[0]:
            raise SystemExit("Table S15: knots do not join")
    return rows


def half_year_mjd(year: Decimal) -> int:
    """MJD of 0h on 1 January (year.0) or 1 July (year.5)."""
    whole = int(year)
    month = 1 if year == whole else 7
    return int(erfa.cal2jd(whole, month, 1)[1])


def mjd_date(mjd: int) -> str:
    y, m, d, _ = erfa.jd2cal(2400000.5, float(mjd))
    return f"{int(y):04d}-{int(m):02d}-{int(d):02d}"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    if len(sys.argv) != 6:
        raise SystemExit(__doc__)
    finals, s15, c04, historic = (Path(a) for a in sys.argv[1:5])
    retrieved = sys.argv[5]

    # Daily ΔT from 1962-01-01: C04 to its last day, finals2000A after.
    f_mjds, f_dut1s, flags = read_finals(finals)
    c_mjds, c_dut1s = read_c04(c04)
    c04_dt = {
        m: Decimal("32.184") + tai_minus_utc(m) - Decimal(u)
        for m, u in zip(c_mjds, c_dut1s, strict=True)
    }
    finals_dt = [
        Decimal("32.184") + tai_minus_utc(m) - Decimal(u)
        for m, u in zip(f_mjds, f_dut1s, strict=True)
    ]
    c04_last = c_mjds[-1]
    last_observed = max(m for m, f in zip(f_mjds, flags, strict=True) if f == "I")
    if not FINALS_FIRST_MJD <= c04_last < last_observed:
        raise SystemExit("eopc04 must end inside the observed part of finals2000A")
    join_step = float(finals_dt[c04_last - FINALS_FIRST_MJD] - c04_dt[c04_last])
    if abs(join_step) > MAX_JOIN_S:
        raise SystemExit(
            f"C04 and finals2000A differ by {join_step * 1e3:.3f} ms at {mjd_date(c04_last)}"
        )
    tail = c04_last + 1 - FINALS_FIRST_MJD
    mjds = c_mjds + f_mjds[tail:]
    dts = [c04_dt[m] for m in c_mjds] + finals_dt[tail:]

    # Check the sampling against every daily value (abscissa: TT, in MJD).
    mjd_all = np.array(mjds, dtype=float)
    dt_all = np.array([float(d) for d in dts])
    tt_all = mjd_all + dt_all / 86400.0
    keep = (mjd_all - C04_FIRST_MJD) % STEP_DAYS == 0
    xs, ys = tt_all[keep], dt_all[keep]
    inside = (tt_all >= xs[0]) & (tt_all <= xs[-1])
    err = np.abs(lagrange4(xs, ys, tt_all[inside]) - dt_all[inside]).max()
    if err > MAX_SAMPLING_ERROR_S:
        raise SystemExit(f"5-day sampling error {err * 1e3:.3f} ms exceeds the documented bound")

    # Slope for the continuation after the last sample: least squares over
    # the last ten years of samples (s per Julian year).
    years = (xs - xs[-1]) / 365.25
    recent = years >= -SLOPE_YEARS
    slope = float(np.polyfit(years[recent], ys[recent], 1)[0])
    sampled = [(m, d) for m, d, k in zip(mjds, dts, keep, strict=True) if k]

    # Half-yearly USNO values, closed by the C04 value of 1962-01-01.
    usno = read_historic(historic)
    usno_1962 = usno.pop()[1]
    c04_1962 = c04_dt[C04_FIRST_MJD]
    if abs(float(usno_1962 - c04_1962)) > MAX_USNO_C04_1962_S:
        raise SystemExit(f"USNO and C04 differ by {usno_1962 - c04_1962} s at 1962.0")
    half_yearly = [(half_year_mjd(y), d) for y, d in usno] + [(C04_FIRST_MJD, c04_1962)]
    observed_from = [y for y, _ in usno].index(HISTORIC_OBSERVED_YEAR)

    spline = read_spline(s15)
    y, mo, d, _ = erfa.jd2cal(2400000.5, float(last_observed))
    version = f"{y:04d}-{mo:02d}-{d:02d}"
    shas = {p: sha256(p) for p in (finals, s15, c04, historic)}

    lines = [
        "//! Built-in ΔT data, generated by `tools/build_delta_t.py`. Do not edit.",
        "//!",
        f"//! Retrieved {retrieved}:",
        "//! - USNO / IERS Rapid Service/Prediction Centre `finals2000A.all`",
        f"//!   (public domain), SHA-256 {shas[finals]}.",
        "//! - IERS EOP 20 C04 `eopc04.1962-now` (IERS Earth Orientation Centre,",
        f"//!   Paris Observatory), SHA-256 {shas[c04]}.",
        "//! - USNO `historic_deltat.data` (public domain),",
        f"//!   SHA-256 {shas[historic]}.",
        "//! - Morrison, Stephenson, Hohenkerk & Zawilski (2021), Table S15",
        "//!   (CC BY 4.0, doi:10.6084/m9.figshare.13885863),",
        f"//!   SHA-256 {shas[s15]}.",
        "",
        "/// Version label of the built-in table: the date of the last observed value.",
        f'pub(super) const VERSION: &str = "{version}";',
        "",
        "/// MJD (UTC) of the last observed UT1 value; later samples are predictions.",
        f"pub(super) const LAST_OBSERVED_MJD: f64 = {last_observed}.0;",
        "",
        "/// MJD (UTC) of the last IERS EOP 20 C04 value; later samples are",
        "/// from finals2000A.",
        f"pub(super) const C04_LAST_MJD: f64 = {c04_last}.0;",
        "",
        "/// Slope of ΔT over the last ten years of samples, s per Julian year.",
        f"pub(super) const CONTINUATION_SLOPE: f64 = {slope!r};",
        "",
        "/// ΔT (s) half-yearly at 0h UT on 1 January and 1 July, 1954.0 to 1961.5",
        "/// (USNO), and at 0h UTC on 1962-01-01 (C04): (MJD, ΔT).",
        f"pub(super) static HALF_YEARLY: [(f64, f64); {len(half_yearly)}] = [",
        *(f"    ({m}.0, {_lit(d)})," for m, d in half_yearly),
        "];",
        "",
        "/// Index in [`HALF_YEARLY`] of 1955.0, from which the values are used",
        "/// alone (before it, they are blended with the spline).",
        f"pub(super) const HALF_YEARLY_OBSERVED_FROM: usize = {observed_from};",
        "",
        f"/// ΔT (s) every {STEP_DAYS} days at 0h UTC from 1962-01-01: (MJD in UTC, ΔT).",
        f"pub(super) static SAMPLES: [(f64, f64); {len(sampled)}] = [",
        *(f"    ({m}.0, {_lit(d)})," for m, d in sampled),
        "];",
        "",
        "/// Cubic spline for ΔT, -720.0 to 2019.0: `[K_i, K_i+1, a_0, a_1, a_2, a_3]`.",
        "/// `ΔT = a_0 + a_1 t + a_2 t^2 + a_3 t^3` s, `t = (Y - K_i) / (K_i+1 - K_i)`.",
        f"pub(super) static SPLINE: [[f64; 6]; {len(spline)}] = [",
        *(f"    [{', '.join(spline_row)}]," for spline_row in spline),
        "];",
    ]
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # The measured-ΔT fixture. TT of 0h UT ≈ MJD + ΔT / 86400 (the same
    # abscissa as the table; UT1 - UTC < 1 s moves ΔT by < 2e-8 s).
    fixture = [
        "# Measured ΔT, written by tools/build_delta_t.py, which explains it.",
        f"# C04 (IERS EOP 20 C04, SHA-256 {shas[c04]}) every {FIXTURE_C04_STEP_DAYS} days;",
        f"# USNO (historic_deltat.data, SHA-256 {shas[historic]}) 1955.0 - 1961.5.",
        "# mjd_tt: TT of 0h UT as MJD; delta_t and tolerance in seconds.",
        "source,date,mjd_tt,delta_t,tolerance",
    ]
    for y_, d_ in usno:
        if y_ >= HISTORIC_OBSERVED_YEAR:
            m = half_year_mjd(y_)
            fixture.append(
                f"usno,{mjd_date(m)},{m + float(d_) / 86400.0!r},{_lit(d_)},{FIXTURE_USNO_TOL}"
            )
    for m in c_mjds[::FIXTURE_C04_STEP_DAYS]:
        d_ = c04_dt[m]
        fixture.append(
            f"c04,{mjd_date(m)},{m + float(d_) / 86400.0!r},{_lit(d_)},{FIXTURE_C04_TOL}"
        )
    FIXTURE.parent.mkdir(parents=True, exist_ok=True)
    FIXTURE.write_text("\n".join(fixture) + "\n", encoding="utf-8")

    print(
        f"wrote {OUT.relative_to(ROOT)}: {len(half_yearly)} half-yearly values, "
        f"{len(sampled)} samples, last observed MJD {last_observed} ({version}), "
        f"sampling error {err * 1e3:.3f} ms, slope {slope:.4f} s/yr; "
        f"C04 to finals2000A after {mjd_date(c04_last)}; "
        f"C04 - finals there {-join_step * 1e3:.3f} ms; "
        f"USNO - C04 at 1962.0 {float(usno_1962 - c04_1962) * 1e3:.1f} ms"
    )
    print(f"wrote {FIXTURE.relative_to(ROOT)}: {len(fixture) - 5} rows")


def _lit(d: Decimal) -> str:
    text = format(d.normalize(), "f")
    return text if "." in text else text + ".0"


if __name__ == "__main__":
    main()
