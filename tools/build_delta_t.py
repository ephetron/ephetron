"""Build the built-in ΔT table (crates/core/src/time/delta_t_data.rs).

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

Every fifth daily USNO value is kept; ΔT = 32.184 s + (TAI - UTC) -
(UT1 - UTC), computed in decimal so the table keeps the published digits.
Interpolating this 5-day sampling with 4-point Lagrange polynomials
reproduces the daily values within 0.85 ms (checked by this script).

Usage:
    python tools/build_delta_t.py finals2000A.all Table-S15.2020.txt YYYY-MM-DD

where the date is the day the USNO file was retrieved. Needs numpy and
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
STEP_DAYS = 5
FIRST_MJD = 41684  # 1973-01-02, the first row of finals2000A.all
SLOPE_YEARS = 10.0
MAX_SAMPLING_ERROR_S = 0.85e-3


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
    if mjds[0] != FIRST_MJD or any(b - a != 1 for a, b in itertools.pairwise(mjds)):
        raise SystemExit("finals2000A.all: expected consecutive days from MJD 41684")
    return mjds, dut1s, flags


def tai_minus_utc(mjd: int) -> int:
    y, m, d, _ = erfa.jd2cal(2400000.5, float(mjd))
    dat = float(erfa.dat(y, m, d, 0.0))
    if dat != int(dat):
        raise SystemExit(f"non-integer TAI - UTC at MJD {mjd}")
    return int(dat)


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


def main() -> None:
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    finals, s15, retrieved = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    mjds, dut1s, flags = read_finals(finals)
    dts = [
        Decimal("32.184") + tai_minus_utc(mjd) - Decimal(dut1)
        for mjd, dut1 in zip(mjds, dut1s, strict=True)
    ]
    last_observed = max(m for m, f in zip(mjds, flags, strict=True) if f == "I")

    # Check the sampling against every daily value (abscissa: TT, in MJD).
    mjd_all = np.array(mjds, dtype=float)
    dt_all = np.array([float(d) for d in dts])
    tt_all = mjd_all + dt_all / 86400.0
    keep = (mjd_all - FIRST_MJD) % STEP_DAYS == 0
    xs, ys = tt_all[keep], dt_all[keep]
    inside = (tt_all >= xs[0]) & (tt_all <= xs[-1])
    err = np.abs(lagrange4(xs, ys, tt_all[inside]) - dt_all[inside]).max()
    if err > MAX_SAMPLING_ERROR_S:
        raise SystemExit(
            f"5-day sampling error {err * 1e3:.3f} ms exceeds the documented bound"
        )

    # Slope for the continuation after the last sample: least squares over
    # the last ten years of samples (s per Julian year).
    years = (xs - xs[-1]) / 365.25
    recent = years >= -SLOPE_YEARS
    slope = float(np.polyfit(years[recent], ys[recent], 1)[0])

    sampled = [(m, d) for m, d, k in zip(mjds, dts, keep, strict=True) if k]
    spline = read_spline(s15)
    y, mo, _, _ = erfa.jd2cal(2400000.5, float(last_observed))
    version = f"{y:04d}-{mo:02d}"
    sha = hashlib.sha256(finals.read_bytes()).hexdigest()
    sha15 = hashlib.sha256(s15.read_bytes()).hexdigest()

    lines = [
        "//! Built-in ΔT data, generated by `tools/build_delta_t.py`. Do not edit.",
        "//!",
        "//! - USNO / IERS Rapid Service/Prediction Centre `finals2000A.all`",
        "//!   (public domain), retrieved " + retrieved + ",",
        f"//!   SHA-256 {sha}.",
        "//! - Morrison, Stephenson, Hohenkerk & Zawilski (2021), Table S15",
        "//!   (CC BY 4.0, doi:10.6084/m9.figshare.13885863),",
        f"//!   SHA-256 {sha15}.",
        "",
        "/// Version label of the built-in table: the month of the last observed value.",
        f'pub(super) const VERSION: &str = "{version}";',
        "",
        "/// MJD (UTC) of the last observed UT1 value; later samples are predictions.",
        f"pub(super) const LAST_OBSERVED_MJD: f64 = {last_observed}.0;",
        "",
        "/// Slope of ΔT over the last ten years of samples, s per Julian year.",
        f"pub(super) const CONTINUATION_SLOPE: f64 = {slope!r};",
        "",
        f"/// ΔT (s) every {STEP_DAYS} days at 0h UTC: (MJD in UTC, ΔT).",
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
    print(
        f"wrote {OUT.relative_to(ROOT)}: {len(sampled)} samples, last observed MJD "
        f"{last_observed}, sampling error {err * 1e3:.3f} ms, slope {slope:.4f} s/yr"
    )


def _lit(d: Decimal) -> str:
    text = format(d.normalize(), "f")
    return text if "." in text else text + ".0"


if __name__ == "__main__":
    main()
