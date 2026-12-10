"""Copy coefficient tables from ERFA's C source into Rust source files.

The large series used by the time and Earth-rotation code (TDB - TT,
nutation, the CIO locator) are copied from ERFA (BSD-3-Clause; see
LICENSE-ERFA) rather than retyped. Numeric literals are copied as written,
so Rust and C parse the same decimal text to the same doubles.

Usage:
    python tools/port_erfa_tables.py /path/to/erfa/src && cargo fmt --all

The output files are committed; run this again only to re-check them
against an ERFA release (git must then show no change).
"""

from __future__ import annotations

import re
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


@dataclass(frozen=True)
class Table:
    c_file: str  # ERFA source file
    c_name: str  # array name in that file
    rust_name: str
    fields: tuple[str, ...]  # Rust type of each field of an element ("i8", "f64")
    doc: str


@dataclass(frozen=True)
class Output:
    path: str  # relative to the repository root
    routine: str  # ERFA routine(s) the tables come from
    tables: tuple[Table, ...]
    preamble: str = ""


OUTPUTS = (
    Output(
        "crates/core/src/time/tdb_table.rs",
        "eraDtdb",
        (
            Table(
                "dtdb.c",
                "fairhd",
                "FAIRHD",
                ("f64", "f64", "f64"),
                "Fairhead & Bretagnon (1990) TDB - TT series: amplitude (s), frequency\n"
                "/// (rad per Julian millennium), phase (rad). Rows 0-473 multiply T^0,\n"
                "/// 474-678 T^1, 679-763 T^2, 764-783 T^3 and 784-786 T^4.",
            ),
        ),
    ),
    Output(
        "crates/core/src/earth/nutation_tables.rs",
        "eraNut00a, eraNut00b",
        (
            Table(
                "nut00a.c",
                "xls",
                "NUT00A_LUNISOLAR",
                ("i8",) * 5 + ("f64",) * 6,
                "IAU 2000A (MHB2000) luni-solar nutation: multipliers of l, l', F, D, Om;\n"
                "/// longitude sin, t*sin, cos; obliquity cos, t*cos, sin (0.1 microarcsec).",
            ),
            Table(
                "nut00a.c",
                "xpl",
                "NUT00A_PLANETARY",
                ("i16",) * 17,
                "IAU 2000A planetary nutation: multipliers of l, F, D, Om, Me, Ve, E, Ma,\n"
                "/// Ju, Sa, Ur, Ne, pA; longitude sin, cos; obliquity sin, cos (0.1 microarcsec).",
            ),
            Table(
                "nut00b.c",
                "x",
                "NUT00B_LUNISOLAR",
                ("i8",) * 5 + ("f64",) * 6,
                "IAU 2000B luni-solar nutation: as `NUT00A_LUNISOLAR`, 77 terms.",
            ),
        ),
    ),
    Output(
        "crates/core/src/earth/cio_tables.rs",
        "eraS06",
        (
            Table(
                "s06.c",
                "sp",
                "S06_POLYNOMIAL",
                ("f64",),
                "Polynomial part of s + XY/2, coefficients of t^0 ... t^5 (arcsec).",
            ),
            Table(
                "s06.c",
                "s0",
                "S06_T0",
                ("i8",) * 8 + ("f64", "f64"),
                "Periodic terms of s + XY/2 multiplying t^0: multipliers of l, l', F, D,\n"
                "/// Om, L(Venus), L(Earth), pA; sine and cosine coefficients (arcsec).",
            ),
            Table(
                "s06.c",
                "s1",
                "S06_T1",
                ("i8",) * 8 + ("f64", "f64"),
                "Periodic terms of s + XY/2 multiplying t^1: multipliers of l, l', F, D,\n"
                "/// Om, L(Venus), L(Earth), pA; sine and cosine coefficients (arcsec).",
            ),
            Table(
                "s06.c",
                "s2",
                "S06_T2",
                ("i8",) * 8 + ("f64", "f64"),
                "Periodic terms of s + XY/2 multiplying t^2: multipliers of l, l', F, D,\n"
                "/// Om, L(Venus), L(Earth), pA; sine and cosine coefficients (arcsec).",
            ),
            Table(
                "s06.c",
                "s3",
                "S06_T3",
                ("i8",) * 8 + ("f64", "f64"),
                "Periodic terms of s + XY/2 multiplying t^3: multipliers of l, l', F, D,\n"
                "/// Om, L(Venus), L(Earth), pA; sine and cosine coefficients (arcsec).",
            ),
            Table(
                "s06.c",
                "s4",
                "S06_T4",
                ("i8",) * 8 + ("f64", "f64"),
                "Periodic terms of s + XY/2 multiplying t^4: multipliers of l, l', F, D,\n"
                "/// Om, L(Venus), L(Earth), pA; sine and cosine coefficients (arcsec).",
            ),
        ),
    ),
)

NUMBER = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")


def c_array_body(source: str, name: str) -> str:
    """The text between the braces of the initialiser of array `name`."""
    m = re.search(r"\b" + re.escape(name) + r"\s*\[[^]]*\](?:\s*\[[^]]*\])?\s*=\s*\{", source)
    if m is None:
        raise SystemExit(f"array {name} not found")
    depth, i = 1, m.end()
    while depth:
        c = source[i]
        depth += c == "{"
        depth -= c == "}"
        i += 1
    body = source[m.end() : i - 1]
    return re.sub(r"/\*.*?\*/", " ", body, flags=re.DOTALL)


def rust_literal(text: str, ty: str) -> str:
    text = text.lstrip("+")
    if ty == "f64" and not re.search(r"[.eE]", text):
        return text + ".0"
    if ty != "f64" and re.search(r"[.eE]", text):
        raise SystemExit(f"non-integer {text} for {ty}")
    return text


def render_table(src_dir: Path, t: Table) -> str:
    source = (src_dir / t.c_file).read_text(encoding="utf-8")
    numbers = NUMBER.findall(c_array_body(source, t.c_name))
    width = len(t.fields)
    if len(numbers) % width:
        raise SystemExit(f"{t.c_name}: {len(numbers)} numbers, not a multiple of {width}")
    rows = [numbers[i : i + width] for i in range(0, len(numbers), width)]
    homogeneous = len(set(t.fields)) == 1
    if width == 1:
        lines = [
            f"/// {t.doc}",
            f"pub(crate) static {t.rust_name}: [{t.fields[0]}; {len(rows)}] = [",
        ]
        lines += [f"    {rust_literal(row[0], t.fields[0])}," for row in rows]
        lines.append("];")
        return "\n".join(lines)
    if homogeneous:
        ty = f"[[{t.fields[0]}; {width}]; {len(rows)}]"
        open_, close = "[", "]"
    else:
        ty = f"[({', '.join(t.fields)}); {len(rows)}]"
        open_, close = "(", ")"
    lines = [f"/// {t.doc}", f"pub(crate) static {t.rust_name}: {ty} = ["]
    for row in rows:
        vals = ", ".join(rust_literal(v, f) for v, f in zip(row, t.fields, strict=True))
        lines.append(f"    {open_}{vals}{close},")
    lines.append("];")
    return "\n".join(lines)


def render(src_dir: Path, out: Output) -> str:
    header = (
        f"//! Coefficient tables copied from ERFA routine(s) {out.routine}\n"
        "//! (BSD-3-Clause; see LICENSE-ERFA) by `tools/port_erfa_tables.py`.\n"
        "//! Do not edit by hand.\n"
        "#![allow(clippy::type_complexity)]\n"
    )
    parts = [header + out.preamble] + [render_table(src_dir, t) for t in out.tables]
    return "\n".join(parts) + "\n"


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    src_dir = Path(sys.argv[1])
    for out in OUTPUTS:
        path = ROOT / out.path
        path.write_text(render(src_dir, out), encoding="utf-8")
        print(f"wrote {out.path}")


if __name__ == "__main__":
    main()
