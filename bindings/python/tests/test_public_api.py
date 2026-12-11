"""The public Python API is frozen for 0.1: this test fails on any change.

``tests/python_api.txt`` lists every public name of every public module,
with signatures, dataclass fields, enum members and the values of the
``Literal`` name types. After an intended change (additions are fine within
0.1; removals and renames are not), regenerate it with

    EPHETRON_UPDATE_API=1 uv run pytest tests/test_public_api.py

and review the diff.
"""

from __future__ import annotations

import dataclasses
import difflib
import enum
import importlib
import inspect
import os
import typing
from pathlib import Path

import ephetron

SNAPSHOT = Path(__file__).with_name("python_api.txt")
MODULES = [
    "ephetron",
    *(f"ephetron.{n}" for n in sorted(ephetron.__all__) if inspect.ismodule(getattr(ephetron, n))),
]


def _signature(obj: object) -> str:
    try:
        return str(inspect.signature(obj))  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return "(...)"


def _members(cls: type) -> list[str]:
    lines = []
    if issubclass(cls, enum.Enum):
        lines += [f"    {m.name} = {m.value!r}" for m in cls]
        return lines
    if dataclasses.is_dataclass(cls):
        for f in dataclasses.fields(cls):
            default = "" if f.default is dataclasses.MISSING else f" = {f.default!r}"
            lines.append(f"    field {f.name}: {f.type}{default}")
    for name, value in sorted(vars(cls).items()):
        if name.startswith("_") and name != "__init__":
            continue
        if isinstance(value, property):
            lines.append(f"    property {name}")
        elif isinstance(value, classmethod | staticmethod):
            lines.append(f"    {type(value).__name__} {name}{_signature(value.__func__)}")
        elif callable(value) or inspect.ismethoddescriptor(value):
            if name == "__init__" and dataclasses.is_dataclass(cls):
                continue
            lines.append(f"    def {name}{_signature(value)}")
        elif inspect.isgetsetdescriptor(value) or inspect.ismemberdescriptor(value):
            lines.append(f"    property {name}")
    return lines


def _describe(module_name: str) -> list[str]:
    module = importlib.import_module(module_name)
    lines = [f"module {module_name}"]
    for name in sorted(getattr(module, "__all__", [])):
        obj = getattr(module, name)
        where = getattr(obj, "__module__", module_name)
        if inspect.ismodule(obj):
            lines.append(f"  module {name}")
        elif inspect.isclass(obj):
            alias = "" if where == module_name else f"  (from {where})"
            bases = ", ".join(b.__name__ for b in obj.__bases__)
            lines.append(f"  class {name}({bases}){alias}")
            if where == module_name:
                lines += _members(obj)
        elif typing.get_origin(obj) is typing.Literal:
            lines.append(f"  names {name} = {' | '.join(map(repr, typing.get_args(obj)))}")
        elif typing.get_origin(obj) is not None:
            # Before `callable`: on Python 3.11 typing aliases are callable.
            lines.append(f"  type {name}")
        elif callable(obj):
            lines.append(f"  def {name}{_signature(obj)}")
        else:
            lines.append(f"  value {name}: {type(obj).__name__}")
    return lines


def _snapshot() -> str:
    lines: list[str] = []
    for m in MODULES:
        lines += [*_describe(m), ""]
    return "\n".join(lines)


def test_public_api_is_unchanged() -> None:
    current = _snapshot().replace(ephetron.__version__, "<version>")
    if os.environ.get("EPHETRON_UPDATE_API") == "1":
        SNAPSHOT.write_text(current, encoding="utf-8")
    expected = SNAPSHOT.read_text(encoding="utf-8")
    if current != expected:
        diff = "\n".join(
            difflib.unified_diff(
                expected.splitlines(),
                current.splitlines(),
                "python_api.txt",
                "current",
                lineterm="",
            )
        )
        raise AssertionError(f"the public API changed (see this module's docstring):\n{diff}")
