"""Every documented example runs.

- ``pycon`` blocks in the Markdown documentation (``docs/*.md`` and the
  README) are doctests: each file runs in one namespace, in order, and the
  outputs shown must match.
- Rust blocks are run by ``cargo test`` (the crate includes
  ``docs/rust.md``), and JavaScript blocks by the npm package's tests
  (``bindings/wasm/test/docs.test.mjs``); other fenced blocks must be shell,
  TOML or text.
- Docstring examples in the package run as doctests.
- The scripts in ``examples/`` run with their default arguments.

The examples need DE440s, so they are skipped where it is not available
(see the ``de440s`` fixture); CI downloads it.
"""

from __future__ import annotations

import doctest
import importlib
import pkgutil
import re
import runpy
import sys
from pathlib import Path

import ephetron
import pytest

ROOT = Path(__file__).resolve().parents[3]
EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
DOCS = sorted([ROOT / "README.md", *(ROOT / "docs").glob("*.md")])

FENCE = re.compile(r"^```([\w-]*)[^\n]*\n(.*?)^```$", re.S | re.M)
NOT_RUN_HERE = {"rust", "js", "sh", "toml", "text"}
RUST_DOCS_INCLUDED_BY = ROOT / "crates" / "core" / "src" / "lib.rs"
OPTIONS = doctest.ELLIPSIS | doctest.NORMALIZE_WHITESPACE


def _run(test: doctest.DocTest) -> None:
    out: list[str] = []
    runner = doctest.DocTestRunner(optionflags=OPTIONS)
    runner.run(test, out=out.append)
    if runner.failures:
        pytest.fail("".join(out), pytrace=False)


@pytest.mark.parametrize("path", DOCS, ids=lambda p: str(p.relative_to(ROOT)))
def test_markdown_examples(path: Path, de440s: Path) -> None:
    text = path.read_text(encoding="utf-8")
    blocks = FENCE.findall(text)
    unknown = {lang for lang, _ in blocks if lang not in NOT_RUN_HERE | {"pycon"}}
    assert not unknown, f"{path.name}: blocks that no test runs: {unknown}"
    if any(lang == "rust" for lang, _ in blocks):
        assert path.name in RUST_DOCS_INCLUDED_BY.read_text(encoding="utf-8"), (
            f"{path.name} has Rust examples; include it in lib.rs so cargo test runs them"
        )
    source = "\n".join(code for lang, code in blocks if lang == "pycon")
    if source:
        parser = doctest.DocTestParser()
        _run(parser.get_doctest(source, {"__name__": path.stem}, path.name, str(path), 0))


def _modules() -> list[str]:
    names = [ephetron.__name__]
    for info in pkgutil.walk_packages(ephetron.__path__, f"{ephetron.__name__}."):
        if not info.name.split(".")[-1].startswith("_"):
            names.append(info.name)
    return names


@pytest.mark.parametrize("name", _modules())
def test_docstring_examples(name: str, de440s: Path) -> None:
    module = importlib.import_module(name)
    for test in doctest.DocTestFinder(exclude_empty=True).find(module, name):
        _run(test)


@pytest.mark.parametrize("script", sorted(EXAMPLES.glob("*.py")), ids=lambda p: p.name)
def test_examples_run(
    script: Path, de440s: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(sys, "argv", [str(script)])
    runpy.run_path(str(script), run_name="__main__")
    assert capsys.readouterr().out.strip()
