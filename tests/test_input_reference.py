"""docs/input.md documents exactly the keys the parser reads, each for the sources that read it."""

from __future__ import annotations

import inspect
import re
from pathlib import Path

from chemtab import config
from chemtab.grids import PARAMETERS
from chemtab.sources import SOURCES

ROOT = Path(__file__).resolve().parents[1]
READ = re.compile(r'\.(?:get|number|composition)\(\s*"(\w+)"|count\(\s*\w+,\s*"(\w+)"')
COMMON_SOURCE_KEYS = {"type", "pressure", "store"}


def reads(*functions: object) -> set[str]:
    return {a or b for f in functions for a, b in READ.findall(inspect.getsource(f))}  # type: ignore[arg-type]


def source_reads(cls: type) -> set[str]:
    parse = inspect.getsource(cls.parse)  # type: ignore[attr-defined]
    called = re.compile(r"(?<!def )(?<![\w.])(\w+)\(")
    names = set(called.findall(parse))
    helpers = [f for name, f in vars(config).items() if inspect.isfunction(f) and name in names]
    return reads(cls.parse, *helpers) | COMMON_SOURCE_KEYS  # type: ignore[attr-defined]


def documented() -> dict[str, set[str]]:
    """{dotted key: the source types or models it applies to} from the reference's tables."""
    rows: dict[str, set[str]] = {}
    for line in (ROOT / "docs" / "input.md").read_text().splitlines():
        if not line.startswith("| `"):
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        applies = {a.strip() for a in cells[3].split(",")}
        for key in re.findall(r"`([\w.<>]+)`", cells[0]):
            rows[key] = applies
    return rows


def test_reference_documents_every_key_the_parser_reads() -> None:
    parser = reads(config.parse, config._stream, config._pressures)
    parser |= {k for cls in SOURCES.values() for k in source_reads(cls)}
    parser |= {p for params in PARAMETERS.values() for p in params}
    assert {k.rsplit(".", 1)[-1] for k in documented()} == parser


def test_reference_names_the_sources_each_source_key_applies_to() -> None:
    rows = documented()
    for name, cls in SOURCES.items():
        keys = [k for k, a in rows.items() if k.startswith("source.") and a & {"all", name}]
        listed = {k.split(".", 1)[1] for k in keys}
        assert listed == source_reads(cls), name
