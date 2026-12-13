"""The tutorial runs as written: its input is the ch4-air preset, and its tables build and pass."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from chemtab.cli import main
from chemtab.config import PRESETS, parse
from chemtab.io import mallard

TUTORIAL = Path(__file__).resolve().parents[1] / "docs" / "getting-started" / "methane-table.md"


def toml_blocks() -> list[str]:
    return re.findall(r"```toml\n(.*?)```", TUTORIAL.read_text(), re.S)


def test_tutorial_input_is_the_ch4_air_preset() -> None:
    assert toml_blocks()[0] == PRESETS["ch4-air"]


def test_tutorial_points_mallard_at_its_table() -> None:
    physics = next(b for b in toml_blocks() if "[physics]" in b)
    assert f'table = "{parse(PRESETS["ch4-air"]).output}"' in physics


def test_quick_table_builds_and_passes(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    quick = next(b for b in toml_blocks() if "ch4_quick.h5" in b)
    monkeypatch.chdir(tmp_path)
    Path("quick.toml").write_text(quick)
    assert main(["run", "quick.toml"]) == 0
    assert main(["check", "ch4_quick.h5"]) == 0


@pytest.mark.slow
def test_tutorial_table_builds_and_passes(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    assert main(["init", "ch4-air"]) == 0
    assert main(["run", "chemtab.toml"]) == 0
    assert mallard.check("ch4_fpv.h5") == []
