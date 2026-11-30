"""The documentation builds, and documents every public name."""

from __future__ import annotations

import importlib
import inspect
import pkgutil
import re
import subprocess
import sys
from pathlib import Path

import pytest

import chemtab

ROOT = Path(__file__).resolve().parents[1]


def public_modules() -> list[str]:
    names = ["chemtab"]
    for m in pkgutil.walk_packages(chemtab.__path__, "chemtab."):
        if not any(part.startswith("_") for part in m.name.split(".")):
            names.append(m.name)
    return names


def own_doc(obj: object) -> str | None:
    doc = vars(obj).get("__doc__") if inspect.isclass(obj) else getattr(obj, "__doc__", None)
    if inspect.isclass(obj) and doc and doc.startswith(f"{obj.__name__}("):
        return None
    return doc if isinstance(doc, str) and doc.strip() else None


def undocumented(module_name: str) -> list[str]:
    module = importlib.import_module(module_name)
    missing = [] if own_doc(module) else [module_name]
    for name, obj in vars(module).items():
        if name.startswith("_") or getattr(obj, "__module__", None) != module_name:
            continue
        if not (inspect.isclass(obj) or inspect.isfunction(obj)):
            continue
        if not own_doc(obj):
            missing.append(f"{module_name}.{name}")
        if inspect.isclass(obj):
            for attr, member in vars(obj).items():
                if attr.startswith("_"):
                    continue
                target = member.fget if isinstance(member, property) else member
                if inspect.isfunction(target) and not own_doc(target):
                    missing.append(f"{module_name}.{name}.{attr}")
    return missing


@pytest.mark.parametrize("module_name", public_modules())
def test_public_names_have_docstrings(module_name: str) -> None:
    assert undocumented(module_name) == []


def test_api_reference_lists_every_module() -> None:
    page = (ROOT / "docs" / "api.md").read_text()
    missing = [m for m in public_modules() if f"::: {m}\n" not in page]
    assert missing == []


def test_site_builds_strict(tmp_path: Path) -> None:
    run = subprocess.run(
        [sys.executable, "-m", "mkdocs", "build", "--strict", "--site-dir", str(tmp_path / "site")],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0, run.stderr


FIGURES = sorted((ROOT / "docs" / "images").glob("*.svg"))
GLYPH_FONTS = {"Helvetica", "Cmr10", "Cmmi10", "Cmsy10", "Cmex10"}


def figure_style() -> dict[str, object]:
    sys.path.insert(0, str(ROOT / "tools" / "docs"))
    try:
        figstyle = importlib.import_module("figstyle")
    finally:
        sys.path.pop(0)
    return figstyle._rc(figstyle.LIGHT)


def test_figures_use_helvetica_text_and_computer_modern_math() -> None:
    rc = figure_style()
    assert rc["font.family"] == ["Helvetica"]
    assert rc["mathtext.fontset"] == "cm"
    assert rc["svg.fonttype"] == "path"
    assert rc["legend.fontsize"] == rc["axes.labelsize"]


@pytest.mark.parametrize("svg", FIGURES, ids=lambda p: p.name)
def test_figure_glyphs_are_outlines_in_the_figure_fonts(svg: Path) -> None:
    text = svg.read_text()
    assert "<text" not in text
    fonts = set(re.findall(r'<path id="([A-Za-z0-9]+)-[0-9a-f]+"', text))
    assert fonts and fonts <= GLYPH_FONTS, fonts
