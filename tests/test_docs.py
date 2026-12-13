"""The documentation builds, and documents every public name."""

from __future__ import annotations

import html
import importlib
import inspect
import pkgutil
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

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


@pytest.mark.skipif(
    sys.version_info < (3, 11),
    reason="mkdocstrings and the last pymdown-extensions for Python 3.10 (12.3) are incompatible; "
    "the site is built on the newest Python",
)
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


def figstyle() -> Any:
    sys.path.insert(0, str(ROOT / "tools" / "docs"))
    try:
        return importlib.import_module("figstyle")
    finally:
        sys.path.pop(0)


def test_figures_use_helvetica_text_and_computer_modern_math() -> None:
    rc = figstyle()._rc(figstyle().LIGHT)
    assert rc["font.family"] == ["Helvetica"]
    assert rc["mathtext.fontset"] == "cm"
    assert rc["svg.fonttype"] == "path"
    assert rc["legend.fontsize"] == rc["axes.labelsize"]


@pytest.mark.parametrize("svg", FIGURES, ids=lambda p: p.name)
def test_figure_glyphs_are_outlines_in_the_figure_fonts(svg: Path) -> None:
    text = svg.read_text()
    fonts = set(re.findall(r'<path id="([A-Za-z0-9]+)-[0-9a-f]+"', text))
    assert fonts and fonts <= GLYPH_FONTS, fonts


@pytest.mark.parametrize("svg", FIGURES, ids=lambda p: p.name)
def test_every_outlined_label_has_its_text_layer(svg: Path) -> None:
    text = svg.read_text()
    labels = re.findall(r'<!-- (.*?) -->\s*<g style="[^"]*" transform="([^"]*?) scale\(', text, re.S)
    layers = re.findall(r'<text transform="([^"]*)" [^>]*fill-opacity="0">([^<]*)</text>', text)
    assert labels and len(layers) == len(labels) == text.count("<text")
    plain = figstyle().plain
    for (label, place), (layer_place, layer) in zip(labels, layers, strict=True):
        assert layer_place == place
        assert html.unescape(layer) == plain(html.unescape(label))


def test_text_layer_spells_math_as_unicode() -> None:
    plain = figstyle().plain
    assert plain(r"$\chi_\mathrm{st}$ (s$^{-1}$)") == "χst (s⁻¹)"
    assert plain(r"$\dot\omega_C$ and $\tilde Z$ = 0.3") == "ω̇C and Z̃ = 0.3"
    assert plain(r"$\mathdefault{10^{-2}}$") == "10⁻²"
