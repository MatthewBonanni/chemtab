"""Shared style of the documentation figures: each figure is drawn twice, for the light and the dark
theme of the website, as SVG with a transparent background and real text.

A figure is a function draw(P) -> matplotlib Figure, where P is the theme's palette; save(name, draw)
writes docs/images/<name>-light.svg and <name>-dark.svg. The pages show them with

    ![alt](images/<name>-light.svg#gh-light-mode-only)
    ![alt](images/<name>-dark.svg#gh-dark-mode-only)

which GitHub and the website (docs/assets/extra.css) both honor.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

OUT = Path(__file__).resolve().parents[2] / "docs" / "images"

LIGHT = dict(
    name="light",
    fg="#1f1a1d",
    muted="#6b6166",
    grid="#e3dde0",
    teal="#12655f",
    flame="#d9730d",
    plum="#7b3f6e",
    blue="#2f6db5",
    red="#c0392b",
)

DARK = dict(
    name="dark",
    fg="#ece4e7",
    muted="#a99ea3",
    grid="#3a3035",
    teal="#5fcfc1",
    flame="#f2a04d",
    plum="#d79bcb",
    blue="#7fb0ea",
    red="#f08070",
)


def style(P: dict[str, Any]) -> None:
    plt.rcParams.update(
        {
            "svg.fonttype": "none",
            "svg.hashsalt": "chemtab",
            "font.size": 10,
            "figure.facecolor": "none",
            "axes.facecolor": "none",
            "savefig.facecolor": "none",
            "savefig.transparent": True,
            "text.color": P["fg"],
            "axes.labelcolor": P["fg"],
            "axes.edgecolor": P["muted"],
            "xtick.color": P["muted"],
            "ytick.color": P["muted"],
            "xtick.labelcolor": P["fg"],
            "ytick.labelcolor": P["fg"],
            "grid.color": P["grid"],
            "grid.linewidth": 0.6,
            "axes.grid": True,
            "axes.grid.which": "major",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "legend.frameon": False,
            "legend.fontsize": 8.5,
        }
    )


def save(name: str, draw: Callable[[dict[str, Any]], Figure]) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for P in (LIGHT, DARK):
        with plt.rc_context():
            style(P)
            fig = draw(P)
            path = OUT / f"{name}-{P['name']}.svg"
            fig.savefig(path, metadata={"Date": None})
            plt.close(fig)
            print(f"wrote {path.relative_to(OUT.parents[1])}")
