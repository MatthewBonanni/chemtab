"""Figures of preheated streams, from tools/docs/data/preheat_ch4.json (tools/docs/preheat_data.py).

uv run --extra dev python tools/docs/preheat_figures.py [name ...]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from figstyle import BRANCH_NAMES, BRANCH_STYLES, BRANCHES, BURNING, UNSTABLE, save
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

DATA = Path(__file__).resolve().parent / "data" / "preheat_ch4.json"
CHI = r"$\chi_\mathrm{st}$ (1/s)"
SHOWN = (300.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0)
MARKERS = ("o", "s", "D", "^", "v", "P")


def load() -> dict[str, Any]:
    return json.loads(DATA.read_text())


def colors(P: dict[str, Any], n: int) -> list[Any]:
    cmap = plt.get_cmap(P["cmap"])
    return [cmap(k / (n - 1)) for k in range(n)]


def s_curves(P: dict[str, Any]) -> Figure:
    """Peak temperature against chi_st at several oxidizer temperatures, every state, by branch."""
    cases = [c for c in load()["cases"] if c["T_ox"] in SHOWN]
    cs = colors(P, len(cases))
    fig, ax = plt.subplots(figsize=(8.5, 5.4))
    for k, c in enumerate(cases):
        chi, T, branch = np.array(c["chi_st"]), np.array(c["T_max"]), np.array(c["branch"])
        burning = np.flatnonzero(branch == BURNING)
        for b in BRANCHES:
            idx = np.flatnonzero(branch == b)
            if not idx.size:
                continue
            idx = idx[np.argsort(-chi[idx] if b == UNSTABLE else chi[idx], kind="stable")]
            line = np.concatenate([[burning[np.argmax(chi[burning])]], idx]) if b == UNSTABLE else idx
            ax.plot(chi[line], T[line], BRANCH_STYLES[b], color=cs[k], lw=1.0)
            ax.plot(chi[idx], T[idx], MARKERS[k], color=cs[k], ms=3.0, mew=0, ls="none")
    ax.set_xscale("log")
    ax.set_xlabel(CHI)
    ax.set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
    temps = [Line2D([], [], color=cs[k], marker=MARKERS[k], ms=5, lw=1.2) for k in range(len(cases))]
    names = [rf"$T_\mathrm{{ox}}$ = {c['T_ox']:g} K" for c in cases]
    first = fig.legend(temps, names, loc="center left", bbox_to_anchor=(0.86, 0.6))
    fig.add_artist(first)
    branches = [Line2D([], [], color=P["fg"], ls=BRANCH_STYLES[b], lw=1.0) for b in BRANCHES]
    fig.legend(
        branches, [f"{BRANCH_NAMES[b]}" for b in BRANCHES], loc="center left", bbox_to_anchor=(0.86, 0.2)
    )
    fig.tight_layout(rect=(0, 0, 0.86, 1))
    return fig


def regimes(P: dict[str, Any]) -> Figure:
    """chi_st of ignition and extinction against the oxidizer temperature, merging at the cusp."""
    cases = load()["cases"]
    T = np.array([c["T_ox"] for c in cases if not c["monotonic"]])
    ext = np.array([c["chi_ext"] for c in cases if not c["monotonic"]])
    ign = [(c["T_ox"], c["chi_ign"]) for c in cases if not c["monotonic"] and c["chi_ign"] is not None]
    below = [c["T_ox"] for c in cases if not c["monotonic"] and c["chi_ign"] is None]
    mono = [c["T_ox"] for c in cases if c["monotonic"]]
    fig, ax = plt.subplots(figsize=(8.5, 5.2))
    ax.plot(T, ext, "-o", color=P["vermillion"], ms=5, label="extinction")
    Ti, ci = np.array([t for t, _ in ign]), np.array([c for _, c in ign])
    ax.plot(Ti, ci, "--s", color=P["blue"], ms=5, label="ignition")
    floor = min(cases[0]["chi_st"])
    for t in below:
        ax.annotate(
            "",
            xy=(t, floor),
            xytext=(t, floor * 4),
            arrowprops=dict(arrowstyle="->", color=P["blue"], lw=1.2),
        )
    ax.axvspan(max(T), min(mono), color=P["faint"], lw=0)
    ax.text(
        0.5 * (max(T) + min(mono)),
        0.5,
        "cusp",
        rotation=90,
        ha="center",
        va="center",
        transform=ax.get_xaxis_transform(),
        color=P["muted"],
    )
    ax.axhline(floor, color=P["mesh"], lw=0.8, ls=":")
    ax.text(T[0] + 30, floor * 1.25, r"chi_start", color=P["muted"], fontsize=11)
    for x, y, text in (
        (1000.0, 3.0e3, "extinguished branch only"),
        (850.0, 3.0, "all three branches"),
        (1900.0, 0.05, "burning branch only: autoignition"),
    ):
        ax.text(x, y, text, ha="center", va="center", color=P["muted"], fontsize=12)
    ax.set_yscale("log")
    ax.set_xlabel(r"oxidizer temperature $T_\mathrm{ox}$ (K)")
    ax.set_ylabel(CHI)
    ax.set_xlim(T[0] - 100, min(mono) + 100)
    fig.legend(loc="center left", bbox_to_anchor=(0.86, 0.5))
    fig.tight_layout(rect=(0, 0, 0.86, 1))
    return fig


def profile(P: dict[str, Any]) -> Figure:
    """T against Z of the burning flamelet below the ignition point and of the mixing solution."""
    case = next(c for c in load()["cases"] if "profile" in c)
    p = case["profile"]
    fig, ax = plt.subplots(figsize=(8.5, 5.0))
    ax.plot(
        p["Z"],
        p["T"],
        "-",
        color=P["vermillion"],
        label=rf"burning, $\chi_\mathrm{{st}}$ = {p['chi_st']:.3g} 1/s",
    )
    ax.plot(p["Z"], p["T_mixing"], "--", color=P["muted"], label=r"mixing solution: $C_\mathrm{MIN}$")
    ax.axvline(p["Z_st"], color=P["mesh"], lw=0.8, ls=":")
    ax.text(p["Z_st"] + 0.01, 0.95, r"$Z_\mathrm{st}$", transform=ax.get_xaxis_transform(), color=P["muted"])
    ax.set_xlim(0.0, 1.0)
    ax.set_xlabel(r"$Z$")
    ax.set_ylabel(r"$T$ (K)")
    ax.set_title(
        rf"$T_\mathrm{{ox}}$ = {case['T_ox']:g} K, below the ignition point "
        rf"$\chi_\mathrm{{st}}$ = {case['chi_ign']:.3g} 1/s",
        fontsize=13,
    )
    ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


FIGURES = {"preheat-s-curves": s_curves, "preheat-regimes": regimes, "preheat-profile": profile}


if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        save(name, FIGURES[name])
