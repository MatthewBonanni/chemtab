"""Figures of the validation page (about ten minutes).

    uv run --extra dev python tools/docs/validation_figures.py [name ...]

off-table builds the ch4-air preset's fpv table (FFCM-2) with the counterflow zspace source and
records what the build's own off-table check measures: every flamelet, and the flamelet solved
halfway in ln(chi_st) between every two neighbors of the burning and unstable branches.
grid-convergence reads the grid study of validate_counterflow_zspace.py from data/.
"""

from __future__ import annotations

import json
import sys
from functools import cache
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from figstyle import (
    BRANCH_MARKERS,
    BRANCH_NAMES,
    BRANCH_STYLES,
    BRANCHES,
    BURNING,
    PAIR,
    UNSTABLE,
    branch_colors,
    save,
)
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter
from numpy.typing import NDArray

from chemtab import api
from chemtab.config import PRESETS, parse
from chemtab.mechanism import Stream

Array = NDArray[np.float64]
DATA = Path(__file__).parent / "data"
CHI = r"$\chi_\mathrm{st}$ (1/s)"
FUEL = Stream({"H2": 0.5, "N2": 0.5}, 300.0)
AIR = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
CONFIG = """[mechanism]
file = "h2o2.yaml"

[streams.fuel]
X = { H2 = 0.5, N2 = 0.5 }
T = 300.0

[streams.oxidizer]
X = { O2 = 0.21, N2 = 0.79 }
T = 300.0

[source]
type = "counterflow_zspace"
pressure = 101325.0

[table]
model = "fpv"
progress_variable = { H2O = 1.0 }
output = "h2_fpv.h5"
species = ["OH", "H2O"]
"""
CASES = {"h2": "H$_2$/N$_2$", "ch4": "CH$_4$"}


@cache
def checked() -> dict[str, Any]:
    """The ch4-air preset's build, with what its off-table check measured at every placement: each
    state's largest error (the table's flamelets and the flamelet solved halfway in ln(chi_st) between
    every two neighbors on the burning and unstable branches), and its largest error where C labels
    it, as OffTable.labeled measures it."""
    placements: list[dict[str, Array]] = []
    real = api.off_table

    def recording(extra, gas, table, states=None):  # type: ignore[no-untyped-def]
        e = api.off_table_errors(extra, gas, table, states)
        fold = (e.ambiguity > api.OFF_TABLE_TOLERANCE) | (e.shift > api.MOVED)
        tied = ~fold & (e.tie > api.OFF_TABLE_TOLERANCE)
        placements.append(
            dict(
                chi=extra.labels["chi_st"],
                branch=extra.labels["branch"].astype(int),
                peak=extra.T.max(axis=1),
                error=e.error.max(axis=1),
                labeled=np.where(fold, 0.0, np.where(tied, e.near, e.error)).max(axis=1),
                bound=0.5 * float(e.ambiguity.max()),
            )
        )
        return real(extra, gas, table, states)

    api.off_table = recording
    try:
        result = api.build(parse(PRESETS["ch4-air"]))
    finally:
        api.off_table = real
    states = result.states
    return dict(
        chi=states.labels["chi_st"],
        peak=states.T.max(axis=1),
        branch=states.labels["branch"],
        n=len(states),
        placements=placements,
        check=result.off_table,
        grids=[{a: len(t.axes[a].nodes) for a in t.axes} for t in [result.table]],
    )


def s_curve(ax: Any, chi: Array, y: Array, branch: Array, P: dict[str, Any]) -> None:
    colors = branch_colors(P)
    burning = np.flatnonzero(branch == BURNING)
    for b in BRANCHES:
        idx = np.flatnonzero(branch == b)
        idx = idx[np.argsort(-chi[idx] if b == UNSTABLE else chi[idx], kind="stable")]
        line = np.concatenate([[burning[np.argmax(chi[burning])]], idx]) if b == UNSTABLE else idx
        ax.plot(chi[line], y[line], BRANCH_STYLES[b], color=colors[b], lw=0.8)
        ax.plot(chi[idx], y[idx], BRANCH_MARKERS[b], color=colors[b], ms=3.2, mew=0, ls="none")


def off_table(P: dict[str, Any]) -> Figure:
    """The states of the build's off-table check on the S-curve, and each one's error at the first
    placement and at the one kept."""
    d = checked()
    colors = branch_colors(P)
    first, kept = d["placements"][0], d["placements"][-1]
    mid = np.arange(len(kept["chi"])) < len(kept["chi"]) - d["n"]
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.9))
    s_curve(axes[0], d["chi"], d["peak"], d["branch"], P)
    axes[0].plot(kept["chi"][mid], kept["peak"][mid], "x", color=P["fg"], ms=4.5, mew=0.9, ls="none")
    axes[0].set_xscale("log")
    axes[0].set_xlabel(CHI)
    axes[0].set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
    axes[0].set_title(f"{d['n']} flamelets of the table, {int(mid.sum())} between them", fontsize=13)
    if len(d["placements"]) > 1:
        axes[1].plot(first["chi"], 100 * first["labeled"], ".", color=P["muted"], ms=3, ls="none")
    for b in (BURNING, UNSTABLE):
        sel = kept["branch"] == b
        folds = sel & (kept["error"] > kept["labeled"])
        axes[1].plot(
            kept["chi"][folds],
            100 * kept["error"][folds],
            BRANCH_MARKERS[b],
            mfc="none",
            mec=colors[b],
            mew=0.8,
            ms=4,
            ls="none",
        )
        axes[1].plot(
            kept["chi"][sel],
            100 * kept["labeled"][sel],
            BRANCH_MARKERS[b],
            color=colors[b],
            mew=0,
            ms=4,
            ls="none",
        )
    axes[1].axhline(200 * kept["bound"], color=P["muted"], lw=1.0, ls=":")
    axes[1].text(
        0.02,
        200 * kept["bound"],
        f" twice the bound, {200 * kept['bound']:.1f}%",
        transform=axes[1].get_yaxis_transform(),
        va="bottom",
        fontsize=11,
        color=P["muted"],
    )
    axes[1].axhline(100 * api.OFF_TABLE_TOLERANCE, color=P["muted"], lw=1.0, ls="--")
    axes[1].text(
        0.02,
        100 * api.OFF_TABLE_TOLERANCE,
        " tolerance, 0.5%",
        transform=axes[1].get_yaxis_transform(),
        va="bottom",
        fontsize=11,
        color=P["muted"],
    )
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlabel(CHI)
    axes[1].set_ylabel(r"largest $|T_0 - T|$ / $T_\mathrm{max}$ (%)")
    axes[1].set_title(r"table lookup at $S_Z = 0$ against each state", fontsize=13)
    axes[1].set_ylim(2e-4, 30.0)
    axes[1].set_yticks([0.001, 0.01, 0.1, 0.5, 1.0, 10.0], ["0.001", "0.01", "0.1", "0.5", "1", "10"])
    axes[1].yaxis.set_minor_formatter(NullFormatter())
    handles = [
        Line2D([], [], color=colors[b], ls=BRANCH_STYLES[b], lw=0.8, marker=BRANCH_MARKERS[b], ms=4.5, mew=0)
        for b in BRANCHES
    ]
    labels = [f"{BRANCH_NAMES[b]} branch" for b in BRANCHES]
    handles += [
        Line2D([], [], color=P["fg"], marker="x", ms=5, mew=0.9, ls="none"),
        Line2D([], [], marker="o", ms=5, mfc="none", mec=P["fg"], mew=0.9, ls="none"),
    ]
    labels += ["solved between two neighbors", r"largest error, where $C$ folds back"]
    handles.append(Line2D([], [], color=P["fg"], marker="o", ms=5, mew=0, ls="none"))
    labels.append(r"largest error where $C$ labels the state")
    if len(d["placements"]) > 1:
        handles.append(Line2D([], [], color=P["muted"], marker=".", ms=5, ls="none"))
        labels.append("the same, first placement")
    fig.legend(handles, labels, loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.14, 1, 1))
    return fig


def grid_convergence(P: dict[str, Any]) -> Figure:
    """The change of the extinction chi_st and of T_max at chi_st = 1 1/s from each grid to the finest."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    for k, (case, label) in enumerate(CASES.items()):
        study = json.loads((DATA / f"counterflow_zspace_{case}.json").read_text())["grid_study"]
        n = np.array([s["n_Z"] for s in study])
        chi = np.array([s["extinction"]["chi_st"] for s in study])
        T1 = np.array([s["T_max_at_chi_1"] for s in study])
        finest = int(np.argmax(n))
        coarser = n < n[finest]
        style = dict(color=P[PAIR[k]], ls=("-", "--")[k], marker=("o", "s")[k], ms=6, lw=1.5)
        axes[0].plot(n[coarser], 100 * np.abs(chi[coarser] / chi[finest] - 1), label=label, **style)
        axes[1].plot(n[coarser], np.abs(T1[coarser] - T1[finest]), label=label, **style)
    for ax in axes:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel(r"nodes in $Z$")
        ax.set_xticks([51, 101, 201], ["51", "101", "201"])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.legend(fontsize=12)
    axes[0].set_ylabel(r"extinction $\chi_\mathrm{st}$, change to 401 nodes (%)")
    axes[1].set_ylabel(r"$T_\mathrm{max}$ at $\chi_\mathrm{st} = 1\,\mathrm{1/s}$, change to 401 nodes (K)")
    fig.tight_layout()
    return fig


FIGURES = {"off-table": off_table, "grid-convergence": grid_convergence}


if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        save(name, FIGURES[name])
