"""Figures of the validation page (about two minutes).

    uv run --extra dev python tools/docs/validation_figures.py [name ...]

off-table builds the h2-air preset's fpv table with the counterflow zspace source, solves a flamelet
halfway in ln(chi_st) between every two neighbors of the burning and unstable branches, and compares
each with the table's lookup as the build's own off-table check does. grid-convergence reads the
grid study of validate_counterflow_zspace.py from data/.
"""

from __future__ import annotations

import json
import sys
from functools import cache
from pathlib import Path
from typing import Any

import cantera as ct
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
from chemtab.config import parse
from chemtab.mechanism import Stream
from chemtab.solvers.counterflow_zspace import solve_fixed
from chemtab.sources.counterflow_zspace import CounterflowZspaceSource
from chemtab.states import StateSet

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
def between() -> dict[str, Any]:
    """The table's states, and for every two neighbors on the burning and unstable branches the
    flamelet solved halfway between them: its chi_st, peak temperature, branch and off-table error."""
    result = api.build(parse(CONFIG))
    states = result.states
    gas = ct.Solution("h2o2.yaml")
    source = CounterflowZspaceSource(FUEL, AIR, 101325.0)
    problem = source.problem(gas)
    assert np.allclose(problem.Z, states.nodes)
    chi, branch = states.labels["chi_st"], states.labels["branch"]
    peak = states.T.max(axis=1)
    rows: list[tuple[float, float, int, float]] = []
    for b in (BURNING, UNSTABLE):
        idx = np.flatnonzero(branch == b)
        idx = idx[np.argsort(chi[idx] if b == BURNING else -chi[idx], kind="stable")]
        for a, c in zip(idx[:-1], idx[1:], strict=True):
            lam = 0.5 * float(np.log(chi[a]) + np.log(chi[c]))
            Y0 = 0.5 * (states.Y[a, 1:-1] + states.Y[c, 1:-1])
            Y, _ = solve_fixed(problem.op, Y0, lam, source.continuation())
            T = problem.temperature(Y)
            lo, hi = sorted((peak[a], peak[c]))
            assert lo - 1.0 <= T.max() <= hi + 1.0, (b, np.exp(lam), T.max(), lo, hi)
            extra = StateSet(
                states.mechanism,
                states.pressure,
                "Z",
                problem.Z.copy(),
                T[None],
                np.maximum(problem.op.full(Y), 0.0)[None],
                {"chi_st": np.array([np.exp(lam)]), "branch": np.array([b], dtype=np.int64)},
                states.streams,
                states.settings,
            )
            rows.append((np.exp(lam), float(T.max()), b, api.off_table(extra, gas, result.table).error))
    mid = np.array(rows)
    return dict(
        chi=chi,
        peak=peak,
        branch=branch,
        mid_chi=mid[:, 0],
        mid_peak=mid[:, 1],
        mid_branch=mid[:, 2].astype(int),
        error=mid[:, 3],
        check=result.off_table,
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
    """The flamelets solved between the table's, on the S-curve, and their off-table errors."""
    d = between()
    colors = branch_colors(P)
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.9))
    s_curve(axes[0], d["chi"], d["peak"], d["branch"], P)
    axes[0].plot(d["mid_chi"], d["mid_peak"], "x", color=P["fg"], ms=4.5, mew=0.9, ls="none")
    axes[0].set_xscale("log")
    axes[0].set_xlabel(CHI)
    axes[0].set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
    axes[0].set_title(
        f"{len(d['chi'])} flamelets of the table, {len(d['mid_chi'])} between them", fontsize=13
    )
    for b in (BURNING, UNSTABLE):
        sel = d["mid_branch"] == b
        axes[1].plot(
            d["mid_chi"][sel],
            100 * d["error"][sel],
            BRANCH_MARKERS[b],
            color=colors[b],
            ms=4,
            mew=0,
            ls="none",
        )
    check = d["check"]
    axes[1].plot(
        check.labels["chi_st"], 100 * check.error, "o", ms=10, mfc="none", mec=P["fg"], mew=1.0, ls="none"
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
    axes[1].set_yticks([0.02, 0.05, 0.1, 0.2, 0.5, 1.0], ["0.02", "0.05", "0.1", "0.2", "0.5", "1"])
    axes[1].yaxis.set_minor_formatter(NullFormatter())
    axes[1].set_xlabel(CHI)
    axes[1].set_ylabel(r"largest $|T_0 - T|$ / $T_\mathrm{max}$ (%)")
    axes[1].set_title(r"table lookup at $S_Z = 0$ against the solved flamelet", fontsize=13)
    handles = [
        Line2D([], [], color=colors[b], ls=BRANCH_STYLES[b], lw=0.8, marker=BRANCH_MARKERS[b], ms=4.5, mew=0)
        for b in BRANCHES
    ]
    labels = [f"{BRANCH_NAMES[b]} branch" for b in BRANCHES]
    handles += [
        Line2D([], [], color=P["fg"], marker="x", ms=5, mew=0.9, ls="none"),
        Line2D([], [], marker="o", ms=9, mfc="none", mec=P["fg"], mew=1.0, ls="none"),
    ]
    labels += ["solved between two neighbors", "the build's own off-table check"]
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
