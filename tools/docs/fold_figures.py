"""Figures of the single-valuedness limit, from the ch4-air preset's table with every flamelet kept.

    uv run --extra dev python tools/docs/fold_figures.py [name ...]

Draws tools/docs/data/fold_ch4.json, which tools/docs/fold_data.py writes from chemtab.api.build.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from figstyle import BRANCH_MARKERS, BRANCH_NAMES, BRANCH_STYLES, BURNING, UNSTABLE, branch_colors, save
from matplotlib.colors import LogNorm
from matplotlib.figure import Figure

DATA = Path(__file__).resolve().parent / "data" / "fold_ch4.json"
CHI = r"$\chi_\mathrm{st}$ (1/s)"


def load() -> dict[str, Any]:
    data: dict[str, Any] = json.loads(DATA.read_text())
    return data


def s_curve(P: dict[str, Any]) -> Figure:
    """Peak temperature and C_st of every flamelet of the table against chi_st, by branch."""
    d = load()["flamelets"]
    chi, branch = np.array(d["chi_st"]), np.array(d["branch"])
    colors = branch_colors(P)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    for ax, key, label in ((axes[0], "T_max", "peak temperature (K)"), (axes[1], "C_st", r"$C_\mathrm{st}$")):
        y = np.array(d[key])
        for b in (BURNING, UNSTABLE, 2):
            mine = branch == b
            order = np.argsort(chi[mine])
            ax.plot(
                chi[mine][order],
                y[mine][order],
                ls=BRANCH_STYLES[b],
                marker=BRANCH_MARKERS[b],
                ms=3.5,
                color=colors[b],
                label=f"{BRANCH_NAMES[b]} ({int(mine.sum())})",
            )
        ax.set_xscale("log")
        ax.set_xlabel(CHI)
        ax.set_ylabel(label)
    axes[0].legend(loc="center left")
    fig.suptitle("ch4-air preset: every flamelet of the S-curve is in the table", fontsize=14)
    fig.tight_layout()
    return fig


def column(P: dict[str, Any]) -> Figure:
    """C and the adjusted C along the S-curve in the column where the adjustment is largest, and T
    against C there."""
    d = load()["column"]
    s, C, fit, T = (np.array(d[k]) for k in ("s", "C", "adjusted", "T"))
    branch = np.array(d["branch"])
    colors = branch_colors(P)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    ax = axes[0]
    ax.plot(s, C, color=P["muted"], lw=1.0, zorder=1)
    for b in (BURNING, UNSTABLE, 2):
        mine = branch == b
        ax.plot(s[mine], C[mine], BRANCH_MARKERS[b], ms=4, color=colors[b], ls="none", label=BRANCH_NAMES[b])
    ax.plot(s, fit, color=P["fg"], lw=1.6, label="adjusted $C$")
    ax.set_xlim(0, 1)
    ax.set_xlabel(r"position along the S-curve, $s$")
    ax.set_ylabel(rf"$C$ at $Z = {d['Z']:.3g}$")
    ax.legend(loc="upper left")
    ax = axes[1]
    ax.plot(C, T, color=P["muted"], lw=1.0, label="the S-curve: $T$ at its true $C$")
    ax.plot(fit, T, color=P["fg"], lw=1.6, label="the table: $T$ at the adjusted $C$")
    ax.set_xlabel(rf"$C$ at $Z = {d['Z']:.3g}$")
    ax.set_ylabel(rf"temperature at $Z = {d['Z']:.3g}$ (K)")
    ax.legend(loc="upper left")
    fig.suptitle(
        rf"ch4-air preset: the column $Z = {d['Z']:.3g}$, $S_Z = 0$, where $C$ folds back most", fontsize=14
    )
    fig.tight_layout()
    return fig


def error_map(P: dict[str, Any]) -> Figure:
    """The off-table check's temperature error of every state over (Z, chi_st), burning and unstable
    branches."""
    data = load()
    d = data["states"]
    Z, chi, branch = np.array(d["Z"]), np.array(d["chi_st"]), np.array(d["branch"])
    error = 100 * np.array(d["error"])
    tol = 100 * data["check"]["tolerance"]
    norm = LogNorm(vmin=1e-3, vmax=max(float(error.max()), 10 * tol))
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4), sharex=True, sharey=True, layout="constrained")
    for ax, b in zip(axes, (BURNING, UNSTABLE), strict=True):
        mine = np.flatnonzero(branch == b)
        mine = mine[np.argsort(chi[mine])]
        values = np.maximum(error[mine], 1e-3)
        mesh = ax.pcolormesh(
            Z, chi[mine], values, cmap=P["cmap"], norm=norm, shading="nearest", rasterized=True
        )
        ax.contour(Z, chi[mine], values, levels=[tol], colors=[P["fg"]], linewidths=0.9)
        ax.set_yscale("log")
        ax.set_xlim(0, 1)
        ax.set_xlabel(r"$Z$")
        ax.set_title(f"{BRANCH_NAMES[b]} branch, worst {error[mine].max():.2g}%")
    axes[0].set_ylabel(CHI)
    bar = fig.colorbar(mesh, ax=list(axes), shrink=0.9)
    bar.set_label(f"temperature error, % of the state's peak (line: {tol:g}%)")
    fig.suptitle("ch4-air preset: the off-table check at each state's true $C$, $S_Z = 0$", fontsize=14)
    return fig


def near_tie(P: dict[str, Any]) -> Figure:
    """T against C near the state the check holds to a near-tie with the largest error at its own T:
    the S-curve passes twice through the LAMBDA cell that holds it, and the table, linear across the
    cell, lies between the two passes."""
    d = load()["tie"]
    C, T, branch, k = np.array(d["C"]), np.array(d["T"]), np.array(d["branch"]), d["k"]
    nodes, lo, hi = np.array(d["nodes"]), *d["cell"]
    colors = branch_colors(P)
    fig, ax = plt.subplots(figsize=(7.5, 4.6), layout="constrained")
    for x in nodes:
        ax.axvline(x, color=P["muted"], lw=0.5, alpha=0.5, zorder=0)
    ax.axvspan(lo, hi, color=P["muted"], alpha=0.18, lw=0, zorder=0, label=r"the state's $\Lambda$ cell")
    ax.plot(C, T, color=P["muted"], lw=1.0, zorder=1, label="the S-curve")
    inside = (C >= nodes[0]) & (C <= nodes[-1])
    for b in (BURNING, UNSTABLE, 2):
        mine = inside & (branch == b)
        mine[k] = False
        if mine.any():
            ax.plot(
                C[mine], T[mine], BRANCH_MARKERS[b], ms=4, color=colors[b], ls="none", label=BRANCH_NAMES[b]
            )
    ax.plot(d["table"]["C"], d["table"]["T"], color=P["fg"], lw=1.6, label="the table")
    ax.plot(C[k], T[k], "D", ms=7, mfc="none", mec=P["fg"], mew=1.4, ls="none", label="the state")
    ax.set_xlim(nodes[0], nodes[-1])
    near = inside | (np.arange(len(C)) == k)
    pad = 0.08 * float(np.ptp(T[near]))
    ax.set_ylim(float(T[near].min()) - pad, float(T[near].max()) + pad)
    ax.set_xlabel(rf"$C$ at $Z = {d['Z']:.3g}$")
    ax.set_ylabel(rf"temperature at $Z = {d['Z']:.3g}$ (K)")
    ax.legend(loc="upper left", fontsize=10)
    ax.set_title(
        rf"ch4-air preset: a near-tie of $C$, unstable $\chi_\mathrm{{st}}$ = {d['chi_st']:.2g} 1/s, "
        rf"{100 * d['error']:.2g}% at its own $T$",
        fontsize=12,
    )
    return fig


FIGURES = {"fold-s-curve": s_curve, "fold-column": column, "fold-error": error_map, "fold-near-tie": near_tie}


if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        save(name, FIGURES[name])
