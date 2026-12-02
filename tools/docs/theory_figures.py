"""Figures of the theory pages (about half a minute).

    uv run --extra dev python tools/docs/theory_figures.py [name ...]

The H2/N2 flame of the validation is solved here on 201 nodes; the remap figure takes the h2-air
preset's flamelets through the fpv model's own steps.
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
from figstyle import BRANCH_MARKERS, BRANCH_NAMES, BRANCH_STYLES, BRANCHES, PAIR, branch_colors, save
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from numpy.typing import NDArray
from scipy.stats import beta

from chemtab import fpv
from chemtab.manifold import state_fields
from chemtab.mechanism import Stream
from chemtab.remap import remap
from chemtab.solvers.counterflow_zspace import (
    UNSTABLE,
    CounterflowZspaceProblem,
    erfc_profile,
    fold_from_points,
    s_curve,
    z_grid,
)
from chemtab.sources.counterflow_zspace import CounterflowZspaceSource

Array = NDArray[np.float64]
FUEL = Stream({"H2": 0.5, "N2": 0.5}, 300.0)
AIR = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
CHI = r"$\chi_\mathrm{st}$ (1/s)"
Z_ST = {"H$_2$/N$_2$ and air": 0.3042, "CH$_4$ and air": 0.0552}
FOLD_DATA = Path(__file__).resolve().parent / "data" / "unstable_fold_ch4.json"
LEVEL_STYLES = ("-", "--", "-.", ":", (0, (5, 1, 1, 1, 1, 1)))


def branch_legend(fig: Figure, P: dict[str, Any], bottom: float = 0.0) -> None:
    colors = branch_colors(P)
    handles = [
        Line2D([], [], color=colors[b], ls=BRANCH_STYLES[b], lw=0.8, marker=BRANCH_MARKERS[b], ms=4.5, mew=0)
        for b in BRANCHES
    ]
    fig.legend(
        handles,
        [f"{BRANCH_NAMES[b]} branch" for b in BRANCHES],
        loc="lower center",
        ncol=3,
        bbox_to_anchor=(0.5, bottom),
    )


def s_curve_line(ax: Any, chi: Array, y: Array, branch: Array, P: dict[str, Any], ms: float = 3.0) -> None:
    colors = branch_colors(P)
    for b in BRANCHES:
        idx = np.flatnonzero(branch == b)
        if b == UNSTABLE and idx.size and idx[0] > 0:
            idx = np.concatenate([[idx[0] - 1], idx])
        ax.plot(
            chi[idx],
            y[idx],
            BRANCH_STYLES[b],
            color=colors[b],
            lw=0.8,
            marker=BRANCH_MARKERS[b],
            ms=ms,
            mew=0,
        )


# ------------------------------------------------------------------ steady flamelets


def chi_shape(P: dict[str, Any]) -> Figure:
    """The erfc profile chi(Z)/chi_st at the validation cases' Z_st, and the spacing of z_grid's 101
    nodes for each."""
    Z = np.linspace(0.0, 1.0, 2001)[1:-1]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    for k, (name, Z_st) in enumerate(Z_ST.items()):
        color, ls = P[PAIR[k]], ("-", "--")[k]
        axes[0].plot(
            Z, erfc_profile(Z, Z_st), ls, color=color, lw=1.8, label=f"{name}, $Z_\\mathrm{{st}} = {Z_st}$"
        )
        axes[0].plot(Z_st, 1.0, "o", color=color, ms=6)
        nodes = z_grid(101, Z_st)
        mid = 0.5 * (nodes[1:] + nodes[:-1])
        axes[1].plot(mid, np.diff(nodes), ls, color=color, lw=1.6, marker="o", ms=2.2, mew=0, label=name)
        axes[1].axvline(Z_st, color=color, lw=0.7, ls=":")
    axes[0].set_xlabel("$Z$")
    axes[0].set_ylabel(r"$\chi(Z)/\chi_\mathrm{st}$, erfc profile (analytic)")
    axes[0].set_ylim(0, 1.25 * axes[0].get_ylim()[1])
    axes[0].legend(loc="upper right", fontsize=12)
    axes[0].set_title("the default dissipation-rate profile", fontsize=13)
    axes[1].set_xlabel("$Z$")
    axes[1].set_ylabel(r"node spacing $\Delta Z$")
    axes[1].set_ylim(0, 1.25 * axes[1].get_ylim()[1])
    axes[1].set_title("z_grid with the default 101 nodes", fontsize=13)
    axes[1].legend(loc="upper right", fontsize=12)
    fig.tight_layout()
    return fig


@cache
def traced() -> tuple[Array, Array, Array, Array]:
    """The H2/N2 flame on 201 nodes: chi_st, peak temperature, branch and ln chi_st of every flamelet."""
    gas = ct.Solution("h2o2.yaml")
    curve = s_curve(CounterflowZspaceProblem(gas, FUEL, AIR, 101325.0, 201))
    lam = np.array([p.lam for p in curve.points])
    T = np.array([float(t.max()) for t in curve.T])
    return np.exp(lam), T, np.array([p.branch for p in curve.points]), lam


def fold(P: dict[str, Any]) -> Figure:
    """The extinction point between computed flamelets: the parabolas in arc length that fold() fits
    through the three flamelets around the largest chi_st, and their vertex."""
    chi, T, branch, lam = traced()
    lam_ext, T_ext = fold_from_points(
        [type("P", (), {"lam": a, "branch": b})() for a, b in zip(lam, branch, strict=True)], list(T)
    )
    i = int(np.argmax(np.where(branch <= UNSTABLE, lam, -np.inf)))
    pts = slice(i - 1, i + 2)
    seg = np.cumsum(
        [0.0] + [float(np.hypot(lam[k + 1] - lam[k], T[k + 1] - T[k])) for k in range(i - 1, i + 1)]
    )
    a, v = np.polyfit(seg, lam[pts], 2), np.polyfit(seg, T[pts], 2)
    s = np.linspace(seg[0], seg[-1], 200)
    fig = plt.figure(figsize=(12.5, 4.8))
    grid = fig.add_gridspec(1, 2, width_ratios=(1, 1.15), wspace=0.28)
    whole = fig.add_subplot(grid[0])
    s_curve_line(whole, chi, T, branch, P)
    whole.set_xscale("log")
    whole.set_xlabel(CHI)
    whole.set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
    whole.set_title("the H$_2$/N$_2$ flame's S-curve", fontsize=13)
    ax = fig.add_subplot(grid[1])
    near = np.abs(chi / np.exp(lam_ext) - 1.0) < 2e-4
    s_curve_line(ax, chi, T, branch, P, ms=5)
    ax.plot(np.exp(np.polyval(a, s)), np.polyval(v, s), color=P["fg"], lw=1.0, ls=(0, (1, 1.5)))
    ax.plot(chi[pts], T[pts], "o", ms=11, mfc="none", mec=P["fg"], mew=1.0)
    ax.plot(np.exp(lam_ext), T_ext, "*", ms=14, color=P["fg"], mew=0)
    lo = chi[near | (np.arange(len(chi)) == i)].min()
    ax.set_xlim(lo - 0.12 * (np.exp(lam_ext) - lo), np.exp(lam_ext) + 0.25 * (np.exp(lam_ext) - lo))
    sel = (chi > ax.get_xlim()[0]) & (branch <= UNSTABLE)
    pad = 0.15 * (T[sel].max() - T[sel].min())
    ax.set_ylim(T[sel].min() - pad, T[sel].max() + pad)
    ax.ticklabel_format(axis="x", style="plain", useOffset=False)
    ax.set_xlabel(CHI)
    ax.set_ylabel(r"$T_\mathrm{max}$ (K)")
    gap = 100 * (1 - chi[branch <= UNSTABLE].max() / np.exp(lam_ext))
    ax.set_title(
        f"the closest flamelet is {gap:.1g}% below the extinction "
        r"$\chi_\mathrm{st}$",
        fontsize=13,
    )
    handles = [
        Line2D([], [], ls="none", marker="o", ms=11, mfc="none", mec=P["fg"], mew=1.0),
        Line2D([], [], color=P["fg"], lw=1.0, ls=(0, (1, 1.5))),
        Line2D([], [], ls="none", marker="*", ms=14, color=P["fg"], mew=0),
    ]
    fig.legend(
        handles,
        ["the 3 flamelets of the fit", "parabolas in arc length", "extinction point (vertex)"],
        loc="lower center",
        ncol=3,
        bbox_to_anchor=(0.5, 0.09),
    )
    branch_legend(fig, P)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.92, bottom=0.33)
    return fig


def unstable_fold(P: dict[str, Any]) -> Figure:
    """The ch4-air S-curve at 0.5 atm, and its unstable branch around the fold on four grids, from
    tools/docs/unstable_fold_data.py."""
    data = json.loads(FOLD_DATA.read_text())
    c = data["curve"]
    chi, T, branch = (np.array(c[k]) for k in ("chi_st", "T_max", "branch"))
    fig = plt.figure(figsize=(12.5, 4.8))
    grid = fig.add_gridspec(1, 2, width_ratios=(1, 1.15), wspace=0.28)
    whole = fig.add_subplot(grid[0])
    s_curve_line(whole, chi, T, branch, P)
    whole.set_xscale("log")
    whole.set_xlabel(CHI)
    whole.set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
    whole.set_title("CH$_4$ and air at 0.5 atm, 201 nodes", fontsize=13)
    ax = fig.add_subplot(grid[1])
    lo, hi = 0.1315, 0.1395
    whole.axvspan(lo, hi, color=P["mesh"], lw=0)
    colors, markers = ("muted", "blue", "orange", "vermillion"), ("o", "s", "^", "D")
    for g, color, marker in zip(data["grids"], colors, markers, strict=True):
        x, y = np.array(g["chi_st"]), np.array(g["T_max"])
        near = (x > lo) & (x < hi)
        turns = g["turns"]
        width = 100 * (turns[1] / turns[0] - 1) if len(turns) == 2 else 0.0
        ax.plot(
            x[near],
            y[near],
            "-",
            color=P[color],
            lw=0.9,
            marker=marker,
            ms=3.5,
            mew=0,
            label=f"{g['label']}: $\\Delta Z$ = {g['dZ']:.1e}, fold {width:.2f}% wide",
        )
    ax.ticklabel_format(axis="x", style="plain", useOffset=False)
    ax.set_xlim(lo, hi)
    ax.set_xlabel(CHI)
    ax.set_ylabel(r"$T_\mathrm{max}$ (K)")
    ax.set_title("the unstable branch around its fold", fontsize=13)
    ax.legend(loc="lower right", fontsize=10)
    branch_legend(fig, P)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.92, bottom=0.22)
    return fig


# ------------------------------------------------------------------ tables


def beta_pdf(P: dict[str, Any]) -> Figure:
    """The beta PDF of Z at two means and several normalized variances."""
    z = np.linspace(0.0, 1.0, 2001)[1:-1]
    cmap = plt.get_cmap(P["cmap"])
    levels = (0.01, 0.05, 0.2, 0.5, 0.9)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    for ax, mean in zip(axes, (0.3, 0.06), strict=True):
        for k, sz in enumerate(levels):
            a, b = mean * (1 / sz - 1), (1 - mean) * (1 / sz - 1)
            ax.plot(
                z,
                beta.pdf(z, a, b),
                ls=LEVEL_STYLES[k],
                color=cmap(k / (len(levels) - 1)),
                lw=1.6,
                label=f"$S_Z = {sz:.3g}$",
            )
        ax.axvline(mean, color=P["muted"], lw=0.7)
        ax.set_xlabel("$Z$")
        ax.set_title(rf"$\tilde Z = {mean:.3g}$", fontsize=13)
        ax.set_ylim(0, 12)
    axes[0].set_ylabel("beta PDF $P(Z)$ (analytic)")
    axes[1].legend(loc="upper right", fontsize=12)
    fig.tight_layout()
    return fig


@cache
def column() -> dict[str, Any]:
    """The h2-air preset's flamelets through the fpv model's steps at the Z node nearest Z_st: the mean
    C and T0 of each flamelet, in C_st order, at several S_Z, and each remapped column."""
    gas = ct.Solution("h2o2.yaml")
    states = CounterflowZspaceSource(FUEL, AIR, 101325.0).solve(gas, "h2o2.yaml", "")
    states = fpv.with_mixing(gas, states)
    weights = {"H2O": 1.0}
    C = states.progress(gas, weights)
    Z_st = states.streams.Z_st if states.streams is not None else 0.5
    order = np.argsort([np.interp(Z_st, states.nodes, c) for c in C], kind="stable")
    states = states.select(order)
    T0 = state_fields(gas, states.T, states.Y, states.pressure, weights, ["H2O"])["T0"]
    Z = states.nodes[np.argmin(np.abs(states.nodes - Z_st))]
    SZ = np.array([0.0, 0.05, 0.3])
    mean = fpv.integrate({"C": C[order], "T0": T0}, states.nodes, SZ, np.array([Z]))
    lam = np.linspace(0.0, 1.0, 41)
    r = remap(mean["C"][:, 0, :], {"T0": mean["T0"][:, 0, :]}, lam)
    return dict(Z=Z, SZ=SZ, C=mean["C"][:, 0, :], T0=mean["T0"][:, 0, :], lam=lam, remapped=r)


def remap_figure(P: dict[str, Any]) -> Figure:
    """The mean C of each flamelet in label order, the flamelets the remap keeps and drops, and the
    column of T0 against LAMBDA it gives."""
    c = column()
    cmap = plt.get_cmap(P["cmap"])
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5))
    index = np.arange(c["C"].shape[0])
    for k, sz in enumerate(c["SZ"]):
        color = cmap(k / 2)
        Ck, Tk = c["C"][:, k], c["T0"][:, k]
        keep = [0]
        for i in range(1, len(Ck)):
            if Ck[i] > Ck[keep[-1]]:
                keep.append(i)
        dropped = np.setdiff1d(index, keep)
        assert len(dropped) == c["remapped"].dropped[k]
        marker = ("o", "s", "D")[k]
        axes[0].plot(index[keep], Ck[keep], marker, color=color, ms=3.5, mew=0, ls="none")
        axes[0].plot(index[dropped], Ck[dropped], "x", color=color, ms=5, mew=1.0, ls="none")
        lo, hi = c["remapped"].C_MIN[k], c["remapped"].C_MAX[k]
        span = hi - lo if hi > lo else 1.0
        axes[1].plot(c["lam"], c["remapped"].fields["T0"][k], ls=LEVEL_STYLES[k], color=color, lw=1.4)
        axes[1].plot((Ck[keep] - lo) / span, Tk[keep], marker, color=color, ms=3.5, mew=0, ls="none")
        axes[0].plot([], [], marker, color=color, ls=LEVEL_STYLES[k], lw=1.4, ms=5, label=f"$S_Z = {sz:.3g}$")
    axes[0].plot([], [], "x", color=P["fg"], ms=5, mew=1.0, ls="none", label="dropped from the column")
    axes[0].set_xlabel(r"flamelet, in the order of $C_\mathrm{st}$")
    axes[0].set_ylabel(r"mean progress variable $\tilde C$")
    axes[0].legend(loc="upper left", fontsize=12)
    axes[0].set_title(rf"$\tilde Z = {c['Z']:.3g}$, the node nearest $Z_\mathrm{{st}}$", fontsize=13)
    axes[1].set_xlabel(r"$\Lambda = (\tilde C - C_\mathrm{min}) / (C_\mathrm{max} - C_\mathrm{min})$")
    axes[1].set_ylabel(r"$T_0$ (K)")
    axes[1].set_title(r"the column on 41 $\Lambda$ nodes, and the kept flamelets", fontsize=13)
    fig.tight_layout()
    return fig


FIGURES = {
    "chi-shape": chi_shape,
    "fold": fold,
    "unstable-fold": unstable_fold,
    "beta-pdf": beta_pdf,
    "remap": remap_figure,
}


if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        save(name, FIGURES[name])
