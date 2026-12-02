"""Figures of the getting-started page and the user guide (about two minutes).

    uv run --extra dev python tools/docs/guide_figures.py

The h2-air preset's table and S-curves are solved here; the counterflow cantera source's S-curves
and the mechanism comparison come from tools/docs/data/sources_h2.json and mechanisms_ch4.json,
written by tools/docs/sources_data.py and tools/docs/mechanisms_data.py.
"""

from __future__ import annotations

import json
import sys
import tempfile
from functools import cache
from pathlib import Path
from typing import Any

import cantera as ct
import h5py
import matplotlib.pyplot as plt
import numpy as np
from figstyle import BRANCH_MARKERS as MARKERS
from figstyle import BRANCH_NAMES as NAMES
from figstyle import BRANCH_STYLES as STYLES
from figstyle import BRANCHES, PAIR, bare, branch_colors, label, save
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from numpy.typing import NDArray

from chemtab import api, fpv
from chemtab.config import PRESETS, parse
from chemtab.grids import Grid
from chemtab.mechanism import Stream
from chemtab.solvers.counterflow_zspace import (
    BURNING,
    EXTINGUISHED,
    UNSTABLE,
    ContinuationSettings,
    CounterflowZspaceProblem,
    fold_from_points,
    s_curve,
)
from chemtab.sources.precomputed import PrecomputedSource

DATA = Path(__file__).resolve().parent / "data"
Array = NDArray[np.float64]

CHI = r"$\chi_\mathrm{st}$ (1/s)"
TMAX = r"peak temperature $T_\mathrm{max}$ (K)"
FUEL = Stream({"H2": 0.5, "N2": 0.5}, 300.0)
AIR = Stream({"O2": 0.21, "N2": 0.79}, 300.0)


def load(name: str) -> dict[str, Any]:
    data: dict[str, Any] = json.loads((DATA / name).read_text())
    return data


def s_curve_line(
    ax: Any,
    chi: Array,
    y: Array,
    branch: Array,
    colors: dict[int, str] | str,
    ms: float = 3.0,
    filled: bool = True,
    lw: float = 0.8,
    zorder: float = 2,
) -> None:
    """Every state as a marker, shaped by branch, joined by a thin line per branch in S-curve order (the
    unstable branch joined to the burning branch at extinction, the extinguished branch by chi_st)."""
    chi, y, branch = np.asarray(chi), np.asarray(y), np.asarray(branch)
    for b in BRANCHES:
        idx = np.flatnonzero(branch == b)
        if not idx.size:
            continue
        color = colors if isinstance(colors, str) else colors[b]
        if b == EXTINGUISHED:
            idx = idx[np.argsort(chi[idx], kind="stable")]
        line = idx
        if b == UNSTABLE and idx[0] > 0 and branch[idx[0] - 1] == BURNING:
            line = np.concatenate([[idx[0] - 1], idx])
        ax.plot(chi[line], y[line], STYLES[b], color=color, lw=lw, zorder=zorder)
        face = color if filled else "none"
        ax.plot(
            chi[idx],
            y[idx],
            MARKERS[b],
            ms=ms,
            mfc=face,
            mec=color,
            mew=0 if filled else 0.9,
            ls="none",
            zorder=zorder,
        )


def branch_handles(P: dict[str, Any], color: str | None = None) -> tuple[list[Line2D], list[str]]:
    colors = branch_colors(P)
    handles = [
        Line2D([], [], color=color or colors[b], ls=STYLES[b], lw=0.8, marker=MARKERS[b], ms=4.5, mew=0)
        for b in BRANCHES
    ]
    return handles, [f"{NAMES[b]} branch" for b in BRANCHES]


def pair_handle(k: int, P: dict[str, Any]) -> Line2D:
    """The legend entry of the first (k = 0, filled) or second (k = 1, open) of two series."""
    color = P[PAIR[k]]
    return Line2D(
        [],
        [],
        color=color,
        lw=2.0,
        marker="o",
        ms=7 if k else 5,
        mfc=color if k == 0 else "none",
        mec=color,
        mew=1.2,
    )


def pair_line(ax: Any, k: int, chi: Array, y: Array, branch: Array, P: dict[str, Any]) -> None:
    """The S-curve of the first (filled markers) or second (open, larger markers) of two series."""
    s_curve_line(ax, chi, y, branch, P[PAIR[k]], ms=3.2 + 2.5 * k, filled=k == 0, zorder=2 + k)


def two_legends(fig: Figure, names: list[str], P: dict[str, Any], bottom: float) -> None:
    """A row of the two series' colors and markers above a row of the branches' line styles."""
    fig.legend(
        [pair_handle(k, P) for k in range(len(names))],
        names,
        loc="lower center",
        bbox_to_anchor=(0.5, bottom / 2),
        ncol=len(names),
    )
    handles, labels = branch_handles(P, P["fg"])
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=3)


# ------------------------------------------------------------------ the h2-air preset's table, with the
# placement's grid at every iteration


GRIDS: list[dict[str, Array]] = []
_measure = fpv.interpolation_error


def _recording(manifold: Any, axes: Any, table: Any, controlled: Any = (), block: int = 8) -> fpv.Errors:
    GRIDS.append({a: np.array(axes[a]) for a in fpv.AXES})
    return _measure(manifold, axes, table, controlled, block)


fpv.interpolation_error = _recording  # type: ignore[assignment]
RESULT = api.build(parse(PRESETS["h2-air"]))
fpv.interpolation_error = _measure  # type: ignore[assignment]
TABLE = RESULT.table
STATES = RESULT.states
Z_ST = TABLE.stoichiometric_mixture_fraction


# ------------------------------------------------------------------ getting started


@cache
def traced(nodes: int, angle: float) -> tuple[Array, Array, Array, float, float]:
    """The H2/N2 flame's S-curve on nodes in Z with max_angle: chi_st, peak temperature and branch of
    every flamelet, and ln chi_st and the peak temperature at extinction."""
    gas = ct.Solution("h2o2.yaml")
    problem = CounterflowZspaceProblem(gas, FUEL, AIR, 101325.0, nodes)
    curve = s_curve(problem, settings=ContinuationSettings(max_angle=angle))
    T_max = [float(T.max()) for T in curve.T]
    lam, T_ext = fold_from_points(curve.points, T_max)
    chi = np.array([p.chi_st for p in curve.points])
    return chi, np.array(T_max), np.array([p.branch for p in curve.points]), lam, T_ext


def first_s_curve(P: dict[str, Any]) -> Figure:
    """The getting-started page's S-curve: the H2/N2 flame on 101 nodes with the default settings."""
    chi, T_max, branch, lam, T_ext = traced(101, 0.1)
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    s_curve_line(ax, chi, T_max, branch, branch_colors(P), ms=3.4)
    ax.plot(np.exp(lam), T_ext, "*", ms=13, color=P["fg"], mew=0, zorder=5)
    ax.annotate(
        f"extinction\n{np.exp(lam):.0f} 1/s, {T_ext:.0f} K",
        (np.exp(lam), T_ext),
        xytext=(2.2e3, 1750),
        ha="center",
        va="bottom",
        fontsize=12,
        color=P["fg"],
        arrowprops=dict(arrowstyle="-", color=P["muted"], lw=0.8, shrinkB=6),
    )
    label(ax, 0.3, 2075, "burning branch", P, color=P["vermillion"], size=12)
    label(ax, 0.3, 1060, "unstable branch", P, color=P["blue"], size=12)
    label(ax, 0.3, 380, "extinguished branch (frozen mixing)", P, color=P["muted"], size=12)
    ax.set_xscale("log")
    ax.set_xlabel(CHI)
    ax.set_ylabel(TMAX)
    ax.set_ylim(200, 2200)
    fig.tight_layout()
    return fig


# ------------------------------------------------------------------ flamelets and S-curves


def picks(chi: Array, branch: Array, b: int, n: int) -> list[int]:
    """n states of branch b, evenly spaced in ln chi_st, the extremes included."""
    idx = np.flatnonzero(branch == b)
    if n == 1:
        return [int(idx[0])]
    targets = np.linspace(np.log(chi[idx]).min(), np.log(chi[idx]).max(), n)
    return sorted({int(idx[np.argmin(np.abs(np.log(chi[idx]) - t))]) for t in targets})


def flamelet_species(P: dict[str, Any]) -> Figure:
    """Y_H2O, Y_OH and Y_H2 against Z of flamelets of all three branches of the h2-air preset."""
    gas = ct.Solution("h2o2.yaml")
    chi, branch = STATES.labels["chi_st"], STATES.labels["branch"]
    chosen = (
        picks(chi, branch, BURNING, 6) + picks(chi, branch, UNSTABLE, 6) + picks(chi, branch, EXTINGUISHED, 1)
    )
    colors = branch_colors(P)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.6))
    for ax, name, title, scale in zip(
        axes,
        ("H2O", "OH", "H2"),
        (r"$Y_\mathrm{H_2O}$", r"$10^3\,Y_\mathrm{OH}$", r"$Y_\mathrm{H_2}$"),
        (1.0, 1e3, 1.0),
        strict=True,
    ):
        k = gas.species_index(name)
        for i in chosen:
            b = int(branch[i])
            ax.plot(
                STATES.nodes, scale * STATES.Y[i, :, k], STYLES[b], color=colors[b], lw=1.4 if b == 2 else 1.0
            )
        ax.axvline(Z_ST, color=P["muted"], lw=0.7)
        ax.set_xlabel("$Z$")
        ax.set_ylabel(title)
        ax.set_ylim(0, None)
    handles, labels = branch_handles(P)
    for h in handles:
        h.set_marker("")
        h.set_linewidth(1.4)
    fig.legend(handles, labels, loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    return fig


def max_angle(P: dict[str, Any]) -> Figure:
    """The flamelets near extinction for three values of max_angle, beside the whole S-curve."""
    runs = {}
    for angle in (0.2, 0.1, 0.05):
        chi, T, b, lam, _ = traced(201, angle)
        runs[angle] = (chi, T, b, np.exp(lam))
    fig = plt.figure(figsize=(13, 4.8))
    grid = fig.add_gridspec(1, 4, width_ratios=(1.5, 1, 1, 1), wspace=0.3)
    whole = fig.add_subplot(grid[0])
    chi, T, b, chi_ext = runs[0.1]
    s_curve_line(whole, chi, T, b, branch_colors(P))
    whole.set_xscale("log")
    whole.set_xlabel(CHI)
    whole.set_ylabel(TMAX)
    whole.set_title("the whole S-curve, max_angle = 0.1", fontsize=13)
    lo, hi, Tlo, Thi = 0.97 * chi_ext, 1.004 * chi_ext, 1195.0, 1315.0
    first = None
    for k, angle in enumerate((0.2, 0.1, 0.05)):
        ax = fig.add_subplot(grid[k + 1], sharey=first)
        first = first or ax
        chi, T, b, chi_ext = runs[angle]
        near = np.abs(chi / chi_ext - 1.0) < 0.01
        s_curve_line(ax, chi, T, b, branch_colors(P), ms=4.0)
        ax.axvline(chi_ext, color=P["muted"], lw=0.7)
        ax.set_xlim(lo, hi)
        ax.set_ylim(Tlo, Thi)
        ax.set_xlabel(CHI)
        ax.set_title(f"max_angle = {angle:g}", fontsize=13)
        label(
            ax,
            0.04,
            0.98,
            f"{int(near.sum())} flamelets within 1%\nof the extinction $\\chi_\\mathrm{{st}}$",
            P,
            ha="left",
            va="top",
            size=11,
            transform=ax.transAxes,
        )
        ax.ticklabel_format(axis="x", style="plain", useOffset=False)
        ax.locator_params(axis="x", nbins=3)
        if k:
            ax.tick_params(labelleft=False)
    handles, labels = branch_handles(P)
    fig.legend(handles, labels, loc="lower center", ncol=3)
    fig.subplots_adjust(left=0.06, right=0.99, bottom=0.27, top=0.92)
    fig.get_axes()[1].set_ylabel("$T_\\mathrm{max}$ (K)")
    return fig


# ------------------------------------------------------------------ sources and models


def box(
    ax: Any, x: float, y: float, w: float, h: float, title: str, sub: str, P: dict[str, Any], color: str
) -> None:
    """A rounded box centered at (x, y): the title near its top, the lines of sub below it."""
    ax.add_patch(
        FancyBboxPatch(
            (x - w / 2, y - h / 2),
            w,
            h,
            boxstyle="round,pad=0,rounding_size=0.08",
            fc=P["panel"],
            ec=color,
            lw=1.6,
        )
    )
    top = y + h / 2
    label(ax, x, top - 0.22, title, P, size=13, weight="bold")
    label(ax, x, top - 0.42, sub, P, size=11, color=P["muted"], va="top", linespacing=1.35)


def arrow(ax: Any, a: tuple[float, float], b: tuple[float, float], P: dict[str, Any]) -> None:
    ax.add_patch(
        FancyArrowPatch(
            a, b, arrowstyle="-|>", mutation_scale=13, color=P["muted"], lw=1.3, shrinkA=0, shrinkB=0
        )
    )


def pipeline(P: dict[str, Any]) -> Figure:
    """Inputs -> a source -> its states -> a model -> the table, for Mallard."""
    fig, ax = plt.subplots(figsize=(12.5, 4.6))
    bare(ax)
    ax.set_xlim(-0.05, 12.55)
    ax.set_ylim(-0.1, 4.7)
    mid = 2.2
    box(ax, 1.0, mid, 2.0, 1.7, "inputs", "mechanism,\nstreams,\npressure", P, P["muted"])
    label(ax, 3.9, 4.5, "sources ([source] type)", P, size=12, color=P["muted"])
    sources = (
        ("counterflow zspace", "chemtab's flamelet\nsolver in $Z$"),
        ("counterflow cantera", "Cantera's counterflow\ndiffusion flame"),
        ("precomputed", "flamelets read\nfrom files"),
    )
    for k, (name, sub) in enumerate(sources):
        y = mid + 1.45 * (1 - k)
        box(ax, 3.9, y, 2.7, 1.25, name, sub, P, P["vermillion"])
        arrow(ax, (2.0, mid), (2.55, y), P)
        arrow(ax, (5.25, y), (5.85, mid), P)
    box(
        ax,
        6.85,
        mid,
        2.0,
        1.7,
        "states",
        "$T$ and $Y_k$ on $Z$,\nlabeled by $\\chi_\\mathrm{st}$\nand branch",
        P,
        P["blue"],
    )
    label(ax, 9.05, 4.5, "models ([table] model)", P, size=12, color=P["muted"])
    box(
        ax,
        9.05,
        mid,
        1.8,
        1.7,
        "fpv",
        "presumed PDF,\nremap to $\\Lambda$,\ngrid to tolerance",
        P,
        P["green"],
    )
    arrow(ax, (7.85, mid), (8.15, mid), P)
    box(
        ax,
        11.4,
        mid,
        2.1,
        1.7,
        "table",
        "fields on $Z$, $S_Z$, $\\Lambda$\nin Mallard's\nformat",
        P,
        P["purple"],
    )
    arrow(ax, (9.95, mid), (10.35, mid), P)
    return fig


def source_s_curves(P: dict[str, Any]) -> Figure:
    """The h2-air preset's S-curve from both counterflow sources: peak temperature and C_st."""
    d = load("sources_h2.json")
    sources = (("counterflow_zspace", "counterflow zspace"), ("counterflow_cantera", "counterflow cantera"))
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for k, (key, _) in enumerate(sources):
        c = d[key]
        for ax, y in zip(axes, (c["T_max"], c["C_st"]), strict=True):
            pair_line(ax, k, np.array(c["chi_st"]), np.array(y), np.array(c["branch"]), P)
    for ax, ylabel in zip(axes, (TMAX, r"progress variable $C$ at $Z_\mathrm{st}$"), strict=True):
        ax.set_xscale("log")
        ax.set_xlabel(CHI)
        ax.set_ylabel(ylabel)
    two_legends(fig, [n for _, n in sources], P, 0.16)
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    return fig


def peclet(P: dict[str, Any]) -> Figure:
    """The inlet leak against the domain's Peclet number, and the domain along the counterflow cantera
    source's S-curve."""
    d = load("sources_h2.json")
    s, c = d["leak_sweep"], d["counterflow_cantera"]
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.6))
    ax = axes[0]
    ax.plot(s["peclet"], s["leak"], "o-", color=P["green"], ms=4.5, lw=1.0)
    ax.axhline(1e-3, color=P["vermillion"], lw=1.0, ls="--")
    ax.axvline(100, color=P["muted"], lw=0.8)
    label(ax, 195, 1.6e-3, "limit, $10^{-3}$", P, ha="right", va="bottom", size=11, color=P["vermillion"])
    label(ax, 108, 1e-6, "least\n$Pe = 100$", P, ha="left", va="center", size=11, color=P["muted"])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Péclet number $Pe = \dot m L / (\rho D)$")
    ax.set_ylabel("$Z$ missing 0 or 1 at the inlets")
    ax.set_title("first flame on a domain of fixed $Pe$", fontsize=13)
    chi, branch = np.array(c["chi_st"]), np.array(c["branch"])
    s_curve_line(axes[1], chi, 1e3 * np.array(c["width"]), branch, branch_colors(P), ms=3.2)
    s_curve_line(axes[2], chi, np.array(c["peclet"]), branch, branch_colors(P), ms=3.2)
    axes[2].axhline(100, color=P["muted"], lw=0.8)
    axes[1].set_ylabel("domain width $L$ (mm)")
    axes[2].set_ylabel("$Pe$")
    axes[1].set_title("along the S-curve", fontsize=13)
    axes[2].set_title("along the S-curve", fontsize=13)
    axes[2].set_yscale("log")
    for a in axes[1:]:
        a.set_xscale("log")
        a.set_xlabel(CHI)
    axes[1].set_ylim(0, None)
    handles, labels = branch_handles(P)
    fig.legend(handles, labels, loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    return fig


def differential_diffusion(P: dict[str, Any]) -> Figure:
    """The counterflow cantera source at unity Lewis number and mixture-averaged: S-curves, and the
    temperature of the burning flame of each nearest 100 1/s."""
    d = load("sources_h2.json")
    cases = (
        ("counterflow_cantera", "unity Lewis number"),
        ("counterflow_cantera_mixture_averaged", "mixture-averaged"),
    )
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    shown = []
    for k, (key, name) in enumerate(cases):
        c = d[key]
        chi, branch = np.array(c["chi_st"]), np.array(c["branch"])
        pair_line(axes[0], k, chi, np.array(c["T_max"]), branch, P)
        burning = np.flatnonzero(branch == BURNING)
        i = burning[np.argmin(np.abs(np.log(chi[burning] / 100.0)))]
        axes[1].plot(
            c["Z"],
            c["T"][i],
            ("-", "--")[k],
            color=P[PAIR[k]],
            lw=1.8,
            label=f"{name}, $\\chi_\\mathrm{{st}} = {chi[i]:.0f}\\,\\mathrm{{1/s}}$",
        )
        shown.append(f"{chi[i]:.0f}")
    axes[1].axvline(d["Z_st"], color=P["muted"], lw=0.7)
    axes[0].set_xscale("log")
    axes[0].set_xlabel(CHI)
    axes[0].set_ylabel(TMAX)
    axes[1].set_xlabel("$Z$")
    axes[1].set_ylabel("temperature (K)")
    axes[1].set_title(f"burning flames at {' and '.join(dict.fromkeys(shown))} 1/s", fontsize=13)
    axes[0].set_title("S-curves", fontsize=13)
    axes[1].legend(loc="upper right", fontsize=12)
    two_legends(fig, [n for _, n in cases], P, 0.16)
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    return fig


def precomputed_branches(P: dict[str, Any]) -> Figure:
    """The h2-air preset's flamelets written to HDF5 without branches and read by the precomputed
    source: the branches it infers, the flamelet it holds out, and where it disagrees with the
    counterflow zspace source's own branches."""
    read, held = read_back()
    truth = STATES
    T_true, chi_true, b_true = truth.T.max(axis=1), truth.labels["chi_st"], truth.labels["branch"]

    def solver_branch(chi: float, T: float) -> int:
        return int(b_true[np.argmin(np.abs(np.log(chi_true / chi)) + np.abs(T_true - T))])

    chi, T, b = read.labels["chi_st"], read.T.max(axis=1), read.labels["branch"]
    wrong = np.array([solver_branch(x, t) != bb for x, t, bb in zip(chi, T, b, strict=True)])
    T_in = max(FUEL.T, AIR.T)
    lit = T_in + 0.25 * (max(T.max(), held.T.max()) - T_in)
    reacting = b != EXTINGUISHED
    T_ext = T[reacting][np.argmax(chi[reacting])]
    colors = branch_colors(P)
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5))
    for ax in axes:
        for bb in BRANCHES:
            m = b == bb
            ax.plot(chi[m], T[m], MARKERS[bb], color=colors[bb], ms=4.5, mew=0, ls="none")
        ax.plot(chi[wrong], T[wrong], "o", ms=11, mfc="none", mec=P["fg"], mew=1.0, ls="none")
        ax.plot(
            held.labels["chi_st"], held.T.max(axis=1), "D", ms=10, mfc="none", mec=P["fg"], mew=1.3, ls="none"
        )
        ax.axhline(T_ext, color=P["blue"], lw=0.8, ls="--")
        ax.set_xlabel(CHI)
    ax = axes[0]
    ax.axhline(lit, color=P["muted"], lw=0.8, ls="--")
    ax.set_xscale("log")
    ax.set_ylabel(TMAX)
    label(
        ax,
        2e-2,
        lit + 25,
        "a quarter of the way from the streams to the hottest flamelet",
        P,
        ha="left",
        va="bottom",
        size=11,
        color=P["muted"],
    )
    label(
        ax,
        2e-2,
        T_ext - 25,
        "$T_\\mathrm{max}$ of the flamelet of the largest $\\chi_\\mathrm{st}$",
        P,
        ha="left",
        va="top",
        size=11,
        color=P["blue"],
    )
    ax = axes[1]
    x_ext = chi[reacting].max()
    ax.set_xlim(0.955 * x_ext, 1.003 * x_ext)
    ax.set_ylim(1150, 1340)
    ax.set_title("near the turning point", fontsize=13)
    ax.ticklabel_format(axis="x", style="plain", useOffset=False)
    handles = [
        Line2D([], [], color=colors[bb], marker=MARKERS[bb], ms=5.5, mew=0, ls="none") for bb in BRANCHES
    ]
    labels = [f"inferred {NAMES[bb]}" for bb in BRANCHES]
    handles += [
        Line2D([], [], marker="o", ms=11, mfc="none", mec=P["fg"], mew=1.0, ls="none"),
        Line2D([], [], marker="D", ms=10, mfc="none", mec=P["fg"], mew=1.3, ls="none"),
    ]
    labels += ["not the solver's branch", "held out for the off-table check"]
    fig.legend(handles, labels, loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.14, 1, 1))
    return fig


@cache
def read_back() -> tuple[Any, Any]:
    """The h2-air preset's flamelets written to HDF5 without branches, read by the precomputed source:
    its states and the flamelet it holds out."""
    gas = ct.Solution("h2o2.yaml")
    truth = STATES
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "flamelets.h5"
        with h5py.File(path, "w") as f:
            for i in range(len(truth)):
                g = f.create_group(f"{i:04d}")
                g["Z"], g["T"] = truth.nodes, truth.T[i]
                for k, name in enumerate(gas.species_names):
                    g[f"Y_{name}"] = truth.Y[i, :, k]
                g.attrs["chi_st"] = truth.labels["chi_st"][i]
        source = PrecomputedSource(FUEL, AIR, 101325.0, "hdf5", str(path))
        read = source.solve(gas, "h2o2.yaml", "")
        held = source.off_table(gas, read)
    return read, held


def mechanisms(P: dict[str, Any]) -> Figure:
    """The ch4-air preset's S-curve with FFCM-2 and with GRI-Mech 3.0."""
    d = load("mechanisms_ch4.json")
    cases = (("ffcm2.yaml", "FFCM-2"), ("gri30.yaml", "GRI-Mech 3.0"))
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for k, (key, _) in enumerate(cases):
        c = d[key]
        chi, branch = np.array(c["chi_st"]), np.array(c["branch"])
        for ax in axes:
            pair_line(ax, k, chi, np.array(c["T_max"]), branch, P)
    ext = [max(np.array(d[k]["chi_st"])[np.array(d[k]["branch"]) <= UNSTABLE]) for k, _ in cases]
    axes[1].set_xlim(0.55 * min(ext), 1.12 * max(ext))
    axes[1].set_ylim(1650, 2000)
    axes[1].set_title("near extinction", fontsize=13)
    axes[0].set_xscale("log")
    for ax in axes:
        ax.set_xlabel(CHI)
        ax.set_ylabel(TMAX)
    two_legends(fig, [f"{n}, {d[k]['species']} species" for k, n in cases], P, 0.16)
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    return fig


# ------------------------------------------------------------------ FPV tables


def grid_kinds(P: dict[str, Any]) -> Figure:
    """The nodes of each fixed grid kind, 17 nodes."""
    kinds = (
        (Grid("uniform", 17), "uniform"),
        (Grid("power", 17, {"exponent": 3.0}), "power, exponent 3"),
        (Grid("piecewise", 17, {"break": 0.2, "fraction": 0.5}), "piecewise, break 0.2, fraction 0.5"),
        (Grid("log", 17, {"smallest": 1e-3}), "log, smallest $10^{-3}$"),
    )
    fig, ax = plt.subplots(figsize=(9, 3.0))
    for k, (g, name) in enumerate(kinds):
        y = -k
        ax.plot([0, 1], [y, y], color=P["mesh"], lw=1.0)
        ax.plot(g.nodes(), np.full(g.n, y), "|", ms=14, mew=1.6, color=P["green"])
        label(ax, -0.03, y, name, P, ha="right", size=12)
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(-3.5, 0.5)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("position on the axis")
    fig.tight_layout()
    return fig


def grid_placement(P: dict[str, Any]) -> Figure:
    """The h2-air preset's nodes at every iteration of the error-controlled placement."""
    names = {"Z": "$Z$", "SZ": "$S_Z$", "LAMBDA": r"$\Lambda$"}
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8), sharey=True)
    n = len(GRIDS)
    for ax, a in zip(axes, fpv.AXES, strict=True):
        for k, axes_k in enumerate(GRIDS):
            x = axes_k[a]
            ax.plot(x, np.full(len(x), k + 1), "|", ms=11, mew=0.9, color=P["green"])
            label(ax, 1.03, k + 1, f"{len(x)}", P, ha="left", size=11, color=P["muted"])
        if a == "Z":
            ax.axvline(Z_ST, color=P["vermillion"], lw=0.9, zorder=0)
            label(ax, Z_ST, 0.25, "$Z_\\mathrm{st}$", P, color=P["vermillion"], size=12)
        ax.set_xlim(-0.01, 1.0)
        ax.set_xlabel(names[a])
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[0].set_ylim(n + 0.6, -0.1)
    axes[0].set_yticks(range(1, n + 1))
    axes[0].set_ylabel("iteration")
    fig.tight_layout(w_pad=3.0)
    return fig


def table_maps(P: dict[str, Any]) -> Figure:
    """T0 and OMEGA_C of the h2-air table over Z and C, as the table looks them up, at two S_Z."""
    SZ_nodes = TABLE.axes["SZ"].nodes
    Zf = np.linspace(0.0, 1.0, 401)
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.4), sharex=True)
    for row, target in enumerate((0.0, 0.05)):
        s = float(SZ_nodes[np.argmin(np.abs(SZ_nodes - target))])
        C_min = np.interp(Zf, TABLE.axes["Z"].nodes, _column("C_MIN", s))
        C_max = np.interp(Zf, TABLE.axes["Z"].nodes, _column("C_MAX", s))
        Cf = np.linspace(0.0, 1.02 * float(TABLE.fields["C_MAX"].values.max()), 301)
        ZZ, CC = np.meshgrid(Zf, Cf)
        inside = (CC >= C_min[None, :]) & (CC <= C_max[None, :])
        for col, (name, title, unit) in enumerate(
            (("T0", "$T_0$", "K"), ("OMEGA_C", r"$\dot\omega_C$", "kg/(m³ s)"))
        ):
            ax = axes[row, col]
            v = TABLE.lookup(name, ZZ, np.full_like(ZZ, s), CC)
            m = ax.pcolormesh(
                Zf, Cf, np.ma.masked_where(~inside, v), cmap=P["cmap"], shading="nearest", rasterized=True
            )
            ax.plot(Zf, C_max, color=P["fg"], lw=0.8)
            ax.axvline(Z_ST, color=P["muted"], lw=0.6, ls=":")
            cb = fig.colorbar(m, ax=ax, pad=0.02)
            cb.set_label(f"{title} ({unit})")
            cb.outline.set_visible(False)
            ax.set_title(f"{title}, $S_Z = {s:.3g}$", fontsize=13)
            if row == 1:
                ax.set_xlabel(r"$\tilde Z$")
            if col == 0:
                ax.set_ylabel(r"$\tilde C$")
    fig.tight_layout()
    return fig


def _column(name: str, s: float) -> Array:
    j = int(np.argmin(np.abs(TABLE.axes["SZ"].nodes - s)))
    return np.asarray(TABLE.fields[name].values[:, j])


FIGURES = {
    "first-s-curve": first_s_curve,
    "flamelet-species": flamelet_species,
    "max-angle": max_angle,
    "pipeline": pipeline,
    "source-s-curves": source_s_curves,
    "peclet": peclet,
    "differential-diffusion": differential_diffusion,
    "precomputed-branches": precomputed_branches,
    "mechanisms": mechanisms,
    "grid-kinds": grid_kinds,
    "grid-placement": grid_placement,
    "table-maps": table_maps,
}


if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        save(name, FIGURES[name])
