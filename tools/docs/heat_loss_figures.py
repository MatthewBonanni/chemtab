"""Figures of heat loss, the fpv-h model, and of a manifold's single-valuedness in (Z, C).

    uv run --extra dev python tools/docs/heat_loss_figures.py [name ...]

Each case is a preset with the fpv-h model at the default heat-loss levels, 0 to 0.4. ch4-air
(FFCM-2, 101 nodes) gives the S-curves, profiles and enthalpy figures from its source's states alone,
since its table does not reach the tolerance on this checkout; h2-air (201 nodes) is built by
chemtab.api.build for the table figure and for single-valued, the example of the theory's (Z, C)
section. The flamelets at a fixed
chi_st are solved at each level from that level's nearest burning flamelet, and the states labeled
by C are those fpv.labeled_by_C keeps, as the build does.
"""

from __future__ import annotations

import sys
from functools import cache
from typing import Any

import cantera as ct
import matplotlib.pyplot as plt
import numpy as np
from figstyle import BRANCH_NAMES, BRANCH_STYLES, BURNING, UNSTABLE, branch_colors, save
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from numpy.typing import NDArray

from chemtab import api, fpv
from chemtab.config import PRESETS, parse
from chemtab.solvers.counterflow_zspace import solve_fixed

Array = NDArray[np.float64]
CHI = r"$\chi_\mathrm{st}$ (1/s)"
NODES = {"ch4": 101, "h2": 201}
TABLES = {"ch4": False, "h2": True}
CHI_FIXED = 0.05
Z_SHOWN = 0.5
MARKERS = ("o", "s", "D", "^", "v")
STYLES = ("-", "--", "-.", ":", (0, (5, 1, 1, 1, 1, 1)))


def config(case: str) -> str:
    """The case's preset with the fpv-h model at the default heat-loss levels, on NODES nodes."""
    text = PRESETS[f"{case}-air"].replace('model = "fpv"', 'model = "fpv-h"')
    source = 'type = "counterflow_zspace"'
    return text.replace(source, f"{source}\nnodes = {NODES[case]}", 1)


@cache
def built(case: str = "ch4") -> dict[str, Any]:
    """The fpv-h table where TABLES says so, else the source's states alone; and per level its
    states, their C and C at Z_st, which are labeled by C, and the level's problem."""
    cfg = parse(config(case))
    gas = ct.Solution(str(api.mechanism_file(cfg.mechanism)))
    source = cfg.source
    weights = cfg.progress_variable
    result = api.build(cfg) if TABLES[case] else None
    states = (
        result.states if result else source.solve(gas, cfg.mechanism, api.provenance(cfg).mechanism_sha256)
    )
    Z_st = states.streams.Z_st if states.streams is not None else 0.5
    levels = []
    for f, group in states.split("heat_loss"):
        C = group.progress(gas, weights)
        kept = np.arange(len(group)) if f == 0.0 else fpv.labeled_by_C(group, C)
        labeled = np.zeros(len(group), dtype=bool)
        labeled[kept] = True
        C_st = np.array([np.interp(Z_st, group.nodes, c) for c in C])
        levels.append(
            dict(f=f, states=group, C=C, C_st=C_st, labeled=labeled, problem=source.problem(gas, f))
        )
    return dict(result=result, levels=levels, gas=gas, source=source, Z_st=Z_st, weights=weights)


def level_colors(P: dict[str, Any], n: int) -> list[Any]:
    cmap = plt.get_cmap(P["cmap"])
    return [cmap(k / (n - 1)) for k in range(n)]


def level_handles(levels: list[dict[str, Any]], colors: list[Any]) -> tuple[list[Line2D], list[str]]:
    handles = [
        Line2D([], [], color=c, ls=STYLES[k], marker=MARKERS[k], ms=5, lw=1.4) for k, c in enumerate(colors)
    ]
    return handles, [f"heat loss {lv['f']:g}" for lv in levels]


def s_curves(P: dict[str, Any]) -> Figure:
    """Peak temperature and C at Z_st against chi_st at every level: every state, filled where C
    labels it."""
    d = built()
    colors = level_colors(P, len(d["levels"]))
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for k, lv in enumerate(d["levels"]):
        s = lv["states"]
        chi, branch = s.labels["chi_st"], s.labels["branch"]
        burning = np.flatnonzero(branch == BURNING)
        for ax, y in zip(axes, (s.T.max(axis=1), lv["C_st"]), strict=True):
            for b in sorted(set(branch.tolist())):
                idx = np.flatnonzero(branch == b)
                idx = idx[np.argsort(-chi[idx] if b == UNSTABLE else chi[idx], kind="stable")]
                line = np.concatenate([[burning[np.argmax(chi[burning])]], idx]) if b == UNSTABLE else idx
                ax.plot(chi[line], y[line], BRANCH_STYLES[b], color=colors[k], lw=0.9)
                on = idx[lv["labeled"][idx]]
                off = idx[~lv["labeled"][idx]]
                ax.plot(chi[on], y[on], MARKERS[k], color=colors[k], ms=3.2, mew=0, ls="none")
                ax.plot(chi[off], y[off], MARKERS[k], mfc="none", mec=colors[k], ms=3.6, mew=0.7, ls="none")
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlabel(CHI)
    axes[0].set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
    axes[1].set_ylabel(r"progress variable $C$ at $Z_\mathrm{st}$")
    handles, labels = level_handles(d["levels"], colors)
    fig.legend(handles, labels, loc="lower center", ncol=5, bbox_to_anchor=(0.5, 0.075))
    more = [Line2D([], [], color=P["fg"], ls=BRANCH_STYLES[b], lw=0.9) for b in (BURNING, UNSTABLE, 2)]
    more += [
        Line2D([], [], color=P["fg"], marker="o", ms=5, mew=0, ls="none"),
        Line2D([], [], color=P["fg"], marker="o", ms=5, mfc="none", mew=0.8, ls="none"),
    ]
    names = [f"{BRANCH_NAMES[b]} branch" for b in (BURNING, UNSTABLE, 2)]
    names += ["labeled by $C$", "not labeled by $C$"]
    fig.legend(more, names, loc="lower center", ncol=5, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.15, 1, 1))
    return fig


@cache
def at_fixed_chi() -> list[dict[str, Any]]:
    """The burning flamelet at CHI_FIXED at every level, solved from the level's nearest one."""
    d = built()
    out = []
    lam = float(np.log(CHI_FIXED))
    for lv in d["levels"]:
        s, problem = lv["states"], lv["problem"]
        burning = np.flatnonzero(s.labels["branch"] == BURNING)
        a = burning[np.argmin(np.abs(np.log(s.labels["chi_st"][burning]) - lam))]
        Y, _ = solve_fixed(problem.op, s.Y[a, 1:-1], lam, d["source"].continuation())
        full = np.maximum(problem.op.full(Y), 0.0)
        w = np.array([d["weights"].get(n, 0.0) for n in d["gas"].species_names])
        out.append(
            dict(
                f=lv["f"],
                T=problem.temperature(Y),
                C=full @ w,
            )
        )
    return out


def profiles(P: dict[str, Any]) -> Figure:
    """Temperature and C against Z of the burning flamelet at CHI_FIXED at every level."""
    d = built()
    flames = at_fixed_chi()
    Z = d["levels"][0]["states"].nodes
    colors = level_colors(P, len(flames))
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.9))
    for k, fl in enumerate(flames):
        style = dict(color=colors[k], ls=STYLES[k], lw=1.6, marker=MARKERS[k], ms=3.5, markevery=0.06)
        axes[0].plot(Z, fl["T"], **style)
        axes[1].plot(Z, fl["C"], **style)
    for ax in axes:
        ax.axvline(d["Z_st"], color=P["muted"], lw=0.6)
        ax.set_xlabel("$Z$")
        ax.set_xlim(0.0, Z_SHOWN)
    axes[0].set_ylabel("temperature (K)")
    axes[1].set_ylabel("progress variable $C$")
    fig.suptitle(rf"burning flamelets at $\chi_\mathrm{{st}} = {CHI_FIXED:g}\,\mathrm{{1/s}}$", fontsize=14)
    handles, labels = level_handles(d["levels"], colors)
    fig.legend(handles, labels, loc="lower center", ncol=5)
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    return fig


def defect(P: dict[str, Any]) -> Figure:
    """Each level's enthalpy h(Z), and the temperature of the equilibrium that holds it."""
    d = built()
    colors = level_colors(P, len(d["levels"]))
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.9))
    floor = d["gas"].min_temp
    for k, lv in enumerate(d["levels"]):
        problem = lv["problem"]
        Z = problem.Z
        style = dict(color=colors[k], ls=STYLES[k], lw=1.6, marker=MARKERS[k], ms=3.5, markevery=0.06)
        h_ad = (1 - Z) * problem.h[0] + Z * problem.h[-1]
        axes[0].plot(Z, (problem.h - h_ad) / 1e3, **style)
        axes[1].plot(Z, problem.temperature(problem.equilibrium()), **style)
    axes[1].axhline(floor, color=P["muted"], lw=1.0, ls="--")
    axes[1].text(
        0.5,
        floor,
        f"gas.min_temp, {floor:g} K",
        transform=axes[1].get_yaxis_transform(),
        ha="center",
        va="bottom",
        fontsize=11,
        color=P["muted"],
    )
    for ax in axes:
        ax.axvline(d["Z_st"], color=P["muted"], lw=0.6)
        ax.set_xlabel("$Z$")
        ax.set_xlim(0.0, Z_SHOWN)
    axes[0].set_ylabel(r"$h - h_\mathrm{ad} = -f\,h_s$ (kJ/kg)")
    axes[0].set_title("enthalpy defect of each level", fontsize=13)
    axes[1].set_ylabel("temperature (K)")
    axes[1].set_title("equilibrium at that enthalpy", fontsize=13)
    handles, labels = level_handles(d["levels"], colors)
    fig.legend(handles, [f"$f = {lv['f']:g}$" for lv in d["levels"]], loc="lower center", ncol=5)
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    return fig


def table_slices(P: dict[str, Any]) -> Figure:
    """T0 against Z at LAMBDA = 1 and T0 and the source of C against LAMBDA at the Z node nearest
    Z_st, at S_Z = 0, on every H_NORM node."""
    d = built("h2")
    t = d["result"].table
    H = t.axes["H_NORM"].nodes
    Zn, lam = t.axes["Z"].nodes, t.axes["LAMBDA"].nodes
    i = int(np.argmin(np.abs(Zn - t.stoichiometric_mixture_fraction)))
    levels = [lv["f"] for lv in d["levels"]][::-1]
    colors = level_colors(P, len(H))[::-1]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.9))
    handles = []
    for k, h in enumerate(H):
        kk = len(H) - 1 - k
        style = dict(color=colors[k], ls=STYLES[kk], lw=1.5, marker=MARKERS[kk], ms=3.5)
        axes[0].plot(Zn, t.fields["T0"].values[:, 0, k, -1], markevery=10, **style)
        axes[1].plot(lam, t.fields["T0"].values[i, 0, k], markevery=10, **style)
        axes[2].plot(lam, t.fields["OMEGA_C"].values[i, 0, k], markevery=10, **style)
        handles.append(
            (kk, Line2D([], [], **style), rf"$H_\mathrm{{norm}} = {h:.3g}$, heat loss {levels[k]:g}")
        )
    handles.sort(key=lambda x: x[0])
    axes[0].set_xlabel(r"$\tilde Z$")
    axes[0].set_ylabel(r"$T_0$ (K)")
    axes[0].set_title(r"$\Lambda = 1$, $S_Z = 0$", fontsize=13)
    for ax in axes[1:]:
        ax.set_xlabel(r"$\Lambda$")
        ax.set_title(rf"$\tilde Z = {Zn[i]:.3g}$, $S_Z = 0$", fontsize=13)
    axes[1].set_ylabel(r"$T_0$ (K)")
    axes[2].set_ylabel(r"$\dot\omega_C$ (kg/(m³ s))")
    fig.suptitle("the h2-air preset's fpv-h table", fontsize=14)
    fig.legend([h for _, h, _ in handles], [n for _, _, n in handles], loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.15, 1, 1))
    return fig


def multivalued(P: dict[str, Any]) -> Figure:
    """At the deepest level and the rich-side node where the first flamelet left out raises C the most:
    C there against C at Z_st, and the temperature there against C there."""
    d = built("h2")
    lv = d["levels"][-1]
    s, C, C_st, labeled = lv["states"], lv["C"], lv["C_st"], lv["labeled"]
    order = np.argsort(C_st, kind="stable")[::-1]
    on = order[labeled[order]]
    last = on[-1]
    first_off = order[list(order).index(last) + 1]
    rich = np.flatnonzero(s.nodes > d["Z_st"])
    rich = rich[rich < len(s.nodes) - 1]
    j = rich[int(np.argmax(C[first_off, rich] - C[last, rich]))]
    colors = branch_colors(P)
    branch = s.labels["branch"]
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5))
    xs = (C_st, C[:, j])
    ys = (C[:, j], s.T[:, j])
    for ax, x, y in zip(axes, xs, ys, strict=True):
        for b, marker in ((BURNING, "o"), (UNSTABLE, "s")):
            for keep, filled in ((True, True), (False, False)):
                sel = (branch == b) & (labeled == keep)
                ax.plot(
                    x[sel],
                    y[sel],
                    marker,
                    ls="none",
                    ms=4,
                    color=colors[b],
                    mfc=colors[b] if filled else "none",
                    mec=colors[b],
                    mew=0 if filled else 0.8,
                )
        ax.plot(x[order], y[order], color=P["muted"], lw=0.6, zorder=0)
        ax.plot(x[last], y[last], "o", ms=11, mfc="none", mec=P["fg"], mew=1.0)
    axes[0].set_xlabel(r"$C$ at $Z_\mathrm{st}$, the label")
    axes[0].set_ylabel(rf"$C$ at $Z = {s.nodes[j]:.3g}$")
    axes[1].set_xlabel(rf"$C$ at $Z = {s.nodes[j]:.3g}$")
    axes[1].set_ylabel(rf"temperature at $Z = {s.nodes[j]:.3g}$ (K)")
    fig.suptitle(
        f"h2-air preset, heat loss {lv['f']:g}: every flamelet of the level, in the order of its label",
        fontsize=14,
    )
    handles = [
        Line2D([], [], color=colors[BURNING], marker="o", ms=5, mew=0, ls="none"),
        Line2D([], [], color=colors[UNSTABLE], marker="s", ms=5, mew=0, ls="none"),
        Line2D([], [], color=colors[UNSTABLE], marker="s", ms=5, mfc="none", mew=0.8, ls="none"),
        Line2D([], [], marker="o", ms=10, mfc="none", mec=P["fg"], mew=1.0, ls="none"),
    ]
    names = [
        "burning, labeled by $C$",
        "unstable, labeled by $C$",
        "unstable, not labeled by $C$",
        "the last flamelet labeled by $C$",
    ]
    fig.legend(handles, names, loc="lower center", ncol=4)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    return fig


FIGURES = {
    "heat-loss-s-curves": s_curves,
    "heat-loss-profiles": profiles,
    "heat-loss-enthalpy": defect,
    "heat-loss-table": table_slices,
    "single-valued": multivalued,
}


if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        save(name, FIGURES[name])
