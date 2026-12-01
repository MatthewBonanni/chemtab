"""Figures of the Z-space solver's pages, from the data of tools/docs/validate_counterflow_zspace.py.

uv run python tools/docs/counterflow_zspace_figures.py
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from figstyle import save
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from scipy.special import erfcinv

DATA = Path(__file__).resolve().parent / "data"
CASES = ["h2", "ch4"]
TITLES = {"h2": "H$_2$/N$_2$ (1:1) and air, h2o2.yaml", "ch4": "CH$_4$ and air, FFCM-2"}


def load(kind: str, name: str) -> dict[str, Any]:
    data: dict[str, Any] = json.loads((DATA / f"{kind}_{name}.json").read_text())
    return data


def column(points: list[dict[str, Any]], key: str) -> np.ndarray:
    return np.array([p[key] for p in points])


STYLES = {0: "-", 1: "--", 2: ":"}
BRANCH_NAMES = {0: "burning", 1: "unstable", 2: "extinguished"}
MARKERS = {0: "o", 1: "s", 2: "v"}


def branch_colors(P: dict[str, Any]) -> dict[int, str]:
    return {0: P["flame"], 1: P["blue"], 2: P["muted"]}


def solutions(ax: Any, points: list[dict[str, Any]], key: str, P: dict[str, Any]) -> None:
    """Every solved flamelet as a marker, joined by a thin line per branch (unstable joined at extinction)."""
    chi, y, b = column(points, "chi_st"), column(points, key), column(points, "branch")
    for k, color in branch_colors(P).items():
        idx = np.flatnonzero(b == k)
        if not idx.size:
            continue
        line = np.concatenate([[idx[0] - 1], idx]) if k == 1 else idx
        ax.plot(chi[line], y[line], STYLES[k], color=color, lw=0.8)
        ax.plot(chi[idx], y[idx], MARKERS[k], color=color, ms=3.0, mew=0, ls="none")


def cantera(ax: Any, points: list[dict[str, Any]], key: str, P: dict[str, Any]) -> None:
    ax.plot(
        column(points, "chi_st"),
        column(points, key),
        "o",
        ms=6.5,
        mfc="none",
        mec=P["fg"],
        mew=1.0,
        ls="none",
        zorder=5,
    )


def s_curve_legend(fig: Figure, P: dict[str, Any], bottom: float) -> None:
    handles = [
        Line2D([], [], color=c, ls=STYLES[k], lw=0.8, marker=MARKERS[k], ms=4.5, mew=0)
        for k, c in branch_colors(P).items()
    ]
    labels = [f"chemtab flamelets, {BRANCH_NAMES[k]} branch" for k in BRANCH_NAMES]
    handles.append(Line2D([], [], ls="none", marker="o", ms=6.5, mfc="none", mec=P["fg"], mew=1.0))
    labels.append("Cantera (validation)")
    order = [0, 2, 1, 3]
    fig.legend([handles[i] for i in order], [labels[i] for i in order], loc="lower center", ncol=2)
    fig.tight_layout(rect=(0, bottom, 1, 1))


def s_curves(P: dict[str, Any]) -> Figure:
    fig, axes = plt.subplots(2, 2, figsize=(10, 9.5))
    for row, name in zip(axes, CASES, strict=True):
        z, cf = load("counterflow_zspace", name), load("counterflow_cantera", name)
        for ax, key, ylabel in (
            (row[0], "T_max", r"peak temperature $T_\mathrm{max}$ (K)"),
            (row[1], "C_st", r"progress variable $C$ at $Z_\mathrm{st}$"),
        ):
            solutions(ax, z["points"], key, P)
            cantera(ax, cf["points"], key, P)
            ax.set_xscale("log")
            ax.set_xlabel(r"$\chi_\mathrm{st}$ (s$^{-1}$)")
            ax.set_ylabel(ylabel)
            ax.set_title(TITLES[name])
    s_curve_legend(fig, P, 0.09)
    return fig


def extinction(P: dict[str, Any]) -> Figure:
    """The turning point on a linear axis: chemtab with the erfc chi(Z) and with the counterflow's."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    for ax, name in zip(axes, CASES, strict=True):
        z, cf = load("counterflow_zspace", name), load("counterflow_cantera", name)
        chi_ext = cf["extinction"]["chi_st"]
        lo = 0.6 * chi_ext
        for pts, color, ls in (
            (z["points"], P["blue"], "-"),
            (z["counterflow_chi_shape"]["points"], P["flame"], "--"),
        ):
            chi, T, b = column(pts, "chi_st"), column(pts, "T_max"), column(pts, "branch")
            m = (chi > lo) & (b <= 1)
            ax.plot(chi[m], T[m], ls, color=color, lw=1.0, marker="o", ms=3.0, mew=0)
        chi, T = column(cf["points"], "chi_st"), column(cf["points"], "T_max")
        m = chi > lo
        ax.plot(chi[m], T[m], "o", ms=6.5, mfc="none", mec=P["fg"], mew=1.0, ls="none", zorder=5)
        ax.set_xlabel(r"$\chi_\mathrm{st}$ (s$^{-1}$)")
        ax.set_ylabel(r"$T_\mathrm{max}$ (K)")
        ax.set_title(TITLES[name])
    handles = [
        Line2D([], [], color=P["blue"], ls="-", lw=1.0, marker="o", ms=4.5, mew=0),
        Line2D([], [], color=P["flame"], ls="--", lw=1.0, marker="o", ms=4.5, mew=0),
        Line2D([], [], ls="none", marker="o", ms=6.5, mfc="none", mec=P["fg"], mew=1.0),
    ]
    labels = [
        r"chemtab flamelets (erfc $\chi(Z)$, the default)",
        r"diagnostic: chemtab solved with Cantera's own $\chi(Z)$",
        "Cantera (validation)",
    ]
    fig.legend(handles, labels, loc="lower center", ncol=2)
    fig.tight_layout(rect=(0, 0.15, 1, 1))
    return fig


def profiles(P: dict[str, Any]) -> Figure:
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, name in zip(axes, CASES, strict=True):
        z = load("counterflow_zspace", name)
        Z = np.asarray(z["Z"])
        colors = {0: P["flame"], 1: P["blue"], 2: P["muted"]}
        for p in z["profiles"]:
            b = p["branch"]
            ax.plot(Z, p["T"], STYLES[b], color=colors[b], lw=0.9 if b < 2 else 1.4)
        ax.plot([], [], "-", color=P["flame"], label="burning branch")
        ax.plot([], [], "--", color=P["blue"], label="unstable branch")
        ax.plot([], [], ":", color=P["muted"], lw=1.4, label="extinguished branch")
        ax.axvline(z["Z_st"], color=P["muted"], lw=0.7)
        ax.set_xlabel("$Z$")
        ax.set_ylabel("temperature (K)")
        ax.set_title(TITLES[name])
        ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


def chi_profiles(P: dict[str, Any]) -> Figure:
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, name in zip(axes, CASES, strict=True):
        cf = load("counterflow_cantera", name)
        Z = np.asarray(cf["Z"])

        def f(z: np.ndarray) -> np.ndarray:
            return np.asarray(np.exp(-2.0 * erfcinv(2.0 * z) ** 2))

        ext = cf["extinction"]["index"]
        for p in cf["profiles"]:
            if p["index"] != ext:
                ls = "-" if p["index"] < ext else ":"
                ax.plot(Z, p["chi_shape"], ls, color=P["muted"], lw=0.7)
        ax.plot([], [], "-", color=P["muted"], lw=0.7, label="counterflow, burning branch")
        ax.plot([], [], ":", color=P["muted"], lw=0.7, label="counterflow, unstable branch")
        at = next(p for p in cf["profiles"] if p["index"] == ext)
        ax.plot(Z, at["chi_shape"], color=P["flame"], lw=1.6, label="counterflow at extinction")
        ax.plot(Z, f(Z) / f(np.array(cf["Z_st"])), color=P["blue"], lw=1.8, label="erfc profile")
        ax.axvline(cf["Z_st"], color=P["muted"], lw=0.7)
        ax.set_xlabel("$Z$")
        ax.set_ylabel(r"$\chi(Z)/\chi_\mathrm{st}$")
        ax.set_ylim(0, None)
        ax.set_title(TITLES[name])
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=2)
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    return fig


if __name__ == "__main__":
    save("s-curves", s_curves)
    save("extinction-zoom", extinction)
    save("flamelet-profiles", profiles)
    save("chi-profiles", chi_profiles)
