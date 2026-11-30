"""Figures of the Z-space solver's pages, from the data of tools/docs/validate_zspace.py.

uv run python tools/docs/zspace_figures.py
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from figstyle import save
from matplotlib.figure import Figure
from scipy.special import erfcinv

DATA = Path(__file__).resolve().parent / "data"
CASES = ["h2", "ch4"]
TITLES = {"h2": "H$_2$/N$_2$ (1:1) and air, h2o2.yaml", "ch4": "CH$_4$ and air, FFCM-2"}


def load(kind: str, name: str) -> dict[str, Any]:
    data: dict[str, Any] = json.loads((DATA / f"{kind}_{name}.json").read_text())
    return data


def column(points: list[dict[str, Any]], key: str) -> np.ndarray:
    return np.array([p[key] for p in points])


def branches(ax: Any, points: list[dict[str, Any]], key: str, color: str, label: str, lw: float) -> None:
    """The stable branch solid, the unstable branch dashed, joined at the turning point."""
    chi, y, b = column(points, "chi_st"), column(points, key), column(points, "branch")
    turn = int(np.argmax(b > 0)) if np.any(b > 0) else len(b)
    ax.plot(chi[:turn], y[:turn], "-", color=color, lw=lw, label=label)
    ax.plot(chi[max(turn - 1, 0) :], y[max(turn - 1, 0) :], "--", color=color, lw=lw)


def s_curves(P: dict[str, Any]) -> Figure:
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    for row, name in zip(axes, CASES, strict=True):
        z, cf = load("zspace", name), load("counterflow", name)
        for ax, key, ylabel in (
            (row[0], "T_max", r"peak temperature $T_\mathrm{max}$ (K)"),
            (row[1], "omega_C_st", r"$\dot\omega_C$ at $Z_\mathrm{st}$ (kg m$^{-3}$ s$^{-1}$)"),
        ):
            branches(ax, z["points"], key, P["blue"], r"Z space, erfc $\chi(Z)$", 1.8)
            branches(
                ax,
                z["counterflow_chi_shape"]["points"],
                key,
                P["flame"],
                r"Z space, counterflow's $\chi(Z)$",
                1.0,
            )
            ax.plot(
                column(cf["points"], "chi_st"),
                column(cf["points"], key),
                "o",
                ms=3.2,
                mfc="none",
                mew=0.8,
                color=P["fg"],
                label="Cantera counterflow",
            )
            ax.set_xscale("log")
            ax.set_xlabel(r"$\chi_\mathrm{st}$ (s$^{-1}$)")
            ax.set_ylabel(ylabel)
            ax.set_title(TITLES[name])
        row[1].set_yscale("log")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    return fig


def profiles(P: dict[str, Any]) -> Figure:
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, name in zip(axes, CASES, strict=True):
        z = load("zspace", name)
        Z = np.asarray(z["Z"])
        for p in z["profiles"]:
            stable = p["branch"] == 0
            ax.plot(Z, p["T"], "-" if stable else "--", color=P["flame"] if stable else P["blue"], lw=0.9)
        ax.plot([], [], "-", color=P["flame"], label="stable branch")
        ax.plot([], [], "--", color=P["blue"], label="unstable branch")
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
        cf = load("counterflow", name)
        Z = np.asarray(cf["Z"])

        def f(z: np.ndarray) -> np.ndarray:
            return np.asarray(np.exp(-2.0 * erfcinv(2.0 * z) ** 2))

        ext = cf["extinction"]["index"]
        for p in cf["profiles"]:
            if p["index"] != ext:
                ls = "-" if p["index"] < ext else ":"
                ax.plot(Z, p["chi_shape"], ls, color=P["muted"], lw=0.7)
        ax.plot([], [], "-", color=P["muted"], lw=0.7, label="counterflow, stable branch")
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
    save("flamelet-profiles", profiles)
    save("chi-profiles", chi_profiles)
