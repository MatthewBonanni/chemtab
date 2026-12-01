"""Figures of the FPV table pages, from the h2-air preset's table (about a minute).

uv run python tools/docs/fpv_figures.py
"""

from __future__ import annotations

from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from figstyle import branch_colors, save
from matplotlib.figure import Figure

from chemtab import api
from chemtab.config import PRESETS, parse
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED, UNSTABLE

RESULT = api.build(parse(PRESETS["h2-air"]))
TABLE = RESULT.table
Z = TABLE.axes["Z"].nodes
SZ = TABLE.axes["SZ"].nodes
LAMBDA = TABLE.axes["LAMBDA"].nodes
BRANCHES = (
    (BURNING, "-", "o", "burning"),
    (UNSTABLE, "--", "s", "unstable"),
    (EXTINGUISHED, ":", "v", "extinguished"),
)


LEVEL_STYLES = ("-", "--", "-.", ":", (0, (5, 1, 1, 1, 1, 1)), (0, (1, 3)))
"""Line styles of the levels of a parameter, in the order of their viridis colors."""


def nearest(nodes: np.ndarray, values: tuple[float, ...]) -> list[int]:
    """The indices of the nodes nearest to each value."""
    return [int(np.argmin(np.abs(nodes - v))) for v in values]


def s_curve(P: dict[str, Any]) -> Figure:
    """The table's flamelets: peak temperature and C_st against chi_st, all three branches."""
    states, r = RESULT.states, RESULT.report
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    colors = branch_colors(P)
    T_max = states.T.max(axis=1)
    chi, branch = states.labels["chi_st"], states.labels["branch"]
    for b, ls, marker, name in BRANCHES:
        style = dict(ls=ls, lw=0.8, marker=marker, ms=3.0, mew=0, color=colors[b])
        m = branch == b
        axes[0].plot(chi[m], T_max[m], label=f"chemtab flamelets, {name} branch", **style)
        m2 = r.labels["branch"] == b
        axes[1].plot(r.labels["chi_st"][m2], r.C_st[m2], **style)
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlabel(r"$\chi_\mathrm{st}$ (s$^{-1}$)")
    axes[0].set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
    axes[1].set_ylabel(r"$C_\mathrm{st}$, the flamelets' label")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3)
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    return fig


def slices(P: dict[str, Any]) -> Figure:
    """T0 against Z: at SZ = 0 for several LAMBDA, and at LAMBDA = 1 for several SZ."""
    T0 = TABLE.fields["T0"].values
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    cmap = plt.get_cmap(P["cmap"])
    for k, lam in enumerate((0.0, 0.25, 0.5, 0.75, 1.0)):
        j = int(np.argmin(np.abs(LAMBDA - lam)))
        axes[0].plot(
            Z, T0[:, 0, j], ls=LEVEL_STYLES[k], color=cmap(k / 4), label=rf"$\Lambda$ = {LAMBDA[j]:.2f}"
        )
    picks = nearest(SZ, (0.0, 0.01, 0.05, 0.2, 0.5, 1.0))
    for k, i in enumerate(picks):
        axes[1].plot(
            Z,
            T0[:, i, -1],
            ls=LEVEL_STYLES[k],
            color=cmap(k / (len(picks) - 1)),
            label=f"$S_Z$ = {SZ[i]:.3g}",
        )
    axes[0].set_title(r"$S_Z = 0$")
    axes[1].set_title(r"$\Lambda = 1$")
    for ax in axes:
        ax.set_xlabel(r"$\tilde Z$")
        ax.set_ylabel(r"$T_0$ (K)")
        ax.legend(loc="upper right")
    fig.tight_layout()
    return fig


def source(P: dict[str, Any]) -> Figure:
    """OMEGA_C and T0 against LAMBDA at the Z node nearest Z_st, for several SZ."""
    i = int(np.argmin(np.abs(Z - TABLE.stoichiometric_mixture_fraction)))
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    cmap = plt.get_cmap(P["cmap"])
    picks = nearest(SZ, (0.0, 0.01, 0.05, 0.2, 0.5))
    for k, s in enumerate(picks):
        color = cmap(k / (len(picks) - 1))
        ls = LEVEL_STYLES[k]
        axes[0].plot(
            LAMBDA, TABLE.fields["OMEGA_C"].values[i, s], ls=ls, color=color, label=f"$S_Z$ = {SZ[s]:.3g}"
        )
        axes[1].plot(LAMBDA, TABLE.fields["T0"].values[i, s], ls=ls, color=color)
    axes[0].set_ylabel(r"$\dot\omega_C$ (kg m$^{-3}$ s$^{-1}$)")
    axes[1].set_ylabel(r"$T_0$ (K)")
    for ax in axes:
        ax.set_xlabel(r"$\Lambda$")
        ax.set_title(rf"$\tilde Z$ = {Z[i]:.3f}")
    axes[0].legend(loc="upper left")
    fig.tight_layout()
    return fig


if __name__ == "__main__":
    save("fpv-s-curve", s_curve)
    save("fpv-slices", slices)
    save("fpv-source", source)
