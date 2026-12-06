"""The README's figures, drawn for it from the ch4-air preset's fpv table of table_figures.py.

    uv run --extra dev python tools/docs/readme_figures.py [name ...]

readme-hero follows a dozen flamelets from their profiles in Z, to the table's rectangle in
(Z, LAMBDA), to the (Z, C) plane a solver looks the table up in. readme-s-curve is the preset's
S-curve with three of its flamelets, readme-variance T0 at LAMBDA = 1 for growing S_Z.
"""

from __future__ import annotations

import sys
from functools import cache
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
    UNSTABLE,
    branch_colors,
    save,
)
from matplotlib import patheffects
from matplotlib.colors import Normalize
from matplotlib.figure import Figure
from matplotlib.patches import ConnectionPatch
from numpy.typing import NDArray
from scipy.stats import beta
from table_figures import Z_LABEL, config, nearest, result

from chemtab import api
from chemtab.config import parse

Array = NDArray[np.float64]
LINES = "plasma"
SQRT = (np.sqrt, np.square)
Z_TICKS = (0.0, 0.05, 0.2, 0.5, 1.0)


def z_axis(ax: Any, P: dict[str, Any], label: bool = True) -> None:
    ax.set_xscale("function", functions=SQRT)
    ax.set_xlim(0.0, 1.0)
    ax.set_xticks(Z_TICKS, [f"{z:g}" for z in Z_TICKS])
    if label:
        ax.set_xlabel(Z_LABEL, fontsize=12)


def halo(P: dict[str, Any], width: float = 2.6) -> list[Any]:
    return [patheffects.withStroke(linewidth=width, foreground=P["bg"]), patheffects.Normal()]


@cache
def flamelets() -> dict[str, Any]:
    """The burning and unstable flamelets of the fpv table, their C, and a dozen of them evenly spread in
    LAMBDA at Z_st, S_Z = 0 (where LAMBDA is their C_st between the column's bounds)."""
    r = result()
    t, states = r.table, r.states
    cfg = parse(config())
    gas = ct.Solution(str(api.mechanism_file(cfg.mechanism)))
    C = states.progress(gas, cfg.progress_variable or {})
    Z_st = t.stoichiometric_mixture_fraction
    iz = nearest(t.axes["Z"].nodes, Z_st)
    lo, hi = t.fields["C_MIN"].values[iz, 0], t.fields["C_MAX"].values[iz, 0]
    C_st = np.array([np.interp(Z_st, states.nodes, c) for c in C])
    lam = (C_st - lo) / (hi - lo)
    branch = states.labels["branch"]
    burning_or_unstable = np.flatnonzero((branch == BURNING) | (branch == UNSTABLE))
    picks = sorted(
        {
            int(burning_or_unstable[np.argmin(np.abs(lam[burning_or_unstable] - x))])
            for x in np.linspace(0.12, 1, 12)
        },
        key=lambda i: lam[i],
    )
    return dict(table=t, states=states, C=C, lam=lam, picks=picks, Z_st=Z_st)


def hero(P: dict[str, Any]) -> Figure:
    """Twelve flamelets: their temperature against Z, their path through the stored (Z, LAMBDA)
    rectangle over T0, and through (Z, C) over T0 as table.lookup returns it."""
    d = flamelets()
    t, states, C = d["table"], d["states"], d["C"]
    Zn, lam_n = t.axes["Z"].nodes, t.axes["LAMBDA"].nodes
    C_min, C_max = t.fields["C_MIN"].values[:, 0], t.fields["C_MAX"].values[:, 0]
    T0 = t.fields["T0"].values[:, 0]
    norm_T = Normalize(float(T0.min()), float(T0.max()))
    lines = plt.get_cmap(LINES)
    color = {i: lines(0.1 + 0.8 * float(d["lam"][i])) for i in d["picks"]}
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw=dict(wspace=0.32))
    a, b, c = axes
    for i in d["picks"]:
        a.plot(states.nodes, states.T[i], color=color[i], lw=1.5)
    a.set_ylabel("temperature (K)")
    a.set_title("flamelets", fontsize=14, pad=10)
    b.pcolormesh(Zn, lam_n, T0.T, cmap=P["cmap"], norm=norm_T, shading="gouraud", rasterized=True)
    Zf = np.square(np.linspace(0.0, 1.0, 301))
    Cf = np.linspace(0.0, 1.03 * float(C_max.max()), 241)
    ZZ, CC = np.meshgrid(Zf, Cf)
    lo, hi = np.interp(Zf, Zn, C_min), np.interp(Zf, Zn, C_max)
    looked = t.lookup("T0", ZZ, np.zeros_like(ZZ), CC)
    m = c.pcolormesh(
        Zf,
        Cf,
        np.ma.masked_where((CC < lo - 1e-9) | (CC > hi + 1e-9), looked),
        cmap=P["cmap"],
        norm=norm_T,
        shading="nearest",
        rasterized=True,
    )
    c.plot(Zn, C_max, color=P["fg"], lw=0.8)
    inner = slice(1, -1)
    for i in d["picks"]:
        Ci = np.interp(Zn, states.nodes, C[i])
        span = np.where(C_max > C_min, C_max - C_min, 1.0)
        on = (C_max > C_min)[inner]
        b.plot(Zn[inner][on], ((Ci - C_min) / span)[inner][on], color=color[i], lw=1.3, path_effects=halo(P))
        c.plot(states.nodes, C[i], color=color[i], lw=1.3, path_effects=halo(P))
    b.set_ylabel(r"$\Lambda$")
    b.set_title(r"the table, stored on $(\tilde Z, \Lambda)$", fontsize=14, pad=10)
    c.set_ylabel(r"$\tilde C$")
    c.set_title(r"looked up over $(\tilde Z, \tilde C)$", fontsize=14, pad=10)
    for ax in axes:
        z_axis(ax, P)
    Z_st = d["Z_st"]
    for i in d["picks"]:
        T_st = np.interp(Z_st, states.nodes, states.T[i])
        C_st = np.interp(Z_st, states.nodes, C[i])
        for (ax1, p1), (ax2, p2) in (
            ((a, (Z_st, T_st)), (b, (Z_st, d["lam"][i]))),
            ((b, (Z_st, d["lam"][i])), (c, (Z_st, C_st))),
        ):
            fig.add_artist(
                ConnectionPatch(
                    p1, p2, "data", "data", axesA=ax1, axesB=ax2, color=color[i], lw=0.6, alpha=0.45, zorder=0
                )
            )
    for ax in (b, c):
        ax.plot([Z_st], [0], alpha=0)
    cb = fig.colorbar(m, ax=axes, pad=0.015, fraction=0.02, aspect=18)
    cb.set_label("$T_0$ (K)")
    cb.outline.set_visible(False)
    return fig


def s_curve(P: dict[str, Any]) -> Figure:
    """Peak temperature of every flamelet against chi_st, with the profiles of three of them: burning,
    near extinction and unstable."""
    states = result().states
    chi, branch = states.labels["chi_st"], states.labels["branch"]
    T_max = states.T.max(axis=1)
    colors = branch_colors(P)
    fig, ax = plt.subplots(figsize=(7.4, 5.2))
    burning = np.flatnonzero(branch == BURNING)
    for b in BRANCHES:
        idx = np.flatnonzero(branch == b)
        idx = idx[np.argsort(-chi[idx] if b == UNSTABLE else chi[idx], kind="stable")]
        line = np.concatenate([[burning[np.argmax(chi[burning])]], idx]) if b == UNSTABLE else idx
        ax.plot(chi[line], T_max[line], BRANCH_STYLES[b], color=colors[b], lw=1.0)
        ax.plot(chi[idx], T_max[idx], BRANCH_MARKERS[b], color=colors[b], ms=3.6, mew=0, ls="none")
        ax.plot(
            [],
            [],
            BRANCH_STYLES[b],
            marker=BRANCH_MARKERS[b],
            color=colors[b],
            ms=4.5,
            mew=0,
            label=f"{BRANCH_NAMES[b]}",
        )
    unstable = np.flatnonzero(branch == UNSTABLE)
    chosen = (
        (int(burning[np.argmin(np.abs(np.log(chi[burning]) - np.log(0.1)))]), BURNING, (0.3, 0.1)),
        (int(burning[np.argmax(chi[burning])]), BURNING, (0.535, 0.1)),
        (int(unstable[np.argmin(np.abs(np.log(chi[unstable]) - np.log(0.1)))]), UNSTABLE, (0.77, 0.1)),
    )
    for i, b, (x0, y0) in chosen:
        inset = ax.inset_axes((x0, y0, 0.2, 0.25))
        inset.plot(states.nodes, states.T[i], color=colors[b], lw=1.3)
        inset.set_xscale("function", functions=SQRT)
        inset.set_xlim(0, 1)
        inset.set_ylim(250, 2300)
        inset.set_xticks((0, 0.05, 1), ["0", "0.05", "1"])
        inset.set_yticks(())
        inset.tick_params(labelsize=9, length=2, pad=1)
        inset.set_facecolor(P["bg"])
        inset.patch.set_alpha(0.9)
        inset.text(
            0.97,
            0.9,
            rf"$T(Z)$, ${chi[i]:.3g}$ 1/s",
            transform=inset.transAxes,
            ha="right",
            va="top",
            fontsize=9,
            color=P["muted"],
        )
        ax.plot(chi[i], T_max[i], "o", ms=9, mfc="none", mec=P["fg"], mew=1.0)
        fig.add_artist(
            ConnectionPatch(
                (chi[i], T_max[i]),
                (0.5, 1.0),
                "data",
                "axes fraction",
                axesA=ax,
                axesB=inset,
                color=P["muted"],
                lw=0.7,
            )
        )
    ax.set_xscale("log")
    ax.set_xlabel(r"$\chi_\mathrm{st}$ (1/s)")
    ax.set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
    ax.set_ylim(200, 2350)
    ax.legend(loc="upper right", fontsize=11, ncol=3, bbox_to_anchor=(1.0, 1.08), handlelength=1.8)
    fig.tight_layout()
    return fig


def variance(P: dict[str, Any]) -> Figure:
    """T0 at LAMBDA = 1 against Z at growing S_Z, offset as ridges, each over the beta PDF at
    Z = Z_st of its S_Z."""
    t = result().table
    Zn, SZn = t.axes["Z"].nodes, t.axes["SZ"].nodes
    T = t.fields["T0"].values[:, :, -1]
    Z_st = t.stoichiometric_mixture_fraction
    picks = [nearest(SZn, s) for s in (0.0, 0.01, 0.03, 0.1, 0.3, 0.6, 1.0)]
    cmap = plt.get_cmap(P["cmap"])
    fig, ax = plt.subplots(figsize=(7.4, 5.2))
    step, height = 1.0, 0.9
    T_lo, T_hi = 300.0, float(T.max())
    z = np.square(np.linspace(0.0, 1.0, 801))[1:-1]
    for n, k in enumerate(picks[::-1]):
        base = (len(picks) - 1 - n) * step
        color = cmap(1 - (len(picks) - 1 - n) / (len(picks) - 1))
        y = base + height * (T[:, k] - T_lo) / (T_hi - T_lo)
        ax.plot(Zn, y, color=color, lw=1.8, zorder=2 * n + 2)
        tall = 0.55 * step
        if 0 < SZn[k] < 1:
            a, b = Z_st * (1 / SZn[k] - 1), (1 - Z_st) * (1 / SZn[k] - 1)
            mass = beta.pdf(z, a, b) * np.gradient(z) / np.gradient(np.sqrt(z))
            ax.fill_between(z, base, base + tall * mass / mass.max(), color=color, alpha=0.25, lw=0, zorder=0)
        else:
            spikes = ((Z_st, 1.0),) if SZn[k] == 0 else ((0.0, 1 - Z_st), (1.0, Z_st))
            for zs, w in spikes:
                ax.plot(
                    [zs, zs],
                    [base, base + tall * w],
                    color=color,
                    alpha=0.5,
                    lw=3,
                    zorder=0,
                    solid_capstyle="butt",
                )
        ax.text(
            1.02,
            base + 0.02,
            f"$S_Z = {SZn[k]:.2g}$",
            transform=ax.get_yaxis_transform(),
            fontsize=11,
            va="bottom",
            ha="left",
            color=P["fg"],
        )
    ax.axvline(Z_st, color=P["muted"], lw=0.7, ls=":", zorder=0)
    z_axis(ax, P)
    ax.set_yticks(())
    ax.spines["left"].set_visible(False)
    ax.set_ylim(-0.1, (len(picks) - 1) * step + height + 0.1)
    ax.set_title(
        r"$T_0$ at $\Lambda = 1$, 300 K to its peak, over the $\beta$-PDF at $Z_\mathrm{st}$ (analytic)",
        fontsize=12,
        color=P["fg"],
    )
    fig.tight_layout()
    return fig


FIGURES = {
    "readme-hero": hero,
    "readme-s-curve": s_curve,
    "readme-variance": variance,
}


if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        save(name, FIGURES[name])
