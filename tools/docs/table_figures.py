"""Figures of the table itself: its (Z, LAMBDA) planes at several S_Z, slices through its volume, and
the stored table beside its (Z, C) lookup.

    uv run --extra dev python tools/docs/table_figures.py [name ...]

Every table is the ch4-air preset's (methane in air, FFCM-2), built here by chemtab.api.build: with
the fpv model, with the heat-loss levels HEAT_LOSS, and with the source at four
pressures. Every value drawn is a value the table stores, at its nodes, or one table.lookup returns.
With CHEMTAB_FIGURE_STORES set to a directory, each table's flamelets are kept there in a flamelet
store (fpv.flamelets.h5, heat-loss.flamelets.h5, pressure.flamelets.h5), and read from it when drawn again.
"""

from __future__ import annotations

import os
import sys
from functools import cache
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from figstyle import BRANCH_MARKERS, BRANCH_NAMES, BRANCH_STYLES, BRANCHES, UNSTABLE, branch_colors, save
from matplotlib.colors import Normalize, SymLogNorm
from matplotlib.figure import Figure
from numpy.typing import NDArray

from chemtab import api
from chemtab.config import HEAT_LOSS, PRESETS, parse
from chemtab.table import Table

Array = NDArray[np.float64]
ATM = 101325.0
PRESSURES = (1.0, 2.0, 4.0)
SZ_SHOWN = (0.0, 0.1, 0.3, 0.6, 1.0)
Z_TICKS = (0.0, 0.05, 0.2, 0.5, 1.0)
Z_LABEL = r"$\tilde Z$, square-root scale"
AZIM, ELEV = -58.0, 26.0
LINEAR = {"P": 10.0, "H_NORM": 1.0}
FIELDS = {
    "T0": ("$T_0$", "K"),
    "OMEGA_C": (r"$\dot\omega_C$", "kg/(m³ s)"),
    "C": (r"$\tilde C$", "1"),
}


GRIDS = """
[table.grids]
Z = { kind = "piecewise", nodes = 129 }   # break 2 Z_st, half the intervals below it
SZ = { nodes = 33 }                       # power, exponent 3
LAMBDA = { kind = "uniform", nodes = 101 }
"""


def config(kind: str = "fpv") -> str:
    """The ch4-air preset on fixed GRIDS: fpv, with the heat-loss levels HEAT_LOSS, or at PRESSURES."""
    text = PRESETS["ch4-air"] + GRIDS
    if kind == "heat-loss":
        text = text.replace(
            'type = "counterflow_zspace"', f'type = "counterflow_zspace"\nheat_loss = {list(HEAT_LOSS)}', 1
        )
    elif kind == "pressure":
        listed = ", ".join(f"{p * ATM:.1f}" for p in PRESSURES)
        text = text.replace("pressure = 101325.0 ", f"pressure = [{listed}] ", 1)
    return text


STORES = os.environ.get("CHEMTAB_FIGURE_STORES")


@cache
def result(kind: str = "fpv") -> api.Result:
    store = None if STORES is None else Path(STORES) / f"{kind}.flamelets.h5"
    return api.build(parse(config(kind)), store)


def built(kind: str = "fpv") -> Table:
    return result(kind).table


def volume(t: Table, name: str, level: int | None = None) -> Array:
    """A field on (Z, SZ, LAMBDA) as stored, at one P or H_NORM node of a table that has one; C is the
    mean progress variable C_MIN + LAMBDA (C_MAX - C_MIN) at every node."""
    v = t.C() if name == "C" else t.fields[name].values
    if "P" in t.axes:
        v = v[level]
    elif "H_NORM" in t.axes:
        v = v[:, :, level]
    return np.asarray(v, dtype=float)


def bounds(t: Table, name: str, level: int | None = None) -> Array:
    """C_MIN or C_MAX on (Z, SZ), at one P or H_NORM node of a table that has one."""
    v = t.fields[name].values
    if "P" in t.axes:
        v = v[level]
    elif "H_NORM" in t.axes:
        v = v[:, :, level]
    return np.asarray(v, dtype=float)


def nearest(nodes: Array, value: float) -> int:
    return int(np.argmin(np.abs(nodes - value)))


def z_axis(ax: Any, Z_st: float, P: dict[str, Any]) -> None:
    """Z over [0, 1] on a square-root scale, which widens the lean side where methane burns; Z_st
    dotted."""
    ax.set_xscale("function", functions=(np.sqrt, np.square))
    ax.set_xlim(0.0, 1.0)
    ax.set_xticks(Z_TICKS, [f"{z:g}" for z in Z_TICKS])
    ax.axvline(Z_st, color="white", lw=0.8, ls=":", alpha=0.8)


def colorbar(fig: Figure, mappable: Any, axes: Any, name: str) -> None:
    title, unit = FIELDS[name]
    cb = fig.colorbar(mappable, ax=axes, pad=0.015, fraction=0.025, aspect=12)
    cb.set_label(title if unit == "1" else f"{title} ({unit})")
    cb.outline.set_visible(False)


# ------------------------------------------------------------------ the flamelets


def s_curve(P: dict[str, Any]) -> Figure:
    """Peak temperature of every flamelet of the fpv table against chi_st: all three branches, the
    unstable one joined to the burning one at extinction."""
    states = result().states
    chi, branch = states.labels["chi_st"], states.labels["branch"]
    T_max = states.T.max(axis=1)
    colors = branch_colors(P)
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    burning = np.flatnonzero(branch == BRANCHES[0])
    for b in BRANCHES:
        idx = np.flatnonzero(branch == b)
        idx = idx[np.argsort(-chi[idx] if b == UNSTABLE else chi[idx], kind="stable")]
        line = np.concatenate([[burning[np.argmax(chi[burning])]], idx]) if b == UNSTABLE else idx
        ax.plot(chi[line], T_max[line], BRANCH_STYLES[b], color=colors[b], lw=0.8)
        ax.plot(
            chi[idx],
            T_max[idx],
            BRANCH_MARKERS[b],
            color=colors[b],
            ms=3.4,
            mew=0,
            ls="none",
            label=f"{BRANCH_NAMES[b]} branch, {len(idx)} flamelets",
        )
    ax.set_xscale("log")
    ax.set_xlabel(r"$\chi_\mathrm{st}$ (1/s)")
    ax.set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
    ax.set_title("methane in air, FFCM-2: the ch4-air preset's flamelets", fontsize=13)
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.12), fontsize=12)
    fig.tight_layout()
    return fig


# ------------------------------------------------------------------ the (Z, LAMBDA) planes at several S_Z


def sz_maps(P: dict[str, Any]) -> Figure:
    """T0, OMEGA_C and the mean C over (Z, LAMBDA) at the S_Z nodes nearest SZ_SHOWN, as stored, on
    one color scale per field."""
    t = built()
    Zn, SZn, lam = (t.axes[a].nodes for a in ("Z", "SZ", "LAMBDA"))
    picks = [nearest(SZn, s) for s in SZ_SHOWN]
    fig, axes = plt.subplots(
        3, len(picks), figsize=(16, 10.4), sharex=True, sharey=True, gridspec_kw=dict(hspace=0.4)
    )
    for row, name in enumerate(FIELDS):
        v = volume(t, name)
        norm = Normalize(float(v[:, picks].min()), float(v[:, picks].max()))
        for col, k in enumerate(picks):
            ax = axes[row, col]
            m = ax.pcolormesh(
                Zn, lam, v[:, k].T, cmap=P["cmap"], norm=norm, shading="gouraud", rasterized=True
            )
            z_axis(ax, t.stoichiometric_mixture_fraction, P)
            peak = float(v[:, k].max())
            text = {"T0": f"{peak:.0f} K", "OMEGA_C": f"{peak:.3g} kg/(m³ s)", "C": f"{peak:.3g}"}[name]
            ax.text(
                0.97,
                0.04,
                f"max {text}",
                transform=ax.transAxes,
                ha="right",
                va="bottom",
                fontsize=11,
                color=P["fg"],
                bbox=dict(boxstyle="round,pad=0.25", facecolor=P["bg"], edgecolor="none", alpha=0.85),
            )
            if row == 0:
                ax.set_title(f"$S_Z = {SZn[k]:.3g}$", fontsize=13)
            ax.set_xlabel(Z_LABEL, fontsize=11)
            ax.tick_params(labelbottom=True)
            if col == 0:
                ax.set_ylabel(r"$\Lambda$")
        colorbar(fig, m, axes[row, :], name)
    return fig


# ------------------------------------------------------------------ slices through the volume


def _plane(ax: Any, X: Array, Y: Array, Zc: Array, colors: Array, zorder: float = 1) -> None:
    if X.shape[0] < 2 or X.shape[1] < 2:
        return
    ax.plot_surface(
        X,
        Y,
        Zc,
        facecolors=colors,
        rstride=1,
        cstride=1,
        shade=False,
        linewidth=0,
        antialiased=False,
        rasterized=True,
        zorder=zorder,
    )


def _box(ax: Any, top: float, P: dict[str, Any]) -> None:
    """The edges of the volume [0, 1] x [0, 1] x [0, top]."""
    for a in (0, 1):
        for b in (0, 1):
            ax.plot([0, 1], [a, a], [b * top] * 2, color=P["muted"], lw=0.6, zorder=0)
            ax.plot([a, a], [0, 1], [b * top] * 2, color=P["muted"], lw=0.6, zorder=0)
            ax.plot([a, a], [b, b], [0, top], color=P["muted"], lw=0.6, zorder=0)


def _axes_3d(ax: Any, P: dict[str, Any], top: float, aspect: float, elev: float) -> None:
    ax.set_proj_type("ortho")
    ax.view_init(elev=elev, azim=AZIM)
    ax.set_box_aspect((1.25, 1, aspect), zoom=0.92)
    ticks = (0.0, 0.05, 0.2, 0.5, 1.0)
    ax.set_xticks(np.sqrt(ticks), [f"{z:g}" for z in ticks])
    ax.set_yticks((0, 0.5, 1), ["0", "0.5", "1"])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_zlim(0, top)
    ax.set_xlabel(r"$\tilde Z$, square-root scale", labelpad=4, fontsize=12)
    ax.set_ylabel(r"$\Lambda$", labelpad=0)
    ax.tick_params(labelsize=10, pad=0)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.set_pane_color((0, 0, 0, 0))
        axis._axinfo["grid"]["color"] = P["faint"]
        axis.line.set_color(P["muted"])


def orthogonal_3d(
    ax: Any, t: Table, v: Array, norm: Normalize, P: dict[str, Any], at: tuple[int, int, int]
) -> None:
    """The stored field v on (Z, SZ, LAMBDA) on the three orthogonal planes through the nodes at, each
    cut into quarters where the others cross it so that they are drawn in the right order."""
    Zn, SZn, lam = (t.axes[a].nodes for a in ("Z", "SZ", "LAMBDA"))
    x = np.sqrt(Zn)
    cmap = plt.get_cmap(P["cmap"])
    iz, js, kl = at
    zs = (np.arange(0, iz + 1), np.arange(iz, len(Zn)))
    ss = (np.arange(0, js + 1), np.arange(js, len(SZn)))
    ls = (np.arange(0, kl + 1), np.arange(kl, len(lam)))
    pieces = []
    for s_part in ss:
        for l_part in ls:
            S, L = np.meshgrid(SZn[s_part], lam[l_part], indexing="ij")
            pieces.append((np.full_like(S, x[iz]), L, S, v[iz][np.ix_(s_part, l_part)]))
    for z_part in zs:
        for l_part in ls:
            X, L = np.meshgrid(x[z_part], lam[l_part], indexing="ij")
            pieces.append((X, L, np.full_like(X, SZn[js]), v[:, js][np.ix_(z_part, l_part)]))
        for s_part in ss:
            X, S = np.meshgrid(x[z_part], SZn[s_part], indexing="ij")
            pieces.append((X, np.full_like(X, lam[kl]), S, v[:, :, kl][np.ix_(z_part, s_part)]))
    a, e = np.radians(AZIM), np.radians(ELEV)
    toward = np.array([1.25 * np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)])
    ax.computed_zorder = False
    pieces.sort(key=lambda p: float(np.dot([p[0].mean(), p[1].mean(), p[2].mean()], toward)))
    for k, (X, Y, Zc, values) in enumerate(pieces):
        _plane(ax, X, Y, Zc, cmap(norm(values)), zorder=k + 1)
    edge = dict(color=P["fg"], lw=1.1, zorder=len(pieces) + 1)
    xz, sj, lk = x[iz], SZn[js], lam[kl]
    ax.plot([xz] * 5, [0, 1, 1, 0, 0], [0, 0, 1, 1, 0], **edge)
    ax.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], [sj] * 5, **edge)
    ax.plot([0, 1, 1, 0, 0], [lk] * 5, [0, 0, 1, 1, 0], **edge)
    _box(ax, 1.0, P)
    _axes_3d(ax, P, 1.0, 1.0, ELEV)
    ax.set_zticks((0, 0.5, 1), ["0", "0.5", "1"])
    ax.set_zlabel("$S_Z$", labelpad=0)


def stacked_3d(ax: Any, t: Table, v: Array, norm: Normalize, P: dict[str, Any]) -> None:
    """The stored field v on the S_Z planes at the nodes nearest SZ_SHOWN, drawn evenly spaced so that
    none hides another."""
    Zn, SZn, lam = (t.axes[a].nodes for a in ("Z", "SZ", "LAMBDA"))
    x = np.sqrt(Zn)
    cmap = plt.get_cmap(P["cmap"])
    picks = [nearest(SZn, s) for s in SZ_SHOWN]
    for level, k in enumerate(picks):
        X, L = np.meshgrid(x, lam, indexing="ij")
        _plane(ax, X, L, np.full_like(X, level), cmap(norm(v[:, k])))
        for xs, ys in (([0, 1, 1, 0, 0], [0, 0, 1, 1, 0]),):
            ax.plot(xs, ys, [level] * 5, color=P["muted"], lw=0.6)
    top = len(picks) - 1
    _axes_3d(ax, P, top, 2.6, 20)
    ax.set_zticks(range(len(picks)), [f"{SZn[k]:.2g}" for k in picks])
    ax.set_zlabel("$S_Z$ planes, evenly spaced: NOT to scale", labelpad=6, fontsize=12, color=P["vermillion"])


def _cut(t: Table) -> tuple[int, int, int]:
    """The nodes the planes go through: Z nearest Z_st, S_Z = 0, and the LAMBDA of the largest
    OMEGA_C at S_Z = 0 (at 1 atm on a P axis, at the adiabatic level on an H_NORM axis)."""
    level = None
    if "P" in t.axes:
        level = nearest(t.axes["P"].nodes, ATM)
    elif "H_NORM" in t.axes:
        level = len(t.axes["H_NORM"].nodes) - 1
    iz = nearest(t.axes["Z"].nodes, t.stoichiometric_mixture_fraction)
    return iz, 0, int(np.argmax(volume(t, "OMEGA_C", level)[iz, 0]))


def _cut_title(t: Table, at: tuple[int, int, int]) -> str:
    Zv, lv = t.axes["Z"].nodes[at[0]], t.axes["LAMBDA"].nodes[at[2]]
    return rf"$\tilde Z = {Zv:.3g}$, $S_Z = 0$, $\Lambda = {lv:.2g}$"


def volume_figure(P: dict[str, Any]) -> Figure:
    """T0 and OMEGA_C of the fpv table on three orthogonal planes, and on S_Z planes."""
    t = built()
    fig = plt.figure(figsize=(13, 15.5))
    grid = fig.add_gridspec(2, 2, height_ratios=(1, 1.5), hspace=0.02, wspace=0.08)
    at = _cut(t)
    for col, name in enumerate(("T0", "OMEGA_C")):
        v = volume(t, name)
        norm = Normalize(float(v.min()), float(v.max()))
        top = fig.add_subplot(grid[0, col], projection="3d")
        orthogonal_3d(top, t, v, norm, P, at)
        bottom = fig.add_subplot(grid[1, col], projection="3d")
        stacked_3d(bottom, t, v, norm, P)
        title = FIELDS[name][0]
        top.set_title(f"{title} on {_cut_title(t, at)}", fontsize=13)
        bottom.set_title(f"{title} on five $S_Z$ planes", fontsize=13)
        title, unit = FIELDS[name]
        cb = fig.colorbar(
            plt.cm.ScalarMappable(norm=norm, cmap=P["cmap"]),
            ax=[top, bottom],
            orientation="horizontal",
            location="bottom",
            shrink=0.7,
            pad=0.06,
            aspect=30,
        )
        cb.set_label(f"{title} ({unit})")
        cb.outline.set_visible(False)
    return fig


def levels_figure(kind: str) -> Any:
    """T0 and OMEGA_C on the planes of _cut at every H_NORM or P node, on one color scale per field;
    OMEGA_C's linear below LINEAR kg/(m³ s) and logarithmic above."""

    def draw(P: dict[str, Any]) -> Figure:
        t = built(kind)
        axis = "H_NORM" if kind == "heat-loss" else "P"
        nodes = t.axes[axis].nodes
        n = len(nodes)
        fig = plt.figure(figsize=(3.6 * n + 1.0, 7.6))
        at = _cut(t)
        losses = sorted(set(result(kind).states.labels.get("heat_loss", np.zeros(1)).tolist()), reverse=True)
        for row, name in enumerate(("T0", "OMEGA_C")):
            vs = [volume(t, name, k) for k in range(n)]
            lo, hi = min(float(v.min()) for v in vs), max(float(v.max()) for v in vs)
            norm: Normalize = Normalize(lo, hi)
            if name == "OMEGA_C":
                norm = SymLogNorm(LINEAR[axis], vmin=lo, vmax=hi)
            for k in range(n):
                ax = fig.add_axes((k / n * 0.9, 0.5 - 0.48 * row, 0.9 / n, 0.44), projection="3d")
                orthogonal_3d(ax, t, vs[k], norm, P, at)
                if row == 0 and axis == "P":
                    ax.set_title(f"{nodes[k] / ATM:g} atm", fontsize=13)
                elif row == 0:
                    ax.set_title(
                        rf"$H_\mathrm{{norm}} = {nodes[k]:.3g}$, heat loss {losses[k]:g}", fontsize=12
                    )
            cax = fig.add_axes((0.925, 0.55 - 0.48 * row, 0.012, 0.34))
            cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=P["cmap"]), cax=cax)
            title, unit = FIELDS[name]
            cb.set_label(f"{title} ({unit})")
            cb.outline.set_visible(False)
        top = rf"planes {_cut_title(t, at)}, at every {'pressure' if axis == 'P' else 'heat-loss level'}"
        fig.suptitle(top, fontsize=13, y=1.05)
        return fig

    return draw


# ------------------------------------------------------------------ the stored table and its lookup


def stored(P: dict[str, Any]) -> Figure:
    """At S_Z = 0: T0, OMEGA_C and the mean C on the stored (Z, LAMBDA) nodes, beside T0, OMEGA_C and
    LAMBDA over (Z, C) as table.lookup returns them; the same nodes marked in both."""
    t = built()
    Zn, lam = t.axes["Z"].nodes, t.axes["LAMBDA"].nodes
    Z_st = t.stoichiometric_mixture_fraction
    C_min, C_max = bounds(t, "C_MIN")[:, 0], bounds(t, "C_MAX")[:, 0]
    CCn = C_min[:, None] + lam[None, :] * (C_max - C_min)[:, None]
    Zf = np.square(np.linspace(0.0, 1.0, 401))
    Cf = np.linspace(0.0, 1.03 * float(C_max.max()), 301)
    ZZ, CC = np.meshgrid(Zf, Cf)
    lo, hi = np.interp(Zf, Zn, C_min), np.interp(Zf, Zn, C_max)
    outside = (CC < lo[None, :] - 1e-9) | (CC > hi[None, :] + 1e-9)
    fig, axes = plt.subplots(3, 2, figsize=(14, 12), sharex=True, layout="constrained")
    rug = dict(ls="none", ms=6, mew=0.6, color=P["fg"], clip_on=False)
    for row, name in enumerate(("T0", "OMEGA_C", "C")):
        v = volume(t, name)[:, 0]
        norm = Normalize(float(v.min()), float(v.max()))
        left, right = axes[row]
        m = left.pcolormesh(Zn, lam, v.T, cmap=P["cmap"], norm=norm, shading="gouraud", rasterized=True)
        left.plot(Zn, np.full(len(Zn), 1.0), "|", transform=left.get_xaxis_transform(), **rug)
        left.plot(np.full(len(lam), 1.0), lam, "_", transform=left.get_yaxis_transform(), **rug)
        for j in range(0, len(lam), 10):
            left.axhline(lam[j], color="white", lw=0.5, alpha=0.7)
        left.set_ylabel(r"$\Lambda$")
        colorbar(fig, m, left, name)
        if name == "C":
            looked = (CC - lo[None, :]) / np.where(hi > lo, hi - lo, 1.0)[None, :]
            mr = right.pcolormesh(
                Zf,
                Cf,
                np.ma.masked_where(outside, looked),
                cmap=P["cmap"],
                shading="nearest",
                rasterized=True,
            )
            cb = fig.colorbar(mr, ax=right, pad=0.015, fraction=0.05, aspect=12)
            cb.set_label(r"$\Lambda$")
            cb.outline.set_visible(False)
        else:
            looked = t.lookup(name, ZZ, np.zeros_like(ZZ), CC)
            mr = right.pcolormesh(
                Zf,
                Cf,
                np.ma.masked_where(outside, looked),
                cmap=P["cmap"],
                norm=norm,
                shading="nearest",
                rasterized=True,
            )
            colorbar(fig, mr, right, name)
        right.plot(Zn, np.full(len(Zn), 1.0), "|", transform=right.get_xaxis_transform(), **rug)
        for j in range(0, len(lam), 10):
            right.plot(Zn, CCn[:, j], color="white", lw=0.5, alpha=0.7)
        right.plot(Zn, C_max, color=P["fg"], lw=0.8)
        right.set_ylabel(r"$\tilde C$")
        for ax in (left, right):
            z_axis(ax, Z_st, P)
            ax.set_xlabel(Z_LABEL, fontsize=12)
            ax.tick_params(labelbottom=True)
    axes[0, 0].set_title(r"stored on the $(\tilde Z, \Lambda)$ nodes, $S_Z = 0$", fontsize=13, pad=10)
    axes[0, 1].set_title(r"table.lookup over $(\tilde Z, \tilde C)$, $S_Z = 0$", fontsize=13, pad=10)
    return fig


FIGURES = {
    "ch4-s-curve": s_curve,
    "table-sz-maps": sz_maps,
    "table-volume": volume_figure,
    "table-volume-heat-loss": levels_figure("heat-loss"),
    "table-volume-pressure": levels_figure("pressure"),
    "table-stored": stored,
}


if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        save(name, FIGURES[name])
