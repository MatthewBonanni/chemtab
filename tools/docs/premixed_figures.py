"""Figures of the premixed_cantera source and the fpi model, from tools/docs/data/premixed_ch4.json
(tools/docs/premixed_data.py).

uv run --extra dev python tools/docs/premixed_figures.py [name ...]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from figstyle import _part, save
from matplotlib.figure import Figure

DATA = Path(__file__).resolve().parent / "data" / "premixed_ch4.json"
Z_SHOWN = 0.2
PROFILES = (("lean", "o", ":"), ("stoichiometric", "s", "-"), ("rich", "D", "--"))
PLASMA = {
    "light": _part("plasma", 0.0, 0.88, "plasma-light"),
    "dark": _part("plasma", 0.15, 1.0, "plasma-dark"),
}


def load() -> dict[str, Any]:
    return json.loads(DATA.read_text())


def _limits(ax: Any, d: dict[str, Any], P: dict[str, Any], x: str = "phi") -> None:
    for value in (d[x][0], d[x][-1]):
        ax.axvline(value, color=P["muted"], lw=0.9, ls="--")


def flames(P: dict[str, Any]) -> Figure:
    """Left: the flame speed of every flame against phi, and of the off-table flames between them.
    Right: T against C at the levels of progress of the leanest, stoichiometric and richest flames."""
    d = load()
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.0, 4.8))
    left.plot(d["phi"], d["SL"], "-o", color=P["blue"], ms=4.5, lw=1.4, label="solved flames")
    off = d["off_table_flames"]
    left.plot(
        off["phi"],
        off["SL"],
        "s",
        color=P["orange"],
        mfc="none",
        ms=6,
        mew=1.3,
        ls="none",
        label="off-table flames",
    )
    _limits(left, d, P)
    left.text(
        d["phi"][0], 1.02, " lean limit", transform=left.get_xaxis_transform(), color=P["muted"], ha="left"
    )
    left.text(
        d["phi"][-1], 1.02, "rich limit ", transform=left.get_xaxis_transform(), color=P["muted"], ha="right"
    )
    left.set_xlabel(r"equivalence ratio $\phi$")
    left.set_ylabel(r"laminar flame speed $S_L$ (m/s)")
    left.set_ylim(0.0, None)
    left.legend(loc="lower center")
    cmap = plt.get_cmap(P["cmap"])
    for k, (name, marker, style) in enumerate(PROFILES):
        p = d["profiles"][name]
        color = cmap(k / (len(PROFILES) - 1))
        right.plot(p["C"], p["T"], style, color=color, lw=1.2)
        right.plot(
            p["C"], p["T"], marker, color=color, ms=3.2, mew=0, ls="none", label=rf"$\phi$ = {p['phi']:.3g}"
        )
    right.set_xlabel(r"progress variable $C$")
    right.set_ylabel(r"$T$ (K)")
    right.legend(loc="upper left", title=f"{len(d['levels'])} levels of progress")
    fig.tight_layout()
    return fig


def table(P: dict[str, Any]) -> Figure:
    """T0 and the source of C of the table at S_Z = 0 over (Z, LAMBDA), the flammability limits dashed;
    and the off-table check's largest error in every column it compares."""
    d = load()
    t = d["table"]
    Z, lam = np.array(t["Z"]), np.array(t["LAMBDA"])
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6), gridspec_kw={"width_ratios": [1, 1, 1.05]})
    for ax, name, label, cmap in (
        (axes[0], "T0", r"$T_0$ (K)", P["cmap"]),
        (axes[1], "OMEGA_C", r"$\dot\omega_C$ (kg m$^{-3}$ s$^{-1}$)", PLASMA[P["name"]]),
    ):
        mesh = ax.pcolormesh(Z, lam, np.array(t[name]).T, cmap=cmap, shading="gouraud", rasterized=True)
        fig.colorbar(mesh, ax=ax, label=label, pad=0.02)
        _limits(ax, d, P, "Z")
        ax.set_xlim(0.0, Z_SHOWN)
        ax.set_xlabel(r"$\tilde Z$")
        ax.set_ylabel(r"$\Lambda$")
        for x in (0.5 * d["Z"][0], 0.5 * (d["Z"][-1] + Z_SHOWN)):
            ax.text(x, 0.5, "mixing", rotation=90, ha="center", va="center", color=P["bg"], fontsize=12)
    c = d["check"]
    between = np.array(c["flames"]["between"])
    Zf, err = np.array(c["flames"]["Z"]), np.array(c["flame_errors"])
    ax = axes[2]
    floor = 1e-6
    ax.semilogy(
        Zf[~between],
        np.maximum(err[~between], floor),
        "o",
        color=P["blue"],
        ms=5,
        label="solved flames, between levels",
    )
    ax.semilogy(
        Zf[between],
        np.maximum(err[between], floor),
        "s",
        color=P["orange"],
        mfc="none",
        ms=6,
        mew=1.3,
        label="off-table flames",
    )
    Zm, em = np.array(c["mixing"]["Z"]), np.array(c["mixing"]["errors"])
    ax.semilogy(Zm, np.maximum(em, floor), "v", color=P["muted"], ms=4.5, label="mixing")
    ax.axhline(c["tolerance"], color=P["vermillion"], lw=1.0, ls="--")
    ax.text(0.5 * Z_SHOWN, c["tolerance"] * 0.9, "tolerance", color=P["vermillion"], ha="center", va="top")
    _limits(ax, d, P, "Z")
    ax.set_xlim(0.0, Z_SHOWN)
    ax.set_xlabel(r"$Z$ of the column")
    ax.set_ylabel(r"largest $|T_0 - T| / T_\mathrm{max}$")
    ax.legend(loc="lower right")
    fig.tight_layout()
    return fig


FIGURES = {"premixed-flames": flames, "fpi-table": table}

if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        save(name, FIGURES[name])
