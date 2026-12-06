"""Figures of the tables built from every source (about eight minutes), and of a table on a pressure
axis (about two and a half hours).

    uv run --extra dev python tools/docs/source_figures.py [name ...]

Each table is built here by chemtab.api.build from an input file: the h2-air preset's streams with the
counterflow zspace source, with the counterflow cantera source at unity Lewis number and
mixture-averaged, with the precomputed source reading the counterflow cantera source's flames
written as FlameMaster files without their branches; and the ch4-air preset (FFCM-2) with the
counterflow zspace source at four pressures.
"""

from __future__ import annotations

import sys
import tempfile
from functools import cache
from pathlib import Path
from typing import Any

import cantera as ct
import matplotlib.pyplot as plt
import numpy as np
from figstyle import BRANCH_MARKERS, BRANCH_NAMES, BRANCH_STYLES, BRANCHES, UNSTABLE, branch_colors, save
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from numpy.typing import NDArray

from chemtab import api
from chemtab.config import PRESETS, parse

Array = NDArray[np.float64]
CHI = r"$\chi_\mathrm{st}$ (1/s)"
ATM = 101325.0
HEAD = """[mechanism]
file = "h2o2.yaml"

[streams.fuel]
X = { H2 = 0.5, N2 = 0.5 }
T = 300.0

[streams.oxidizer]
X = { O2 = 0.21, N2 = 0.79 }
T = 300.0

[table]
model = "fpv"
progress_variable = { H2O = 1.0 }
output = "h2_fpv.h5"
species = ["OH", "H2O"]

"""
SOURCES = {
    "counterflow-zspace": 'type = "counterflow_zspace"\npressure = 101325.0\n',
    "counterflow-cantera": 'type = "counterflow_cantera"\npressure = 101325.0\n',
    "counterflow-cantera-mixture-averaged": (
        'type = "counterflow_cantera"\npressure = 101325.0\ntransport = "mixture-averaged"\n'
    ),
}
TITLES = {
    "counterflow-zspace": "counterflow zspace",
    "counterflow-cantera": "counterflow cantera, unity Lewis number",
    "counterflow-cantera-mixture-averaged": "counterflow cantera, mixture-averaged",
    "precomputed": "precomputed, FlameMaster files",
}
PRESSURES = (0.5, 1.0, 2.0, 4.0)
LEVEL_STYLES = ("-", "--", "-.", ":")
LEVEL_MARKERS = ("o", "s", "D", "^")


def config(source: str) -> str:
    return HEAD + "[source]\n" + source


@cache
def built(name: str) -> api.Result:
    """The table of one source."""
    if name == "precomputed":
        return precomputed()
    return api.build(parse(config(SOURCES[name])))


def write_flamemaster(path: Path, Z: Array, T: Array, Y: Array, species: list[str], chi_st: float) -> None:
    """One flamelet as a FlameMaster ASCII file: header, then each variable's name and values."""
    lines = ["header", "", f"chi_st = {chi_st:.10g}", "", "body"]
    for name, values in (("Z", Z), ("temperature", T)):
        lines += [name, *(f"{v:.12e}" for v in values)]
    for k, s in enumerate(species):
        lines += [f"massfraction-{s}", *(f"{v:.12e}" for v in Y[:, k])]
    path.write_text("\n".join([*lines, "trailer", ""]))


def precomputed() -> api.Result:
    """The counterflow cantera source's flames, written as FlameMaster files without their branches,
    read by the precomputed source."""
    states = built("counterflow-cantera").states
    species = ct.Solution("h2o2.yaml").species_names
    with tempfile.TemporaryDirectory() as tmp:
        for i in range(len(states)):
            write_flamemaster(
                Path(tmp) / f"flamelet_{i:03d}.kg",
                states.nodes,
                states.T[i],
                states.Y[i],
                species,
                float(states.labels["chi_st"][i]),
            )
        source = f'type = "precomputed"\nformat = "flamemaster"\npath = "{tmp}/*.kg"\npressure = 101325.0\n'
        return api.build(parse(config(source)))


def pressure_config() -> str:
    """The ch4-air preset at PRESSURES."""
    listed = ", ".join(f"{p * ATM:.1f}" for p in PRESSURES)
    return PRESETS["ch4-air"].replace("pressure = 101325.0", f"pressure = [{listed}]")


@cache
def pressure_axis() -> api.Result:
    return api.build(parse(pressure_config()))


def s_curve(ax: Any, chi: Array, y: Array, branch: Array, P: dict[str, Any], **style: Any) -> None:
    """Every state as a marker, shaped by branch, joined by a thin line per branch in S-curve order."""
    colors = branch_colors(P)
    for b in BRANCHES:
        idx = np.flatnonzero(branch == b)
        if not idx.size:
            continue
        idx = idx[np.argsort(-chi[idx] if b == UNSTABLE else chi[idx], kind="stable")]
        line = idx
        burning = np.flatnonzero(branch == BRANCHES[0])
        if b == UNSTABLE and burning.size:
            line = np.concatenate([[burning[np.argmax(chi[burning])]], idx])
        color = style.get("color", colors[b])
        marker = style.get("marker", BRANCH_MARKERS[b])
        ax.plot(chi[line], y[line], BRANCH_STYLES[b], color=color, lw=0.8)
        ax.plot(chi[idx], y[idx], marker, color=color, ms=style.get("ms", 3.2), mew=0, ls="none")


def branch_legend(fig: Figure, P: dict[str, Any], color: str | None = None, y: float = 0.0) -> None:
    colors = branch_colors(P)
    handles = [
        Line2D(
            [],
            [],
            color=color or colors[b],
            ls=BRANCH_STYLES[b],
            lw=0.8,
            marker=BRANCH_MARKERS[b],
            ms=4.5,
            mew=0,
        )
        for b in BRANCHES
    ]
    if color:
        for h in handles:
            h.set_marker("")
    fig.legend(
        handles,
        [f"{BRANCH_NAMES[b]} branch" for b in BRANCHES],
        loc="lower center",
        ncol=3,
        bbox_to_anchor=(0.5, y),
    )


def field_map(
    fig: Figure,
    ax: Any,
    table: Any,
    name: str,
    title: str,
    unit: str,
    P: dict[str, Any],
    C_top: float,
    pressure: float | None = None,
) -> None:
    """A field at S_Z = 0 over Z and C, as table.lookup returns it, masked outside [C_MIN, C_MAX]."""
    Zf = np.linspace(0.0, 1.0, 301)
    Cf = np.linspace(0.0, C_top, 241)
    Zn = table.axes["Z"].nodes
    j = (
        (slice(None), 0)
        if pressure is None
        else (int(np.argmin(np.abs(table.axes["P"].nodes - pressure))), slice(None), 0)
    )
    C_min = np.interp(Zf, Zn, table.fields["C_MIN"].values[j])
    C_max = np.interp(Zf, Zn, table.fields["C_MAX"].values[j])
    ZZ, CC = np.meshgrid(Zf, Cf)
    inside = (CC >= C_min[None, :]) & (CC <= C_max[None, :])
    kw = {} if pressure is None else {"P": pressure}
    v = table.lookup(name, ZZ, np.zeros_like(ZZ), CC, **kw)
    m = ax.pcolormesh(
        Zf, Cf, np.ma.masked_where(~inside, v), cmap=P["cmap"], shading="nearest", rasterized=True
    )
    ax.plot(Zf, C_max, color=P["fg"], lw=0.8)
    ax.axvline(table.stoichiometric_mixture_fraction, color=P["muted"], lw=0.6, ls=":")
    cb = fig.colorbar(m, ax=ax, pad=0.02)
    cb.set_label(f"{title} ({unit})")
    cb.outline.set_visible(False)
    ax.set_xlabel(r"$\tilde Z$")
    ax.set_ylabel(r"$\tilde C$")


def source_figure(name: str) -> Any:
    """One source's S-curve and its table's T0 and source of C at S_Z = 0."""

    def draw(P: dict[str, Any]) -> Figure:
        r = built(name)
        states = r.states
        fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw=dict(width_ratios=(1, 1.1, 1.1)))
        s_curve(axes[0], states.labels["chi_st"], states.T.max(axis=1), states.labels["branch"], P)
        axes[0].set_xscale("log")
        axes[0].set_xlabel(CHI)
        axes[0].set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
        axes[0].set_title(f"{len(states)} states", fontsize=13)
        top = 1.03 * float(r.table.fields["C_MAX"].values.max())
        field_map(fig, axes[1], r.table, "T0", "$T_0$", "K", P, top)
        field_map(fig, axes[2], r.table, "OMEGA_C", r"$\dot\omega_C$", "kg/(m³ s)", P, top)
        axes[1].set_title(r"the table's $T_0$, $S_Z = 0$", fontsize=13)
        axes[2].set_title(r"the table's $\dot\omega_C$, $S_Z = 0$", fontsize=13)
        fig.suptitle(TITLES[name], fontsize=14)
        branch_legend(fig, P)
        fig.tight_layout(rect=(0, 0.09, 1, 1))
        return fig

    return draw


def compare(P: dict[str, Any]) -> Figure:
    """C_MAX, and T0 of the most burning state, against Z at S_Z = 0 in the tables of every source."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    styles = ("-", "--", "-.", ":")
    colors = (P["blue"], P["orange"], P["purple"], P["green"])
    Zf = np.linspace(0.0, 1.0, 401)
    for k, name in enumerate(TITLES):
        t = built(name).table
        C_max = np.interp(Zf, t.axes["Z"].nodes, t.fields["C_MAX"].values[:, 0])
        T = t.lookup("T0", Zf, np.zeros_like(Zf), C_max)
        style = dict(ls=styles[k], color=colors[k], lw=1.7)
        axes[0].plot(Zf, C_max, label=TITLES[name], **style)
        axes[1].plot(Zf, T, **style)
    for ax in axes:
        ax.axvline(
            built("counterflow-zspace").table.stoichiometric_mixture_fraction, color=P["muted"], lw=0.6
        )
        ax.set_xlabel(r"$\tilde Z$")
    axes[0].set_ylabel(r"$C_\mathrm{max}$ at $S_Z = 0$")
    axes[1].set_ylabel(r"$T_0$ at $\Lambda = 1$, $S_Z = 0$ (K)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=2)
    fig.tight_layout(rect=(0, 0.15, 1, 1))
    return fig


def pressure(P: dict[str, Any]) -> Figure:
    """The S-curve at each pressure of a P axis, and the table's T0 and source of C there."""
    r = pressure_axis()
    t, states = r.table, r.states
    cmap = plt.get_cmap(P["cmap"])
    colors = [cmap(k / (len(PRESSURES) - 1)) for k in range(len(PRESSURES))]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    i = int(np.argmin(np.abs(t.axes["Z"].nodes - t.stoichiometric_mixture_fraction)))
    for k, p in enumerate(PRESSURES):
        at = np.flatnonzero(np.isclose(states.labels["P"], p * ATM))
        s_curve(
            axes[0],
            states.labels["chi_st"][at],
            states.T[at].max(axis=1),
            states.labels["branch"][at],
            P,
            color=colors[k],
            marker=LEVEL_MARKERS[k],
            ms=2.6,
        )
        j = int(np.argmin(np.abs(t.axes["P"].nodes - p * ATM)))
        style = dict(ls=LEVEL_STYLES[k], color=colors[k], lw=1.6)
        axes[1].plot(
            t.axes["LAMBDA"].nodes,
            t.fields["T0"].values[j, i, 0],
            marker=LEVEL_MARKERS[k],
            ms=3,
            markevery=8,
            **style,
        )
        axes[2].plot(
            t.axes["LAMBDA"].nodes,
            t.fields["OMEGA_C"].values[j, i, 0],
            marker=LEVEL_MARKERS[k],
            ms=3,
            markevery=8,
            **style,
        )
    axes[0].set_xscale("log")
    axes[0].set_xlabel(CHI)
    axes[0].set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
    axes[0].set_title("S-curves", fontsize=13)
    axes[1].set_xlabel(r"$\Lambda$")
    axes[1].set_ylabel(r"$T_0$ (K)")
    axes[1].set_title(rf"$\tilde Z = {t.axes['Z'].nodes[i]:.3g}$, $S_Z = 0$", fontsize=13)
    axes[2].set_xlabel(r"$\Lambda$")
    axes[2].set_ylabel(r"$\dot\omega_C$ (kg/(m³ s))")
    axes[2].set_yscale("symlog", linthresh=10.0)
    axes[2].set_title(rf"$\tilde Z = {t.axes['Z'].nodes[i]:.3g}$, $S_Z = 0$", fontsize=13)
    handles = [
        Line2D([], [], color=c, ls=LEVEL_STYLES[k], marker=LEVEL_MARKERS[k], ms=5, lw=1.6)
        for k, c in enumerate(colors)
    ]
    fig.legend(
        handles, [f"{p:g} atm" for p in PRESSURES], loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.08)
    )
    branch_legend(fig, P, color=P["fg"])
    fig.tight_layout(rect=(0, 0.17, 1, 1))
    return fig


FIGURES = {
    **{f"source-{name}": source_figure(name) for name in TITLES},
    "source-tables": compare,
    "pressure-axis": pressure,
}


if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        save(name, FIGURES[name])
