"""The fpi model: premixed flames, one at each node of Z -> a table on (Z, SZ, LAMBDA) in Mallard's
format.

It is the fpv model's pipeline (chemtab.fpv.build) with another ordering (PROGRESS): state k is
level k of the progress through every flame, so each node of Z is one flame, ordered by its progress,
and C rises through it (where it does not, the adjustment of C covers it, as at a fold of an
S-curve). LAMBDA = (C - C_MIN) / (C_MAX - C_MIN) at (Z, SZ), as in fpv, but LAMBDA is the progress
through the premixed flames there, not a place on an S-curve.

Outside the flammability limits reached no flame exists, and the table holds real states there too:
each level of the limit flame mixed with the pure stream, the oxidizer below the lean limit and the
fuel above the rich one, at constant enthalpy, to each node's Z (mixing, labeled branch MIXING). The
flame speed SL and thickness DELTA_L of each node become optional fields on (Z, SZ); where no flame
propagates SL is 0 and DELTA_L the limit flame's.
"""

from __future__ import annotations

from typing import Any

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab import fpv
from chemtab.mechanism import equivalence_ratio
from chemtab.states import StateSet
from chemtab.table import Table

Array = NDArray[np.float64]

FLAME, MIXING = 0, fpv.MIXING
"""The branch of a node of Z: a flame's, or the limit flame mixed with a pure stream."""

BRANCHES = {FLAME: "flame", MIXING: "mixing"}

MIXING_NODES = 24
"""The nodes of Z on each side outside the flammability limits: uniform from 0 to the lean limit,
and from the rich limit to 1 clustered at the limit, as the square of the distance."""


def coverage(states: StateSet, adiabatic: bool = True) -> list[str]:
    """What the fpi model misses in states: levels of progress (the label progress) of at least 2
    flames at Z inside (0, 1), each at least 2 levels."""
    missing = []
    if "progress" not in states.labels:
        missing.append("no label progress: the states are not levels of premixed flames")
    if len(states.nodes) < 2:
        missing.append(f"{len(states.nodes)} flames, not at least 2")
    elif not 0.0 < states.nodes[0] < states.nodes[-1] < 1.0:
        missing.append("flames at Z = 0 or 1, where only a pure stream exists")
    if len(states) < 2:
        missing.append(f"{len(states)} levels of progress, not at least 2")
    return missing


def order(states: StateSet) -> NDArray[np.intp]:
    """The order of the levels of progress, along which C rises through every flame."""
    return np.argsort(states.labels["progress"], kind="stable").astype(np.intp)


def mixing_nodes(states: StateSet) -> tuple[Array, Array]:
    """The nodes of Z below the lean limit, from 0, and above the rich one, to 1 (MIXING_NODES)."""
    Z_lean, Z_rich = float(states.nodes[0]), float(states.nodes[-1])
    k = np.arange(MIXING_NODES + 1) / MIXING_NODES
    return Z_lean * k[:-1], Z_rich + (1.0 - Z_rich) * k[1:] ** 2


def mixing(gas: ct.Solution, states: StateSet, Z: Array) -> StateSet:
    """The states of the flames' levels at nodes Z outside the flammability limits: each level of the
    limit flame mixed with the pure stream at constant enthalpy, Y and h linear between them, to Z;
    labeled branch MIXING, SL 0, DELTA_L the limit flame's, and phi."""
    if states.streams is None:
        raise ValueError("the fpi model needs the flames' streams")
    st = states.streams.states
    Z = np.asarray(Z, dtype=float)
    Z_lean, Z_rich = float(states.nodes[0]), float(states.nodes[-1])
    if np.any((Z >= Z_lean) & (Z <= Z_rich)):
        raise ValueError("mixing states lie outside the flammability limits")
    h = fpv.enthalpy(gas, states)
    T = np.empty((len(states), len(Z)))
    Y = np.empty((len(states), len(Z), gas.n_species))
    for j, z in enumerate(Z):
        lean = z < Z_lean
        limit = 0 if lean else -1
        a = z / Z_lean if lean else (1.0 - z) / (1.0 - Z_rich)
        Y_s, h_s = (st.Y_oxidizer, st.h_oxidizer) if lean else (st.Y_fuel, st.h_fuel)
        for k in range(len(states)):
            Y[k, j] = (1.0 - a) * Y_s + a * states.Y[k, limit]
            gas.HPY = (1.0 - a) * h_s + a * h[k, limit], states.pressure, Y[k, j]
            T[k, j] = gas.T
    side = np.where(Z < Z_lean, 0, -1)
    phi = np.where(Z < 1.0, equivalence_ratio(np.where(Z < 1.0, Z, 0.0), states.streams.Z_st), np.inf)
    columns = {
        "branch": np.full(len(Z), MIXING, dtype=np.int64),
        "phi": phi,
        "SL": np.zeros(len(Z)),
        "DELTA_L": states.columns["DELTA_L"][side] if "DELTA_L" in states.columns else np.zeros(len(Z)),
    }
    return StateSet(
        states.mechanism,
        states.pressure,
        "Z",
        Z,
        T,
        Y,
        dict(states.labels),
        states.streams,
        states.settings,
        states.transport,
        columns,
    )


def close(gas: ct.Solution, states: StateSet) -> StateSet:
    """The flames with the mixing states (mixing) on the nodes outside the flammability limits
    (mixing_nodes), from Z = 0 to 1; the flames' nodes labeled branch FLAME."""
    lean, rich = (mixing(gas, states, Z) for Z in mixing_nodes(states))
    flames = dict(states.columns)
    flames["branch"] = np.full(len(states.nodes), FLAME, dtype=np.int64)
    flames.setdefault("phi", equivalence_ratio(states.nodes, states.streams.Z_st if states.streams else 0.5))
    parts = (lean, states, rich)
    columns = {}
    for k in lean.columns:
        middle = flames[k] if k in flames else np.zeros(len(states.nodes))
        columns[k] = np.concatenate([lean.columns[k], middle, rich.columns[k]])
    return StateSet(
        states.mechanism,
        states.pressure,
        "Z",
        np.concatenate([p.nodes for p in parts]),
        np.concatenate([p.T for p in parts], axis=1),
        np.concatenate([p.Y for p in parts], axis=1),
        dict(states.labels),
        states.streams,
        states.settings,
        states.transport,
        columns,
    )


def mixing_checks(gas: ct.Solution, states: StateSet) -> StateSet:
    """The mixing states at the midpoints between the nodes outside the flammability limits and
    between the last of them and each limit, which the table interpolates and the off-table check
    compares with it."""
    lean, rich = mixing_nodes(states)
    lean = np.append(lean, states.nodes[0])
    rich = np.insert(rich, 0, states.nodes[-1])
    Z = np.concatenate([0.5 * (lean[1:] + lean[:-1]), 0.5 * (rich[1:] + rich[:-1])])
    return mixing(gas, states, Z)


def model_data(states: StateSet) -> dict[str, Any]:
    """The fpi table's model data: the flame type (the source's, "free" by default) and the
    flammability limits reached, in Z."""
    return {
        "flame": str(states.settings.get("flame", "free")),
        "flammability": [float(states.nodes[0]), float(states.nodes[-1])],
    }


PROGRESS = fpv.Ordering(
    "fpi",
    coverage,
    close,
    order,
    {"SL": ("SL", "m s-1"), "DELTA_L": ("DELTA_L", "m")},
    model_data,
)
"""The fpi model's ordering: the progress through premixed flames, closed by mixing outside the
flammability limits."""


def build(*args: Any, **kwargs: Any) -> tuple[Table, fpv.Report]:
    """The fpi / saghafian2015 table of premixed flames: chemtab.fpv.build with the ordering
    PROGRESS, its arguments the same."""
    return fpv.build(*args, ordering=PROGRESS, **kwargs)
