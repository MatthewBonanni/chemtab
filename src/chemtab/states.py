"""Thermochemical states: what a source solves and a table model tabulates.

A StateSet holds states (T, Y) on one coordinate's nodes, with named labels per state (for
flamelets chi_st and branch) and per node (for premixed flames, each node one flame: its equivalence
ratio and flame speed), all at one pressure or each at its label P, and what the model needs to
know of the source: the mechanism, the streams and the source's settings. Nothing in it is specific
to one source.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.mechanism import Stream, StreamStates

Array = NDArray[np.float64]


@dataclass(frozen=True)
class Streams:
    """The two streams of a source, their mass fractions and enthalpies, and Z_st."""

    fuel: Stream
    oxidizer: Stream
    states: StreamStates

    @property
    def Z_st(self) -> float:
        """The stoichiometric mixture fraction."""
        return self.states.Z_st


@dataclass(frozen=True)
class StateSet:
    """n states on n_points nodes of a coordinate: T (n, n_points), Y (n, n_points, n_species), and
    each label an array (n,), each column label an array (n_points,).

    coordinate: the name of the coordinate ("Z" for flamelets), nodes: its nodes. pressure (Pa): of
    every state, unless a label P gives each state's own. settings: the source's settings, which
    determine the states. transport: the transport model the states were solved with, as the table
    records it ("unity-lewis", "mixture-averaged" or "multicomponent").
    """

    mechanism: str
    pressure: float
    coordinate: str
    nodes: Array
    T: Array
    Y: Array
    labels: dict[str, NDArray[Any]]
    streams: Streams | None = None
    settings: dict[str, Any] = field(default_factory=dict)
    transport: str = "unity-lewis"
    columns: dict[str, NDArray[Any]] = field(default_factory=dict)

    def __post_init__(self) -> None:
        n, m = self.T.shape
        if m != len(self.nodes) or self.Y.shape[:2] != (n, m):
            raise ValueError(f"T {self.T.shape} and Y {self.Y.shape} do not match {len(self.nodes)} nodes")
        for name, values in self.labels.items():
            if values.shape != (n,):
                raise ValueError(f"label {name}: shape {values.shape}, not ({n},)")
        for name, values in self.columns.items():
            if values.shape != (m,):
                raise ValueError(f"column label {name}: shape {values.shape}, not ({m},)")

    def __len__(self) -> int:
        return len(self.T)

    def select(self, keep: NDArray[Any]) -> StateSet:
        """The states at the indices or mask keep, in that order."""
        return replace(
            self, T=self.T[keep], Y=self.Y[keep], labels={k: v[keep] for k, v in self.labels.items()}
        )

    def split(self, label: str) -> list[tuple[float, StateSet]]:
        """The states by a label's values, ascending, each value with its states without the label;
        all of them, with value nan, when there is no such label."""
        if label not in self.labels:
            return [(float("nan"), self)]
        out = []
        for value in np.unique(self.labels[label]):
            group = self.select(np.flatnonzero(self.labels[label] == value))
            labels = {k: v for k, v in group.labels.items() if k != label}
            out.append((float(value), replace(group, labels=labels)))
        return out

    def pressures(self) -> list[tuple[float, StateSet]]:
        """The states by pressure, ascending: each pressure with its states at it, without the P label."""
        if "P" not in self.labels:
            return [(self.pressure, self)]
        return [(p, replace(group, pressure=p)) for p, group in self.split("P")]

    def progress(self, gas: ct.Solution, weights: Mapping[str, float]) -> Array:
        """The progress variable C = sum_k w_k Y_k at every node of every state: (n, n_points)."""
        return np.asarray(self.Y @ weight_vector(gas, weights))


def join(sets: Sequence[StateSet], label: str, values: Sequence[float]) -> StateSet:
    """States of several sets as one StateSet, each labeled by its set's value; on the same nodes, with
    the same labels, and the first set's streams, settings and pressure."""
    first = sets[0]
    for s in sets[1:]:
        if not np.array_equal(s.nodes, first.nodes) or s.labels.keys() != first.labels.keys():
            raise ValueError(f"states joined by {label} must share their nodes and labels")
    labels = {k: np.concatenate([s.labels[k] for s in sets]) for k in first.labels}
    labels[label] = np.concatenate(
        [np.full(len(s), v, dtype=float) for s, v in zip(sets, values, strict=True)]
    )
    return replace(
        first, T=np.concatenate([s.T for s in sets]), Y=np.concatenate([s.Y for s in sets]), labels=labels
    )


def at_pressures(sets: Sequence[StateSet]) -> StateSet:
    """States at several pressures as one StateSet, each labeled by its pressure P, the settings with
    every pressure."""
    joined = join(sets, "P", [s.pressure for s in sets])
    return replace(joined, settings={**joined.settings, "pressure": [s.pressure for s in sets]})


def onto_z(streams: Streams, Z: Array, T: Array, Y: Array, nodes: Array) -> tuple[Array, Array]:
    """T (n_nodes) and Y (n_nodes, K) of a flamelet given at Z (n,) with T (n,) and Y (K, n),
    interpolated onto nodes in Z, with the streams at Z = 0 and 1, and the mass fractions normalized
    (a solver's sum to 1 only within its tolerances; the table's thermodynamics normalize them)."""
    st = streams.states
    inside = (Z > 0.0) & (Z < 1.0)
    order = np.argsort(Z[inside], kind="stable")
    Zs = np.maximum.accumulate(np.concatenate([[0.0], Z[inside][order], [1.0]]))
    Ts = np.concatenate([[streams.oxidizer.T], T[inside][order], [streams.fuel.T]])
    Ys = np.hstack([st.Y_oxidizer[:, None], Y[:, inside][:, order], st.Y_fuel[:, None]])
    Yn = np.maximum(np.stack([np.interp(nodes, Zs, y) for y in Ys], axis=1), 0.0)
    return np.interp(nodes, Zs, Ts), Yn / Yn.sum(axis=1, keepdims=True)


def weight_vector(gas: ct.Solution, weights: Mapping[str, float]) -> Array:
    """Progress-variable weights by species name as a vector over the mechanism's species."""
    w = np.zeros(gas.n_species)
    for name, value in weights.items():
        w[gas.species_index(name)] = value
    return w


def default_progress_variable(gas: ct.Solution) -> dict[str, float]:
    """Y_H2O for hydrogen; Y_CO2 + Y_CO + Y_H2O + Y_H2 when the mechanism has carbon (Ihme & Pitsch)."""
    names = ["CO2", "CO", "H2O", "H2"] if "C" in gas.element_names else ["H2O"]
    return {name: 1.0 for name in names if name in gas.species_names}
