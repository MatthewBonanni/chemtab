"""The adapter of sources on Cantera's one-dimensional flames, mapped onto a coordinate of the table's
model.

CanteraSource holds what every such source shares: the streams and pressure, a copy of the
mechanism with the source's transport (unity Lewis number by default, what Mallard's flamelet gas
assumes; mixture-averaged or multicomponent for differential diffusion), and the mapping of a
flame's states, on its own grid in x, onto Bilger's mixture fraction. A source on a Cantera solver (the
counterflow diffusion flame of chemtab.sources.counterflow_cantera, a free or burner-stabilized
premixed flame, a reactor) subclasses it with its own trace.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Any, ClassVar

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.config import ConfigError
from chemtab.mechanism import Stream, StreamStates, stream_states

Array = NDArray[np.float64]

TRANSPORTS = {
    "unity-lewis": "unity-Lewis-number",
    "mixture-averaged": "mixture-averaged",
    "multicomponent": "multicomponent",
}
"""The table's transport tags and Cantera's names of them."""


@dataclass(frozen=True)
class CanteraSource:
    """The streams, pressure and output nodes in Z of a source on a Cantera flame."""

    stores: ClassVar[bool] = False
    fuel: Stream
    oxidizer: Stream
    pressure: float
    nodes: int = 201
    transport: str = "unity-lewis"

    def __post_init__(self) -> None:
        if self.transport not in TRANSPORTS:
            raise ConfigError(f"source.transport must be one of {', '.join(map(repr, TRANSPORTS))}")

    def solution(self, gas: ct.Solution) -> ct.Solution:
        """The mechanism of gas with the source's transport model."""
        return ct.Solution(gas.source, gas.name, transport_model=TRANSPORTS[self.transport])

    def streams(self, gas: ct.Solution) -> StreamStates:
        """The streams' mass fractions, enthalpies and Z_st."""
        return stream_states(gas, self.fuel, self.oxidizer, self.pressure)

    def mixture_fraction(self, gas: ct.Solution, flame: ct.FlameBase, st: StreamStates) -> Array:
        """Bilger's mixture fraction at each grid point of the flame."""
        Z = np.empty(len(flame.grid))
        for j in range(len(flame.grid)):
            gas.TPY = flame.T[j], self.pressure, flame.Y[:, j]
            Z[j] = gas.mixture_fraction(st.Y_fuel, st.Y_oxidizer, "mass", "Bilger")
        return Z

    def on_z(self, Z: Array, T: Array, Y: Array, st: StreamStates, nodes: Array) -> tuple[Array, Array]:
        """T (n_nodes) and Y (n_nodes, K) of states at Z (n,) with T (n,), Y (K, n), interpolated
        onto nodes, with the streams at Z = 0 and 1, and the mass fractions normalized: Cantera's
        sum to 1 only within its tolerances, and the table's thermodynamics normalize them."""
        inside = (Z > 0.0) & (Z < 1.0)
        order = np.argsort(Z[inside], kind="stable")
        Zs = np.concatenate([[0.0], Z[inside][order], [1.0]])
        Ts = np.concatenate([[self.oxidizer.T], T[inside][order], [self.fuel.T]])
        Ys = np.hstack([st.Y_oxidizer[:, None], Y[:, inside][:, order], st.Y_fuel[:, None]])
        Zs = np.maximum.accumulate(Zs)
        Yn = np.maximum(np.stack([np.interp(nodes, Zs, y) for y in Ys], axis=1), 0.0)
        return np.interp(nodes, Zs, Ts), Yn / Yn.sum(axis=1, keepdims=True)


def _restore(f: ct.FlameBase, saved: Any) -> None:
    """Restore a saved solution into another flame object; the two-point control's components,
    which a solution without it lacks, are left at their defaults."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Flow1D::fromArray", UserWarning)
        f.from_array(saved)


@dataclass(frozen=True)
class _Flame:
    """One traced counterflow flame: its saved solution and inlet mass fluxes (kg/(m^2 s)), what labels
    it, and how far Bilger's mixture fraction at its inlets is from the streams' 0 and 1 (leak)."""

    saved: Any
    mdot: tuple[float, float]
    chi_st: float
    T_max: float
    C_st: float
    leak: float
