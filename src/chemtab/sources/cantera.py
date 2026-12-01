"""Sources from Cantera's one-dimensional flames, mapped onto a coordinate of the table's model.

CanteraSource holds what every such source shares: the streams and pressure, a copy of the
mechanism with the source's transport (unity Lewis number by default, what Mallard's flamelet gas
assumes; mixture-averaged or multicomponent for differential diffusion), and the mapping of a
flame's states, on its own grid in x, onto Bilger's mixture fraction. A source on another Cantera solver
(a free or burner-stabilized premixed flame, a reactor) subclasses it with its own trace.

CounterflowSource ("cantera_counterflow") traces the S-curve of a counterflow diffusion flame: the
burning branch by strain scaling, through extinction and down the unstable branch by two-point
control, and the extinguished branch, from the streams mixed, by strain scaling over the same
chi_st range and past extinction.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, ClassVar

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.config import ConfigError, Reader, count
from chemtab.mechanism import Stream, StreamStates, stream_states
from chemtab.sources.zspace import BURNING, EXTINGUISHED, UNSTABLE, z_grid
from chemtab.states import StateSet, Streams, default_progress_variable, weight_vector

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
    """One traced counterflow flame: its saved solution and what labels it."""

    saved: Any
    chi_st: float
    T_max: float
    C_st: float


@dataclass(frozen=True)
class CounterflowSource(CanteraSource):
    """The "cantera_counterflow" source: counterflow diffusion flames over the S-curve.

    width: the domain (m); mdot: the fuel inlet's mass flux (kg/(m^2 s)) of the first flame, the
    oxidizer's set for equal momentum; strain_factor: the inlet fluxes' factor per step of the
    burning branch; past_extinction: the extinguished branch reaches this multiple of the extinction
    chi_st; max_flames: of the burning and unstable branches. chi_st = 2 D |dZ/dx|^2 at Z_st, with
    D = lambda/(rho c_p).
    """

    name: ClassVar[str] = "cantera_counterflow"
    width: float = 0.1
    mdot: float = 0.01
    strain_factor: float = 1.4
    past_extinction: float = 3.0
    max_flames: int = 400
    _traced: dict[str, Any] = field(default_factory=dict, compare=False, repr=False)

    @classmethod
    def parse(cls, section: Reader, fuel: Stream, oxidizer: Stream) -> CounterflowSource:
        """The source from the [source] section of the input."""
        source = cls(
            fuel,
            oxidizer,
            section.number("pressure"),
            count(section, "nodes", 201, 11),
            section.get("transport", str, "unity-lewis"),
            section.number("width", 0.1),
            section.number("mdot", 0.01),
            section.number("strain_factor", 1.4),
            section.number("past_extinction", 3.0),
            count(section, "max_flames", 400, 3),
        )
        if source.strain_factor <= 1.0 or source.past_extinction <= 1.0:
            raise ConfigError("source.strain_factor and source.past_extinction must exceed 1")
        return source

    def describe(self) -> str:
        """What the source solves, for the command's output."""
        return f"the S-curve of counterflow flames, mapped to {self.nodes} nodes in Z,"

    def settings(self, mechanism_sha256: str) -> dict[str, Any]:
        """Everything that determines the flames."""
        return {
            "source": self.name,
            "mechanism_sha256": mechanism_sha256,
            "cantera": ct.__version__,
            "fuel": {"X": dict(self.fuel.X), "T": self.fuel.T},
            "oxidizer": {"X": dict(self.oxidizer.X), "T": self.oxidizer.T},
            "pressure": self.pressure,
            "nodes": self.nodes,
            "transport": self.transport,
            "width": self.width,
            "mdot": self.mdot,
            "strain_factor": self.strain_factor,
            "past_extinction": self.past_extinction,
            "max_flames": self.max_flames,
        }

    def _flame(self, gas: ct.Solution, st: StreamStates) -> ct.CounterflowDiffusionFlame:
        gas.TPY = self.fuel.T, self.pressure, st.Y_fuel
        rho_f = gas.density
        gas.TPY = self.oxidizer.T, self.pressure, st.Y_oxidizer
        rho_o = gas.density
        f = ct.CounterflowDiffusionFlame(gas, width=self.width)
        f.P = self.pressure
        f.fuel_inlet.X, f.fuel_inlet.T = self.fuel.composition(), self.fuel.T
        f.oxidizer_inlet.X, f.oxidizer_inlet.T = self.oxidizer.composition(), self.oxidizer.T
        f.fuel_inlet.mdot = self.mdot
        f.oxidizer_inlet.mdot = self.mdot * np.sqrt(rho_o / rho_f)
        f.set_refine_criteria(ratio=3, slope=0.05, curve=0.1, prune=0.02)
        return f

    def _record(
        self, gas: ct.Solution, f: ct.CounterflowDiffusionFlame, st: StreamStates, w: Array
    ) -> _Flame:
        Z = self.mixture_fraction(gas, f, st)
        D = f.thermal_conductivity / (f.density * f.cp_mass)
        chi = 2.0 * D * np.gradient(Z, f.grid) ** 2
        order = np.argsort(Z)
        chi_st = float(np.interp(st.Z_st, Z[order], chi[order]))
        C_st = float(np.interp(st.Z_st, Z[order], (w @ f.Y)[order]))
        return _Flame(f.to_array(), chi_st, float(np.max(f.T)), C_st)

    @staticmethod
    def _scale(f: ct.CounterflowDiffusionFlame, k: float) -> None:
        """Multiply the strain by k: the inlet fluxes and velocity profiles by k, Lambda by k^2."""
        x = (f.grid - f.grid[0]) / (f.grid[-1] - f.grid[0])
        f.fuel_inlet.mdot *= k
        f.oxidizer_inlet.mdot *= k
        f.flame.set_profile("velocity", x, (f.velocity * k).tolist())
        f.flame.set_profile("spreadRate", x, (f.spread_rate * k).tolist())
        f.flame.set_profile("Lambda", x, (f.L * k**2).tolist())

    def _burning(self, gas: ct.Solution, st: StreamStates, w: Array) -> tuple[ct.FlameBase, list[_Flame]]:
        f = self._flame(gas, st)
        f.solve(loglevel=0, auto=True)
        flames = [self._record(gas, f, st, w)]
        T_in = max(self.fuel.T, self.oxidizer.T)
        lit = T_in + 0.25 * (flames[0].T_max - T_in)
        while len(flames) < self.max_flames:
            saved = f.to_array()
            self._scale(f, self.strain_factor)
            try:
                f.solve(loglevel=0)
                ok = bool(np.max(f.T) > lit)
            except ct.CanteraError:
                ok = False
            if not ok:
                f.from_array(saved)
                break
            flames.append(self._record(gas, f, st, w))
            if flames[-2].T_max - flames[-1].T_max > 100.0:
                break
        f.two_point_control_enabled = True
        sign, dT = 1.0, 10.0
        while len(flames) < self.max_flames:
            saved = f.to_array()
            Tc = np.min(f.T) + 0.95 * (np.max(f.T) - np.min(f.T))
            f.set_left_control_point(Tc)
            f.set_right_control_point(Tc)
            f.left_control_point_temperature -= sign * dT
            f.right_control_point_temperature -= sign * dT
            try:
                f.solve(loglevel=0)
                flame = self._record(gas, f, st, w)
                ok = flame.C_st < flames[-1].C_st - 1e-7
            except ct.CanteraError:
                ok = False
            if ok:
                flames.append(flame)
                dT = min(1.3 * dT, 20.0)
            else:
                f.from_array(saved)
                dT /= 2.0
                if dT < 0.01:
                    if sign < 0:
                        break
                    sign, dT = -1.0, 5.0
        f.two_point_control_enabled = False
        return f, flames

    def _extinguished(
        self, gas: ct.Solution, st: StreamStates, w: Array, chi_range: tuple[float, float], lit: float
    ) -> list[_Flame]:
        """Flames from the streams mixed on the first flame's grid, strained from chi_range's start
        past its end in steps of 2 in chi_st; none may reach the temperature lit."""
        f = self._flame(gas, st)
        f.solve(loglevel=0, auto=True)
        Z = self.mixture_fraction(gas, f, st)
        x = (f.grid - f.grid[0]) / (f.grid[-1] - f.grid[0])
        h = (1.0 - Z) * st.h_oxidizer + Z * st.h_fuel
        Y = np.outer(st.Y_oxidizer, 1.0 - Z) + np.outer(st.Y_fuel, Z)
        T = np.empty(len(Z))
        for j in range(len(Z)):
            gas.HPY = h[j], self.pressure, Y[:, j]
            T[j] = gas.T
        f.flame.set_profile("T", x, T.tolist())
        for k, name in enumerate(gas.species_names):
            f.flame.set_profile(name, x, Y[k].tolist())
        f.solve(loglevel=0)
        first = self._record(gas, f, st, w)
        if first.chi_st > chi_range[0]:
            self._scale(f, 0.999 * chi_range[0] / first.chi_st)
            f.solve(loglevel=0)
            first = self._record(gas, f, st, w)
        flames = [first]
        while flames[-1].chi_st < chi_range[1]:
            self._scale(f, 2.0)
            f.solve(loglevel=0)
            flames.append(self._record(gas, f, st, w))
        if max(fl.T_max for fl in flames) > lit:
            raise ValueError("the streams mixed ignite: there is no extinguished branch to trace")
        return flames

    def _states(
        self, gas: ct.Solution, st: StreamStates, flames: list[_Flame], nodes: Array
    ) -> tuple[Array, Array]:
        f = ct.CounterflowDiffusionFlame(gas, width=self.width)
        T, Y = [], []
        for fl in flames:
            _restore(f, fl.saved)
            Tn, Yn = self.on_z(self.mixture_fraction(gas, f, st), f.T, f.Y, st, nodes)
            T.append(Tn)
            Y.append(Yn)
        return np.array(T), np.array(Y)

    def solve(
        self, gas: ct.Solution, mechanism: str, mechanism_sha256: str, store: Path | None = None
    ) -> StateSet:
        """The burning, unstable and extinguished flames mapped onto Z, labeled by chi_st and branch.

        A flame is burning up to the largest chi_st, unstable after it."""
        g = self.solution(gas)
        st = self.streams(g)
        w = weight_vector(g, default_progress_variable(g))
        f, upper = self._burning(g, st, w)
        ext = int(np.argmax([fl.chi_st for fl in upper]))
        chi = [fl.chi_st for fl in upper]
        T_in = max(self.fuel.T, self.oxidizer.T)
        lit = T_in + 0.25 * (upper[0].T_max - T_in)
        lower = self._extinguished(g, st, w, (min(chi), self.past_extinction * chi[ext]), lit)
        flames = upper + lower
        branch = [BURNING if i <= ext else UNSTABLE for i in range(len(upper))] + [EXTINGUISHED] * len(lower)
        nodes = z_grid(self.nodes, st.Z_st)
        T, Y = self._states(g, st, flames, nodes)
        self._traced.update(flame=f, flames=flames)
        return StateSet(
            mechanism,
            self.pressure,
            "Z",
            nodes,
            T,
            Y,
            {
                "chi_st": np.array([fl.chi_st for fl in flames]),
                "branch": np.array(branch, dtype=np.int64),
            },
            Streams(self.fuel, self.oxidizer, st),
            self.settings(mechanism_sha256),
            self.transport,
        )

    def off_table(self, gas: ct.Solution, states: StateSet) -> StateSet:
        """The burning flame strained halfway in ln(chi_st) across the widest step in peak temperature
        between neighbors on the burning branch."""
        if "flames" not in self._traced:
            raise ValueError("off_table needs the flames of this source's solve")
        g = self.solution(gas)
        st = self.streams(g)
        burning = np.flatnonzero(states.labels["branch"] == BURNING)
        peak = states.T[burning].max(axis=1)
        k = int(np.argmax(np.abs(np.diff(peak))))
        a, b = burning[k], burning[k + 1]
        chi = states.labels["chi_st"]
        f = self._flame(g, st)
        _restore(f, self._traced["flames"][a].saved)
        self._scale(f, float(np.sqrt(chi[b] / chi[a])))
        f.solve(loglevel=0)
        flame = self._record(g, f, st, weight_vector(g, default_progress_variable(g)))
        T, Y = self._states(g, st, [flame], states.nodes)
        return StateSet(
            states.mechanism,
            self.pressure,
            "Z",
            states.nodes,
            T,
            Y,
            {"chi_st": np.array([flame.chi_st]), "branch": np.array([BURNING], dtype=np.int64)},
            states.streams,
            states.settings,
            self.transport,
        )
