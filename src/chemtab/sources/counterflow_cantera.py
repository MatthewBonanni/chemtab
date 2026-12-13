"""The "counterflow_cantera" source: the S-curve of Cantera's counterflow diffusion flame.

It traces the burning branch by strain scaling, through extinction and down the unstable branch by
two-point control, and the extinguished branch, from the streams mixed, by strain scaling over the
same chi_st range and past extinction.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, ClassVar

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.config import ConfigError, Reader, count
from chemtab.mechanism import Stream, StreamStates
from chemtab.progress import Clock, report
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED, UNSTABLE, z_grid
from chemtab.sources.cantera import CanteraSource, _Flame, _restore
from chemtab.states import StateSet, Streams, default_progress_variable, onto_z, weight_vector

Array = NDArray[np.float64]


def _reported(flame: _Flame, stage: str, branch: str, clock: Clock) -> _Flame:
    """The flame, reported as solved."""
    report(
        "state",
        "%s flame at chi_st %.4g 1/s, T_max %.1f K",
        branch,
        flame.chi_st,
        flame.T_max,
        stage=stage,
        branch=branch,
        chi_st=flame.chi_st,
        T_max=flame.T_max,
        elapsed=clock(),
    )
    return flame


LEAK = 1e-3
"""The largest distance of Bilger's mixture fraction at an inlet from the stream's (0 or 1): a flame
whose stream diffuses out through its inlet is not one of these streams'."""

PECLET = 100.0
"""The least Peclet number mdot width / (rho D) of a flame's domain, with the largest rho D of the
streams' species in the source's transport model (lambda / c_p at unity Lewis number). The mixing
layer is about width / sqrt(Pe) thick: below Pe = 25 it reaches the inlets, and the streams diffuse
out through them (Z misses 0 or 1 by 1.5e-3 at Pe = 25 for diluted hydrogen in air, 1e-8 at
Pe = 100)."""

NARROW = 2.0
"""The domain follows the strain: along the burning branch it is cut back to Peclet number PECLET
whenever it is NARROW times wider, so that its grid stays fine where the flame is thin, and down
the unstable branch it is widened to NARROW times that width whenever its Peclet number falls below
PECLET."""

GROWTH = 2.0
"""The ratio of neighboring intervals of the grid by which a widened domain reaches its new inlets,
within the refine criteria's ratio 3: the stream there is uniform, and the grid at the old inlets
may be fine (a cut leaves the interval next to it as short as it falls)."""


def _outward(length: float, dx: float) -> Array:
    """Distances from an inlet, up to length, of a grid that starts at spacing dx and grows by
    GROWTH."""
    out = [dx]
    while out[-1] < length:
        out.append(out[-1] + dx * GROWTH ** len(out))
    return np.array(out[:-1])


@dataclass(frozen=True)
class CounterflowCanteraSource(CanteraSource):
    """The "counterflow_cantera" source: counterflow diffusion flames over the S-curve.

    width: the least domain (m), wider where Peclet number PECLET needs it (NARROW); mdot: the fuel
    inlet's mass flux (kg/(m^2 s)) of the first flame, the oxidizer's set for equal momentum;
    strain_factor: the inlet fluxes' factor per step of the burning branch; past_extinction: the
    extinguished branch reaches this multiple of the extinction chi_st; max_flames: of the burning
    and unstable branches. chi_st = 2 D |dZ/dx|^2 at Z_st, with
    D = lambda/(rho c_p).
    """

    name: ClassVar[str] = "counterflow_cantera"
    width: float = 0.1
    mdot: float = 0.01
    strain_factor: float = 1.4
    past_extinction: float = 3.0
    max_flames: int = 400
    _traced: dict[str, Any] = field(default_factory=dict, init=False, compare=False, repr=False)

    @classmethod
    def parse(cls, section: Reader, fuel: Stream, oxidizer: Stream) -> CounterflowCanteraSource:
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

    def domain(self, gas: ct.Solution, st: StreamStates, mdot: float | None = None) -> float:
        """The domain's width (m) at the fuel inlet's mass flux mdot (the first flame's by default):
        width, or wider for Peclet number PECLET."""
        rho_D = []
        for T, Y in ((self.fuel.T, st.Y_fuel), (self.oxidizer.T, st.Y_oxidizer)):
            gas.TPY = T, self.pressure, Y
            rho_D.append(gas.density * float(np.max(gas.mix_diff_coeffs_mass[Y > 0.0])))
        return max(self.width, PECLET * max(rho_D) / (mdot or self.mdot))

    def _flame(
        self, gas: ct.Solution, st: StreamStates, grid: Array | None = None
    ) -> ct.CounterflowDiffusionFlame:
        width = self.domain(gas, st)
        gas.TPY = self.fuel.T, self.pressure, st.Y_fuel
        rho_f = gas.density
        gas.TPY = self.oxidizer.T, self.pressure, st.Y_oxidizer
        rho_o = gas.density
        if grid is None:
            f = ct.CounterflowDiffusionFlame(gas, width=width)
        else:
            f = ct.CounterflowDiffusionFlame(gas, grid=grid)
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
        leak = max(float(np.min(Z)), 1.0 - float(np.max(Z)))
        mdot = (float(f.fuel_inlet.mdot), float(f.oxidizer_inlet.mdot))
        return _Flame(f.to_array(), mdot, chi_st, float(np.max(f.T)), C_st, leak)

    @staticmethod
    def _scale(f: ct.CounterflowDiffusionFlame, k: float) -> None:
        """Multiply the strain by k: the inlet fluxes and velocity profiles by k, Lambda by k^2."""
        x = (f.grid - f.grid[0]) / (f.grid[-1] - f.grid[0])
        f.fuel_inlet.mdot *= k
        f.oxidizer_inlet.mdot *= k
        f.flame.set_profile("velocity", x, (f.velocity * k).tolist())
        f.flame.set_profile("spreadRate", x, (f.spread_rate * k).tolist())
        f.flame.set_profile("Lambda", x, (f.L * k**2).tolist())

    def _resize(
        self, gas: ct.Solution, st: StreamStates, f: ct.CounterflowDiffusionFlame, width: float
    ) -> ct.CounterflowDiffusionFlame:
        """The flame on a domain of that width about its stagnation plane, each side scaled in
        proportion: cut from f, or extended by the inlets' state on a grid growing away from f's
        spacing there (GROWTH). The new inlets take the mass fluxes of the flow where they are; under
        two-point control the new flame keeps f's control temperatures."""
        x, u = f.grid, f.velocity
        k = int(np.flatnonzero(u <= 0.0)[0])
        x_s = x[k - 1] - u[k - 1] * (x[k] - x[k - 1]) / (u[k] - u[k - 1])
        r = width / x[-1]
        lo, hi = x_s * (1.0 - r), x_s + (x[-1] - x_s) * r
        left = x[0] - _outward(x[0] - lo, x[1] - x[0])[::-1]
        right = x[-1] + _outward(hi - x[-1], x[-1] - x[-2])
        inside = np.concatenate([left, x, right])
        cut = np.concatenate([[lo], inside[(inside > lo) & (inside < hi)], [hi]])
        grid = cut - lo
        grid[-1] = width
        n = self._flame(gas, st, grid)
        n.fuel_inlet.mdot = float(np.interp(lo, x, f.density * u))
        n.oxidizer_inlet.mdot = -float(np.interp(hi, x, f.density * u))
        position = (cut - lo) / (hi - lo)
        position[-1] = 1.0
        # Sim1D.solve replaces the profiles of a flame not yet initialized with its default guess.
        n.set_initial_guess()
        control = f.two_point_control_enabled
        n.two_point_control_enabled = control
        names = ["velocity", "spreadRate", "T", "Lambda", *gas.species_names, *(["Uo"] if control else [])]
        for name in names:
            n.flame.set_profile(name, position, np.interp(cut, x, f.flame.values(name)).tolist())
        if control:
            n.set_left_control_point(f.left_control_point_temperature)
            n.set_right_control_point(f.right_control_point_temperature)
        n.solve(loglevel=0)
        return n

    def _burning(
        self, gas: ct.Solution, st: StreamStates, w: Array, clock: Clock
    ) -> tuple[ct.FlameBase, list[_Flame]]:
        f: ct.CounterflowDiffusionFlame = self._flame(gas, st)
        f.solve(loglevel=0, auto=True)
        flames = [_reported(self._record(gas, f, st, w), "S-curve", "burning", clock)]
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
            flames.append(_reported(self._record(gas, f, st, w), "S-curve", "burning", clock))
            if flames[-2].T_max - flames[-1].T_max > 100.0:
                break
            width = self.domain(gas, st, float(f.fuel_inlet.mdot))
            if f.grid[-1] > NARROW * width:
                f = self._resize(gas, st, f, width)
        f.two_point_control_enabled = True
        sign, dT, turned = 1.0, 10.0, False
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
                turned = turned or flame.chi_st < flames[-1].chi_st
                flames.append(_reported(flame, "S-curve", "unstable" if turned else "burning", clock))
                dT = min(1.3 * dT, 20.0)
                width = self.domain(gas, st, float(f.fuel_inlet.mdot))
                if f.grid[-1] < width:
                    f = self._resize(gas, st, f, NARROW * width)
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
        self,
        gas: ct.Solution,
        st: StreamStates,
        w: Array,
        chi_range: tuple[float, float],
        lit: float,
        clock: Clock,
    ) -> list[_Flame]:
        """Flames from the streams mixed on the first flame's grid, strained from chi_range's start
        past its end in steps of 2 in chi_st; none may reach the temperature lit."""
        f: ct.CounterflowDiffusionFlame = self._flame(gas, st)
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
        flames = [_reported(first, "S-curve", "extinguished", clock)]
        while flames[-1].chi_st < chi_range[1]:
            self._scale(f, 2.0)
            f.solve(loglevel=0)
            flames.append(_reported(self._record(gas, f, st, w), "S-curve", "extinguished", clock))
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
            streams = Streams(self.fuel, self.oxidizer, st)
            Tn, Yn = onto_z(streams, self.mixture_fraction(gas, f, st), f.T, f.Y, nodes)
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
        clock = Clock()
        f, upper = self._burning(g, st, w, clock)
        ext = int(np.argmax([fl.chi_st for fl in upper]))
        chi = [fl.chi_st for fl in upper]
        T_in = max(self.fuel.T, self.oxidizer.T)
        lit = T_in + 0.25 * (upper[0].T_max - T_in)
        lower = self._extinguished(g, st, w, (min(chi), self.past_extinction * chi[ext]), lit, clock)
        flames = upper + lower
        leaks = [fl for fl in flames if fl.leak > LEAK]
        if leaks:
            raise RuntimeError(
                f"{len(leaks)} flames, the first at chi_st {leaks[0].chi_st:.4g} 1/s, miss the streams at "
                f"their inlets by up to {max(fl.leak for fl in leaks):.2g} in Z, more than {LEAK:g}"
            )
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

    def _between(
        self, gas: ct.Solution, st: StreamStates, start: _Flame, end: _Flame, k: float
    ) -> ct.CounterflowDiffusionFlame | None:
        """A burning flame between two neighbors, from the first (start): strained by k, or, where that
        puts it out near extinction, by two-point control from start with its control temperatures
        lowered by half the drop in peak temperature to the other (end), or from end with them raised
        by as much; None if neither peaks between them. The strained try solves a new flame object,
        since a failed solve leaves state that from_array does not reset; two-point control runs on
        the flame that traced the S-curve, whose control components are set up."""
        T_a, T_b = start.T_max, end.T_max
        f: ct.CounterflowDiffusionFlame = self._flame(gas, st)
        _restore(f, start.saved)
        f.fuel_inlet.mdot, f.oxidizer_inlet.mdot = start.mdot
        self._scale(f, k)
        try:
            f.solve(loglevel=0)
            if np.max(f.T) >= 0.5 * (T_a + T_b) - 200.0:
                return f
        except ct.CanteraError:
            pass
        for flame, shift in ((start, 0.5 * (T_b - T_a)), (end, 0.5 * (T_a - T_b))):
            f = self._traced["flame"]
            _restore(f, flame.saved)
            f.fuel_inlet.mdot, f.oxidizer_inlet.mdot = flame.mdot
            try:
                f.two_point_control_enabled = True
                Tc = float(np.min(f.T) + 0.95 * (np.max(f.T) - np.min(f.T)))
                f.set_left_control_point(Tc)
                f.set_right_control_point(Tc)
                f.left_control_point_temperature += shift
                f.right_control_point_temperature += shift
                f.solve(loglevel=0)
                f.two_point_control_enabled = False
                if min(T_a, T_b) <= np.max(f.T) <= max(T_a, T_b):
                    return f
            except ct.CanteraError:
                pass
        return None

    def off_table(self, gas: ct.Solution, states: StateSet) -> StateSet:
        """A burning flame between every two neighbors on the burning branch: the first's solution
        strained halfway to the other in ln(chi_st), or, where that puts it out, the flame two-point
        control finds halfway between their peak temperatures (_between)."""
        if "flames" not in self._traced:
            raise ValueError("off_table needs the flames of this source's solve")
        g = self.solution(gas)
        st = self.streams(g)
        burning = np.flatnonzero(states.labels["branch"] == BURNING)
        chi = states.labels["chi_st"]
        traced = self._traced["flames"]
        flames = []
        clock = Clock()
        for a, b in zip(burning[:-1], burning[1:], strict=True):
            f = self._between(g, st, traced[a], traced[b], float(np.sqrt(chi[b] / chi[a])))
            if f is None:
                raise ValueError(f"the off-table flame at chi_st {chi[a]:.4g} to {chi[b]:.4g} 1/s went out")
            flame = self._record(g, f, st, weight_vector(g, default_progress_variable(g)))
            flames.append(_reported(flame, "off-table", "burning", clock))
        T, Y = self._states(g, st, flames, states.nodes)
        return StateSet(
            states.mechanism,
            self.pressure,
            "Z",
            states.nodes,
            T,
            Y,
            {
                "chi_st": np.array([fl.chi_st for fl in flames]),
                "branch": np.full(len(flames), BURNING, dtype=np.int64),
            },
            states.streams,
            states.settings,
            self.transport,
        )
