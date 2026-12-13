"""The "premixed_cantera" source: Cantera's freely propagating premixed flames over the equivalence
ratio.

Each flame burns the streams mixed at one equivalence ratio phi, so at one mixture fraction Z. The
source continues in phi from the stoichiometric flame outward, lean and rich, each flame from the
last, until a flame fails to converge or stops burning: the flammability limits reached. Each flame
is resampled onto shared levels of its own progress, from its unburnt to its burnt end, so that
state k is level k of every flame, on the nodes of Z at the flames' Z.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, ClassVar

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.config import ConfigError, Reader, count
from chemtab.mechanism import Stream, StreamStates, mixture_fraction
from chemtab.progress import Clock, report
from chemtab.sources.cantera import CanteraSource, _restore
from chemtab.states import StateSet, Streams, default_progress_variable, weight_vector

Array = NDArray[np.float64]


LIMIT = 1.01
"""After a flame fails, the continuation in phi bisects between the last flame that burns and the
first that fails until they lie within this factor: each limit lies within 1% in phi of the last
flame that burns."""

LIT = 0.25
"""A flame burns when its burnt end is hotter than its unburnt one by at least this fraction of the
stoichiometric flame's rise."""


def progress(C: Array) -> Array:
    """A flame's progress at each grid point: the cumulative |dC| from its unburnt end, normalized to
    end at 1 at its burnt end. Where C rises monotonically it is C's normalized rise; where C falls
    back it keeps rising, so that every part of the flame has its own progress, and the table covers
    such a part by its adjustment of C."""
    s = np.concatenate([[0.0], np.cumsum(np.abs(np.diff(C)))])
    if s[-1] <= 0.0:
        raise ValueError("the flame's progress variable does not change")
    return np.asarray(s / s[-1])


SAMPLES = 2001


def shared_levels(flames: Sequence[_Flame], n: int) -> Array:
    """n levels of progress, from 0 to 1, shared by every flame: equally spaced in the flames' mean
    arc length in (progress, normalized temperature), so that they gather where the temperature
    changes at little change of C, as at a flame's burnt end, where levels equally spaced in C would
    miss most of the rise in temperature."""
    s = np.linspace(0.0, 1.0, SAMPLES)
    mean = np.zeros(SAMPLES)
    for fl in flames:
        theta = (fl.T - fl.T[0]) / (np.max(fl.T) - fl.T[0])
        arc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(fl.s), np.diff(theta)))])
        mean += np.interp(s, fl.s, arc / arc[-1])
    mean /= len(flames)
    levels = np.interp(np.linspace(0.0, 1.0, n), mean, s)
    levels[0], levels[-1] = 0.0, 1.0
    return np.asarray(levels)


@dataclass(frozen=True)
class _Flame:
    """One free flame: its saved solution, equivalence ratio and mixture fraction, laminar flame
    speed (m/s), thermal thickness (m), and on its grid its progress s, T and Y (K, n_grid)."""

    saved: Any
    phi: float
    Z: float
    SL: float
    delta: float
    s: Array
    T: Array
    Y: Array

    def at(self, levels: Array) -> tuple[Array, Array]:
        """T (n,) and Y (n, K), normalized, at the levels of progress, linear in the grid between
        its points (several points of one progress, where C does not change, are one)."""
        keep = np.concatenate([[True], np.diff(self.s) > 0.0])
        where = np.interp(levels, self.s[keep], np.flatnonzero(keep).astype(float))
        i = np.clip(np.floor(where).astype(np.intp), 0, len(self.s) - 2)
        t = where - i
        T = self.T[i] * (1.0 - t) + self.T[i + 1] * t
        Y = np.maximum((self.Y[:, i] * (1.0 - t) + self.Y[:, i + 1] * t).T, 0.0)
        return np.asarray(T), np.asarray(Y / Y.sum(axis=1, keepdims=True))


@dataclass(frozen=True)
class PremixedCanteraSource(CanteraSource):
    """The "premixed_cantera" source: free premixed flames over the equivalence ratio.

    width: the flame's domain (m); levels: the levels of progress each flame is resampled onto;
    phi_factor: the continuation's first step in phi, a factor; min_flame_speed (m/s): a flame
    slower than it counts as one that fails, since an adiabatic one-dimensional flame burns far past
    the observed limits, ever slower and thicker, where heat loss puts a real flame out; phi_min and
    phi_max: the range the continuation stops at even where flames still burn.
    """

    name: ClassVar[str] = "premixed_cantera"
    premixed: ClassVar[bool] = True
    width: float = 0.03
    levels: int = 101
    phi_factor: float = 1.05
    min_flame_speed: float = 0.05
    phi_min: float = 0.2
    phi_max: float = 5.0
    _traced: dict[str, Any] = field(default_factory=dict, init=False, compare=False, repr=False)

    @classmethod
    def parse(cls, section: Reader, fuel: Stream, oxidizer: Stream) -> PremixedCanteraSource:
        """The source from the [source] section of the input."""
        source = cls(
            fuel,
            oxidizer,
            section.number("pressure"),
            transport=section.get("transport", str, "unity-lewis"),
            width=section.number("width", 0.03),
            levels=count(section, "levels", 101, 3),
            phi_factor=section.number("phi_factor", 1.05),
            min_flame_speed=section.number("min_flame_speed", 0.05, positive=False),
            phi_min=section.number("phi_min", 0.2),
            phi_max=section.number("phi_max", 5.0),
        )
        if source.phi_factor <= LIMIT:
            raise ConfigError(f"source.phi_factor must exceed {LIMIT}")
        if not source.phi_min < 1.0 < source.phi_max:
            raise ConfigError("source.phi_min and source.phi_max must bracket 1")
        return source

    def describe(self) -> str:
        """What the source solves, for the command's output."""
        return f"free premixed flames over the equivalence ratio, at {self.levels} levels of progress,"

    def settings(self, mechanism_sha256: str) -> dict[str, Any]:
        """Everything that determines the flames."""
        return {
            "source": self.name,
            "flame": "free",
            "mechanism_sha256": mechanism_sha256,
            "cantera": ct.__version__,
            "fuel": {"X": dict(self.fuel.X), "T": self.fuel.T},
            "oxidizer": {"X": dict(self.oxidizer.X), "T": self.oxidizer.T},
            "pressure": self.pressure,
            "transport": self.transport,
            "width": self.width,
            "levels": self.levels,
            "phi_factor": self.phi_factor,
            "min_flame_speed": self.min_flame_speed,
            "phi_min": self.phi_min,
            "phi_max": self.phi_max,
        }

    def unburnt(self, gas: ct.Solution, st: StreamStates, phi: float) -> tuple[float, Array]:
        """The streams mixed at equivalence ratio phi, adiabatically: T (K) and Y."""
        Z = mixture_fraction(phi, st.Z_st)
        Y = (1.0 - Z) * st.Y_oxidizer + Z * st.Y_fuel
        gas.HPY = (1.0 - Z) * st.h_oxidizer + Z * st.h_fuel, self.pressure, Y
        return float(gas.T), Y

    def _flame(self, gas: ct.Solution, st: StreamStates, phi: float, saved: Any = None) -> ct.FreeFlame:
        """The flame at phi: the source's one flame object, made on the first call, with the saved
        solution restored into it. A new object for each flame solves from a restored solution
        orders of magnitude more slowly than the one the solution came from."""
        T, Y = self.unburnt(gas, st, phi)
        f = self._traced.get("flame")
        if f is None:
            gas.TPY = T, self.pressure, Y
            f = ct.FreeFlame(gas, width=self.width)
            f.set_refine_criteria(ratio=3, slope=0.05, curve=0.1, prune=0.02)
            f.P = self.pressure
            self._traced["flame"] = f
        if saved is not None:
            _restore(f, saved)
        f.inlet.T, f.inlet.Y = T, Y
        return f

    def _record(self, st: StreamStates, f: ct.FreeFlame, phi: float, w: Array) -> _Flame:
        delta = float((f.T[-1] - f.T[0]) / np.max(np.gradient(f.T, f.grid)))
        Z = mixture_fraction(phi, st.Z_st)
        s = progress(w @ f.Y)
        return _Flame(f.to_array(), phi, Z, float(f.velocity[0]), delta, s, f.T.copy(), f.Y.copy())

    def _solve(
        self, f: ct.FreeFlame, rise: float | None, phi: float, stage: str, clock: Clock, auto: bool = False
    ) -> bool:
        """Whether the flame converges and burns: at least min_flame_speed fast (any speed when rise
        is None), its burnt end at least LIT times rise hotter than its unburnt one."""
        try:
            f.solve(loglevel=0, refine_grid=True, auto=auto)
        except ct.CanteraError:
            report(
                "state",
                "flame at phi %.4g failed to converge",
                phi,
                stage=stage,
                phi=phi,
                burns=False,
                elapsed=clock(),
            )
            return False
        lift = float(f.T[-1] - f.T[0])
        speed = float(f.velocity[0])
        if rise is None:
            ok = speed > 0.0 and lift > 0.0
        else:
            ok = speed >= self.min_flame_speed and lift > LIT * rise
        report(
            "state",
            "flame at phi %.4g %s: S_L = %.4g m/s, T_b = %.0f K",
            phi,
            "burns" if ok else "rejected",
            speed,
            float(f.T[-1]),
            stage=stage,
            phi=phi,
            SL=speed,
            T_max=float(np.max(f.T)),
            burns=bool(ok),
            elapsed=clock(),
        )
        return bool(ok)

    def _flames(self, gas: ct.Solution, st: StreamStates, w: Array) -> list[_Flame]:
        """The flames from phi = 1 outward each way, in phi steps of phi_factor until one fails,
        then by bisection in ln phi between the last flame that burns and the first that fails,
        until they lie within LIMIT of each other; or until phi reaches phi_min or phi_max."""
        clock = Clock()
        f = self._flame(gas, st, 1.0)
        if not self._solve(f, None, 1.0, "flames", clock, auto=True):
            raise RuntimeError("the stoichiometric free flame does not converge")
        first = self._record(st, f, 1.0, w)
        rise = float(first.T[-1] - first.T[0])
        flames = [first]
        for bound in (self.phi_min, self.phi_max):
            last, step, failed = first, np.log(self.phi_factor), None
            while last.phi != bound:
                if failed is not None:
                    gap = abs(np.log(failed / last.phi))
                    if gap <= np.log(LIMIT):
                        break
                    step = 0.5 * gap
                phi = float(np.exp(np.log(last.phi) + np.sign(np.log(bound)) * step))
                phi = max(phi, bound) if bound < 1.0 else min(phi, bound)
                f = self._flame(gas, st, phi, last.saved)
                if self._solve(f, rise, phi, "flames", clock):
                    last = self._record(st, f, phi, w)
                    flames.append(last)
                else:
                    failed = phi
        return sorted(flames, key=lambda fl: fl.phi)

    def _states(
        self, st: StreamStates, flames: list[_Flame], levels: Array, mechanism: str, sha: str
    ) -> StateSet:
        T, Y = zip(*(fl.at(levels) for fl in flames), strict=True)
        return StateSet(
            mechanism,
            self.pressure,
            "Z",
            np.array([fl.Z for fl in flames]),
            np.stack(T, axis=1),
            np.stack(Y, axis=1),
            {"progress": levels},
            Streams(self.fuel, self.oxidizer, st),
            self.settings(sha),
            self.transport,
            {
                "phi": np.array([fl.phi for fl in flames]),
                "SL": np.array([fl.SL for fl in flames]),
                "DELTA_L": np.array([fl.delta for fl in flames]),
            },
        )

    def solve(
        self, gas: ct.Solution, mechanism: str, mechanism_sha256: str, store: Path | None = None
    ) -> StateSet:
        """The flames between the flammability limits reached, each a node in Z; state k is level k
        of every flame's progress (shared_levels), labeled progress, and each node is labeled by its
        flame's phi, laminar flame speed SL (m/s) and thermal thickness DELTA_L (m)."""
        self._traced.clear()
        g = self.solution(gas)
        st = self.streams(g)
        w = weight_vector(g, default_progress_variable(g))
        flames = self._flames(g, st, w)
        if len(flames) < 2:
            raise RuntimeError("only the stoichiometric free flame converges: no flammable range")
        levels = shared_levels(flames, self.levels)
        self._traced.update(flames=flames, levels=levels, sha=mechanism_sha256, gas=g)
        return self._states(st, flames, levels, mechanism, mechanism_sha256)

    def off_table(self, gas: ct.Solution, states: StateSet) -> StateSet:
        """What the table never saw, on a column-wise StateSet: a flame at the geometric mean of the
        equivalence ratios of every two neighbors, from the leaner one's solution, each a node at its
        own Z between theirs, and every flame at the levels of progress halfway between the table's,
        the solved ones there too; labeled progress and phi."""
        if "flames" not in self._traced:
            raise ValueError("off_table needs the flames of this source's solve")
        g = self._traced["gas"]
        st = self.streams(g)
        w = weight_vector(g, default_progress_variable(g))
        traced: list[_Flame] = self._traced["flames"]
        flames = list(traced)
        clock = Clock()
        for a, b in zip(traced[:-1], traced[1:], strict=True):
            phi = float(np.sqrt(a.phi * b.phi))
            f = self._flame(g, st, phi, a.saved)
            if not self._solve(f, None, phi, "off-table", clock):
                f = self._flame(g, st, phi, b.saved)
                if not self._solve(f, None, phi, "off-table", clock):
                    raise ValueError(f"the off-table flame at phi = {phi:.4g} does not converge")
            flames.append(self._record(st, f, phi, w))
        flames.sort(key=lambda fl: fl.phi)
        levels = self._traced["levels"]
        between = np.sort(np.concatenate([levels, 0.5 * (levels[1:] + levels[:-1])]))
        return self._states(st, flames, between, states.mechanism, self._traced["sha"])
