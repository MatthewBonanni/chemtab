"""The flamelet problem of one mechanism, two streams and a pressure, and its whole S-curve: all three
branches, resumable through a Checkpoint."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Any, Protocol

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.mechanism import Stream, stream_states
from chemtab.solvers.counterflow_zspace.continuation import (
    EXTINGUISHED,
    UNSTABLE,
    ArclengthContinuation,
    ContinuationResult,
    ContinuationSettings,
    ContinuationState,
    Point,
    solve_fixed,
)
from chemtab.solvers.counterflow_zspace.equations import (
    CanteraSource,
    ConvergenceError,
    FlameletOperator,
    erfc_profile,
    z_grid,
)

Array = NDArray[np.float64]


class CounterflowZspaceProblem:
    """Streams, grid, chi(Z) shape and the flamelet operator for one mechanism and pressure.

    The specific enthalpy is h_ad(Z) - heat_loss h_s(Z): h_ad linear in Z, and h_s the sensible
    enthalpy of the adiabatic equilibrium, h_ad - h(T_mix, Y_eq) with T_mix the streams' mixed
    temperature. A heat loss of 1 would cool the equilibrium to T_mix at every Z.
    """

    def __init__(
        self,
        gas: ct.Solution,
        fuel: Stream,
        oxidizer: Stream,
        pressure: float,
        Z: Array | int = 101,
        profile: Callable[[Array, float], Array] = erfc_profile,
        heat_loss: float = 0.0,
    ):
        self.gas, self.P = gas, pressure
        self.fuel, self.oxidizer = fuel, oxidizer
        self.streams = stream_states(gas, fuel, oxidizer, pressure)
        self.Z_st = self.streams.Z_st
        self.Z = z_grid(Z, self.Z_st) if isinstance(Z, int) else np.asarray(Z, dtype=float)
        st = self.streams
        self.heat_loss = heat_loss
        self.h = (1 - self.Z) * st.h_oxidizer + self.Z * st.h_fuel
        if heat_loss != 0.0:
            self.h = self.h - heat_loss * self.sensible_enthalpy()
        self.source = CanteraSource(gas, self.h[1:-1], pressure)
        self.op = FlameletOperator(self.Z, profile(self.Z, self.Z_st), self.source, st.Y_oxidizer, st.Y_fuel)

    def mixed(self, z: float) -> Array:
        """Mass fractions of the unreacted mixture at mixture fraction z."""
        return np.asarray((1 - z) * self.streams.Y_oxidizer + z * self.streams.Y_fuel)

    def sensible_enthalpy(self) -> Array:
        """h_s on the whole grid (J/kg): the adiabatic equilibrium's enthalpy above that of its own
        composition at the streams' mixed temperature, 0 at the streams."""
        st = self.streams
        out = np.zeros(len(self.Z))
        for j, z in enumerate(self.Z[1:-1], start=1):
            h = (1 - z) * st.h_oxidizer + z * st.h_fuel
            self.gas.HPY = h, self.P, self.mixed(z)
            T_mix = self.gas.T
            self.gas.equilibrate("HP")
            self.gas.TPY = T_mix, self.P, self.gas.Y
            out[j] = h - self.gas.enthalpy_mass
        return out

    def equilibrium(self) -> Array:
        """Equilibrium mass fractions at constant h and P at the interior nodes; with a heat loss, from
        the adiabatic equilibrium, which holds the lower enthalpy where the mixture cannot."""
        Y = np.empty((self.op.n, self.gas.n_species))
        st = self.streams
        for j, z in enumerate(self.Z[1:-1]):
            self.gas.HPY = (1 - z) * st.h_oxidizer + z * st.h_fuel, self.P, self.mixed(z)
            self.gas.equilibrate("HP")
            if self.heat_loss != 0.0:
                self.gas.HPY = self.h[j + 1], self.P, self.gas.Y
                self.gas.equilibrate("HP")
            Y[j] = self.gas.Y
        return Y

    def mixing_temperature(self) -> Array:
        """Temperature of the unreacted mixture on the whole grid."""
        T = np.empty(len(self.Z))
        for j, z in enumerate(self.Z):
            self.gas.HPY = self.h[j], self.P, self.mixed(z)
            T[j] = self.gas.T
        return T

    def temperature(self, Y: Array) -> Array:
        """Temperature on the whole grid, boundaries included."""
        return np.concatenate([[self.oxidizer.T], self.source.temperature(Y), [self.fuel.T]])


class Checkpoint(Protocol):
    """Where s_curve keeps each continuation as it goes ("upper": burning and unstable branches,
    "lower": the extinguished branch), so that an interrupted S-curve resumes."""

    def load(self, phase: str) -> ContinuationState | ContinuationResult | None:
        """The phase's state after its last accepted step, its result if it finished, or None."""
        ...

    def step(self, phase: str, state: ContinuationState) -> None:
        """Keep the state after an accepted step."""
        ...

    def finish(self, phase: str, result: ContinuationResult) -> None:
        """Keep the phase's result."""
        ...


def _continue(
    cont: ArclengthContinuation,
    checkpoint: Checkpoint | None,
    phase: str,
    start: Callable[[], tuple[Array, float]],
    **kw: Any,
) -> ContinuationResult:
    saved = checkpoint.load(phase) if checkpoint else None
    if isinstance(saved, ContinuationResult):
        return saved
    on_step = (lambda st: checkpoint.step(phase, st)) if checkpoint else None
    if saved is None:
        Y0, lam0 = start()
        result = cont.run(Y0, lam0, on_step=on_step, **kw)
    else:
        result = cont.run(saved.points[0].Y, saved.points[0].lam, state=saved, on_step=on_step, **kw)
    if checkpoint:
        checkpoint.finish(phase, result)
    return result


@dataclass
class SCurve:
    """The flamelets of an S-curve, their temperatures on the whole grid, why the continuation of the
    burning and unstable branches stopped and the number of rejected steps.

    The points run along the burning branch (BURNING) to extinction, down the unstable branch
    (UNSTABLE), then along the extinguished branch (EXTINGUISHED) from low to high chi_st.
    """

    problem: CounterflowZspaceProblem = field(repr=False)
    points: list[Point]
    T: list[Array]
    reason: str
    steps_rejected: int

    def branch(self, b: int) -> list[Point]:
        """The points of one branch, in order."""
        return [p for p in self.points if p.branch == b]


def s_curve(
    problem: CounterflowZspaceProblem,
    *,
    chi_start: float = 1e-2,
    chi_max: float = 1e6,
    past_extinction: float = 3.0,
    settings: ContinuationSettings | None = None,
    checkpoint: Checkpoint | None = None,
) -> SCurve:
    """The whole S-curve: burning, unstable and extinguished branches over [chi_start, past extinction].

    The burning branch starts from equilibrium at chi_start and is continued through extinction and
    down the unstable branch. If the continuation passes an ignition turning point and carries on to
    past extinction, the points after it are the extinguished branch. Otherwise the extinguished
    branch is computed from the mixing solution at chi_start, and any turning points the unstable
    branch makes on its way back below chi_start stay part of the unstable branch. Either way the
    extinguished branch is continued up to past_extinction times the extinction chi_st.

    With a heat loss, no extinguished flamelet nor the mixing solution holds that enthalpy
    above the mechanism's least temperature (gas.min_temp): the S-curve is the burning branch and
    the unstable branch down to chi_start, to where a node falls below that temperature, or to the
    unstable branch's lower turning point, past which the continuation retraces it.

    With a checkpoint, each continuation is kept as it goes and resumed from where it stopped, and the
    S-curve is the same as without one.
    """
    lam0 = float(np.log(chi_start))
    lam_max = float(np.log(chi_max))
    source = problem.source
    cont = ArclengthContinuation(problem.op, settings, source.temperature)
    lam_ext = [lam0]
    floor = problem.gas.min_temp

    def past(p: Point) -> bool:
        if problem.heat_loss != 0.0 and (
            p.branch > UNSTABLE or float(np.min(source.temperature(p.Y))) < floor
        ):
            return True
        if p.branch <= UNSTABLE:
            lam_ext[0] = max(lam_ext[0], p.lam)
            return False
        return bool(p.lam > lam_ext[0] + np.log(past_extinction))

    def burning() -> tuple[Array, float]:
        return solve_fixed(problem.op, problem.equilibrium(), lam0, settings)[0], lam0

    result = _continue(cont, checkpoint, "upper", burning, lam_min=lam0, lam_max=lam_max, stop=past)
    points, rejected = list(result.points), result.steps_rejected
    if problem.heat_loss != 0.0:
        points = [
            p for p in points if p.branch <= UNSTABLE and float(np.min(source.temperature(p.Y))) >= floor
        ]
    elif result.reason != "stop condition":
        points = [Point(p.lam, p.Y, min(p.branch, UNSTABLE), p.newton_iterations) for p in points]
        lam_ext[0] = max([lam0] + [p.lam for p in result.points if p.branch <= UNSTABLE])

        def extinguished() -> tuple[Array, float]:
            mixed = np.array([problem.mixed(z) for z in problem.Z[1:-1]])
            Y_low, _ = solve_fixed(problem.op, mixed, lam0, settings)
            T_mix = problem.mixing_temperature()[1:-1]
            rise = float(np.max(source.temperature(Y_low) - T_mix))
            unstable = [p for p in points if p.branch == UNSTABLE]
            if unstable and rise >= float(np.max(source.temperature(unstable[-1].Y) - T_mix)):
                raise ConvergenceError(f"no extinguished flamelet at chi_st = {chi_start:g} 1/s")
            return Y_low, lam0

        lam_end = min(lam_ext[0] + float(np.log(past_extinction)), lam_max)
        lower = _continue(cont, checkpoint, "lower", extinguished, lam_min=lam0 - 1.0, lam_max=lam_end)
        points += [Point(p.lam, p.Y, EXTINGUISHED + p.branch, p.newton_iterations) for p in lower.points]
        rejected += lower.steps_rejected
    T = [problem.temperature(p.Y) for p in points]
    return SCurve(problem, points, T, result.reason, rejected)
