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
from chemtab.progress import Clock, report
from chemtab.solvers.counterflow_zspace.continuation import (
    BURNING,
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
FROZEN = 1.0
"""The temperature rise (K) over the mixing solution below which a flamelet is the frozen mixture."""
BELOW_TURN = 0.05
"""How far below a lower turning point, in ln(chi_st), s_curve looks for an extinguished flamelet."""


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


PHASE_BRANCHES = {"upper": ("burning", "unstable"), "lower": ("extinguished", "unstable")}
"""The branch of a point of each continuation by the parity of its turning points passed."""


def _continue(
    cont: ArclengthContinuation,
    checkpoint: Checkpoint | None,
    phase: str,
    start: Callable[[], tuple[Array, float]],
    clock: Clock,
    heat_loss: float,
    **kw: Any,
) -> ContinuationResult:
    saved = checkpoint.load(phase) if checkpoint else None
    if isinstance(saved, ContinuationResult):
        return saved

    def on_step(st: ContinuationState) -> None:
        if checkpoint:
            checkpoint.step(phase, st)
        p = st.points[-1]
        T_max = float(np.max(st.T)) if st.T is not None else float("nan")
        branch = PHASE_BRANCHES[phase][p.branch % 2]
        report(
            "state",
            "%s flamelet at chi_st %.4g 1/s, T_max %.1f K, %d iterations",
            branch,
            p.chi_st,
            T_max,
            p.newton_iterations,
            stage="S-curve",
            branch=branch,
            chi_st=p.chi_st,
            T_max=T_max,
            iterations=p.newton_iterations,
            heat_loss=heat_loss or None,
            elapsed=clock(),
        )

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
    down the unstable branch. Three things can end that:
    - the unstable branch passes below chi_start: the ignition turning point lies below it, and the
      extinguished branch is continued from the mixing solution at chi_start;
    - it turns at an ignition point above chi_start, as when a preheated stream autoignites at low
      strain: the extinguished branch is continued from the frozen mixture at past_extinction times
      the extinction chi_st down to that ignition point, and on, as unstable, back up to where the
      first continuation stopped (or to where both stall at an ignition point so close to the frozen
      mixture that the curve hardly turns). Below the ignition point only the burning branch exists.
      A lower turning point is the ignition point only if no extinguished flamelet cooler than it
      exists BELOW_TURN below it in ln(chi_st); otherwise the unstable branch folds back on itself
      there, and the continuation goes on through that turning point and the next;
    - the burning branch cools to the frozen mixture (within FROZEN of the mixing temperature)
      without turning: past the cusp where extinction and ignition merge, the S-curve is monotonic
      and every flamelet is burning (reason "monotonic").
    Either way the extinguished branch reaches past_extinction times the extinction chi_st.

    With a heat loss, no extinguished flamelet nor the mixing solution holds that enthalpy
    above the mechanism's least temperature (gas.min_temp): the S-curve is the burning branch and
    the unstable branch down to chi_start, to where a node falls below that temperature, or to the
    unstable branch's lower turning point, past which the continuation retraces it.

    With a checkpoint, each continuation is kept as it goes and resumed from where it stopped, and the
    S-curve is the same as without one.
    """
    clock = Clock()
    lam0 = float(np.log(chi_start))
    lam_max = float(np.log(chi_max))
    source = problem.source
    cont = ArclengthContinuation(problem.op, settings, source.temperature)
    floor = problem.gas.min_temp

    T_mix = problem.mixing_temperature()[1:-1] if problem.heat_loss == 0.0 else None

    def rise(Y: Array) -> float:
        assert T_mix is not None
        return float(np.max(source.temperature(Y) - T_mix))

    def mixed() -> Array:
        return np.array([problem.mixed(z) for z in problem.Z[1:-1]])

    ignition: dict[int, bool] = {}

    def at_ignition(p: Point) -> bool:
        if p.branch not in ignition:
            try:
                Y, _ = solve_fixed(problem.op, mixed(), p.lam - BELOW_TURN, settings)
                ignition[p.branch] = rise(Y) >= rise(p.Y)
            except ConvergenceError:
                ignition[p.branch] = True
        return ignition[p.branch]

    def past(p: Point) -> bool:
        if problem.heat_loss != 0.0:
            return p.branch > UNSTABLE or float(np.min(source.temperature(p.Y))) < floor
        if p.branch == BURNING:
            return p.lam > lam0 and rise(p.Y) < FROZEN
        return p.branch % 2 == 0 and at_ignition(p)

    def burning() -> tuple[Array, float]:
        return solve_fixed(problem.op, problem.equilibrium(), lam0, settings)[0], lam0

    result = _continue(
        cont, checkpoint, "upper", burning, clock, problem.heat_loss, lam_min=lam0, lam_max=lam_max, stop=past
    )
    points, rejected, reason = list(result.points), result.steps_rejected, result.reason
    lam_ext = max([lam0] + [p.lam for p in points if p.branch <= UNSTABLE])
    lam_end = min(lam_ext + float(np.log(past_extinction)), lam_max)
    if problem.heat_loss != 0.0:
        points = [
            p for p in points if p.branch <= UNSTABLE and float(np.min(source.temperature(p.Y))) >= floor
        ]
    elif reason == "stop condition" and points[-1].branch == BURNING:
        reason = "monotonic"
    elif reason == "stop condition" or (reason == "step size below ds_min" and points[-1].branch % 2 == 1):
        top = points[-1].branch - (reason == "stop condition")
        points = [
            Point(p.lam, p.Y, min(p.branch, UNSTABLE), p.newton_iterations) for p in points if p.branch <= top
        ]
        lam_turn, T_turn = points[-1].lam, source.temperature(points[-1].Y)

        def frozen() -> tuple[Array, float]:
            return solve_fixed(problem.op, mixed(), lam_end, settings)[0], lam_end

        lower = _continue(
            cont,
            checkpoint,
            "lower",
            frozen,
            clock,
            problem.heat_loss,
            lam_min=lam0 - 1.0,
            lam_max=lam_max,
            direction=-1.0,
            stop=lambda p: p.branch > BURNING and p.lam >= lam_turn,
        )
        last = lower.points[-1]
        met = abs(last.lam - lam_turn) < 0.05 and np.max(np.abs(source.temperature(last.Y) - T_turn)) < 1.0
        if not met and not any(p.branch > BURNING for p in lower.points):
            raise ConvergenceError(
                f"the extinguished branch from chi_st = {np.exp(lam_end):.4g} 1/s does not turn at the "
                f"ignition point near {np.exp(lam_turn):.4g} 1/s"
            )
        points += [
            Point(p.lam, p.Y, UNSTABLE if p.branch > BURNING else EXTINGUISHED, p.newton_iterations)
            for p in reversed(lower.points)
            if p.branch == BURNING or p.lam < lam_turn
        ]
        rejected += lower.steps_rejected
    else:
        points = [Point(p.lam, p.Y, min(p.branch, UNSTABLE), p.newton_iterations) for p in points]

        def extinguished() -> tuple[Array, float]:
            Y_low, _ = solve_fixed(problem.op, mixed(), lam0, settings)
            unstable = [p for p in points if p.branch == UNSTABLE]
            if unstable and rise(Y_low) >= rise(unstable[-1].Y):
                raise ConvergenceError(f"no extinguished flamelet at chi_st = {chi_start:g} 1/s")
            return Y_low, lam0

        lower = _continue(
            cont,
            checkpoint,
            "lower",
            extinguished,
            clock,
            problem.heat_loss,
            lam_min=lam0 - 1.0,
            lam_max=lam_end,
        )
        points += [Point(p.lam, p.Y, EXTINGUISHED + p.branch, p.newton_iterations) for p in lower.points]
        rejected += lower.steps_rejected
    T = [problem.temperature(p.Y) for p in points]
    return SCurve(problem, points, T, reason, rejected)
