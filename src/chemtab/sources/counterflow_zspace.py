"""The "counterflow_zspace" source: the counterflow Z-space solver's S-curve as states on Z."""

from __future__ import annotations

import hashlib
import multiprocessing
import os
import time
from collections.abc import Iterator
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from typing import Any, ClassVar

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.config import ConfigError, Reader, count, heat_loss_levels
from chemtab.mechanism import Stream
from chemtab.progress import Clock, report
from chemtab.solvers.counterflow_zspace import (
    BRANCH_NAMES,
    BURNING,
    UNSTABLE,
    ContinuationSettings,
    ConvergenceError,
    CounterflowZspaceProblem,
    SCurve,
    s_curve,
    solve_fixed,
)
from chemtab.states import StateSet, Streams, join

Array = NDArray[np.float64]

SOLVER_VERSION = 1
"""The solver's version in the flamelet store's key: bumped by every change to the solver that alters
the states it solves, so that a store written before such a change is not reused."""


@dataclass(frozen=True)
class CounterflowZspaceSource:
    """The "counterflow_zspace" source: the steady flamelets of the whole S-curve, solved in
    mixture-fraction space by the counterflow Z-space solver.

    nodes: of the Z grid (z_grid); chi_start, past_extinction: s_curve's range; max_angle, max_dT:
    the continuation's (ContinuationSettings). heat_loss: the levels of heat loss, an S-curve
    each (CounterflowZspaceProblem), None for the adiabatic one alone; heat_loss_method: how a level
    lowers the enthalpy ("prescribed", the only one). Its states are the S-curves' flamelets on the
    whole Z grid, labeled by chi_st and branch, and heat_loss with levels, with negative mass
    fractions (Newton's round-off, about -1e-40) set to zero.
    """

    name: ClassVar[str] = "counterflow_zspace"
    stores: ClassVar[bool] = True
    any_pressure: ClassVar[bool] = True
    heat_losses: ClassVar[bool] = True
    fuel: Stream
    oxidizer: Stream
    pressure: float
    nodes: int = 201
    chi_start: float = 0.01
    past_extinction: float = 3.0
    max_angle: float = 0.1
    max_dT: float = 50.0
    heat_loss: tuple[float, ...] | None = None
    heat_loss_method: str = "prescribed"

    @classmethod
    def parse(cls, section: Reader, fuel: Stream, oxidizer: Stream) -> CounterflowZspaceSource:
        """The source from the [source] section of the input."""
        source = cls(
            fuel,
            oxidizer,
            section.number("pressure"),
            count(section, "nodes", 201, 11),
            section.number("chi_start", 0.01),
            section.number("past_extinction", 3.0),
            section.number("max_angle", 0.1),
            section.number("max_dT", 50.0),
            heat_loss_levels(section),
            section.get("heat_loss_method", str, "prescribed"),
        )
        if source.past_extinction <= 1.0:
            raise ConfigError("source.past_extinction must exceed 1")
        if source.heat_loss_method != "prescribed":
            raise ConfigError(
                f'source.heat_loss_method must be "prescribed", not {source.heat_loss_method!r}'
            )
        return source

    def levels(self) -> tuple[float, ...]:
        """The heat-loss levels solved: heat_loss, or the adiabatic one alone."""
        return self.heat_loss or (0.0,)

    def describe(self) -> str:
        """What the source solves, for the command's output."""
        return f"the S-curve on {self.nodes} nodes in Z"

    def problem(self, gas: ct.Solution, heat_loss: float = 0.0) -> CounterflowZspaceProblem:
        """The flamelet problem of these streams, pressure and nodes, at that heat loss."""
        return CounterflowZspaceProblem(
            gas, self.fuel, self.oxidizer, self.pressure, self.nodes, heat_loss=heat_loss
        )

    def continuation(self) -> ContinuationSettings:
        """The continuation's settings."""
        return ContinuationSettings(max_angle=self.max_angle, max_dT=self.max_dT)

    def settings(self, problem: CounterflowZspaceProblem, mechanism_sha256: str) -> dict[str, Any]:
        """Everything that determines the S-curve: the flamelet store's key."""
        settings = {
            "source": "counterflow_zspace",
            "solver_version": SOLVER_VERSION,
            "mechanism_sha256": mechanism_sha256,
            "cantera": ct.__version__,
            "fuel": {"X": dict(self.fuel.X), "T": self.fuel.T},
            "oxidizer": {"X": dict(self.oxidizer.X), "T": self.oxidizer.T},
            "pressure": self.pressure,
            "Z_sha256": hashlib.sha256(problem.Z.tobytes()).hexdigest(),
            "chi_start": self.chi_start,
            "past_extinction": self.past_extinction,
            "continuation": asdict(self.continuation()),
        }
        if problem.heat_loss != 0.0:
            settings["heat_loss"] = {"level": problem.heat_loss, "method": self.heat_loss_method}
        return settings

    def curve(
        self, gas: ct.Solution, mechanism_sha256: str = "", store: Path | None = None, heat_loss: float = 0.0
    ) -> SCurve:
        """The S-curve at that heat loss, from and to the flamelet store at that path if one is given."""
        from chemtab.store import FlameletStore

        problem = self.problem(gas, heat_loss)
        checkpoint = None
        if store is not None:
            checkpoint = FlameletStore(store).curve(self.settings(problem, mechanism_sha256))
        try:
            return s_curve(
                problem,
                chi_start=self.chi_start,
                past_extinction=self.past_extinction,
                settings=self.continuation(),
                checkpoint=checkpoint,
            )
        except ConvergenceError as e:
            if heat_loss == 0.0:
                raise
            raise ValueError(
                f"no flamelet at heat loss {heat_loss:g} and chi_st {self.chi_start:g} 1/s: {e}"
            ) from e

    def _states(self, curve: SCurve, mechanism: str, mechanism_sha256: str) -> StateSet:
        problem = curve.problem
        Y = np.array([physical(problem.op.full(p.Y)) for p in curve.points])
        return StateSet(
            mechanism,
            self.pressure,
            "Z",
            problem.Z.copy(),
            np.array(curve.T),
            Y,
            {
                "chi_st": np.array([p.chi_st for p in curve.points]),
                "branch": np.array([p.branch for p in curve.points], dtype=np.int64),
            },
            Streams(self.fuel, self.oxidizer, problem.streams),
            self.settings(problem, mechanism_sha256),
        )

    def solve(
        self, gas: ct.Solution, mechanism: str, mechanism_sha256: str, store: Path | None = None
    ) -> StateSet:
        """The S-curves' flamelets, labeled by chi_st and branch, and by heat_loss with levels."""
        sets = [
            self._states(self.curve(gas, mechanism_sha256, store, f), mechanism, mechanism_sha256)
            for f in self.levels()
        ]
        if self.heat_loss is None:
            return sets[0]
        return replace(join(sets, "heat_loss", self.levels()), settings=sets[0].settings)

    def _off_table(self, gas: ct.Solution, states: StateSet, heat_loss: float) -> StateSet:
        """The flamelet halfway in ln(chi_st) between every two neighbors on the burning branch of
        states at one heat loss, and on the unstable branch at the adiabatic level, each solved from
        their mean."""
        problem = self.problem(gas, heat_loss)
        branch, chi = states.labels["branch"], states.labels["chi_st"]
        tabulated = (BURNING,) if heat_loss else (BURNING, UNSTABLE)
        T, Y, lams, branches = [], [], [], []
        clock = Clock()
        pairs = [a for a in range(len(states) - 1) if branch[a] == branch[a + 1] and branch[a] in tabulated]
        jobs = [
            (
                0.5 * float(np.log(chi[a]) + np.log(chi[a + 1])),
                0.5 * (states.Y[a, 1:-1] + states.Y[a + 1, 1:-1]),
            )
            for a in pairs
        ]
        solved = _solve_each(self, gas, heat_loss, problem, jobs)
        for a, (lam, _), y in zip(pairs, jobs, solved, strict=True):
            T.append(problem.temperature(y))
            name = BRANCH_NAMES[int(branch[a])]
            report(
                "state",
                "off-table %s flamelet at chi_st %.4g 1/s, T_max %.1f K",
                name,
                np.exp(lam),
                float(np.max(T[-1])),
                stage="off-table",
                branch=name,
                chi_st=float(np.exp(lam)),
                T_max=float(np.max(T[-1])),
                heat_loss=heat_loss or None,
                elapsed=clock(),
            )
            Y.append(physical(problem.op.full(y)))
            lams.append(lam)
            branches.append(branch[a])
        labels = {"chi_st": np.exp(lams), "branch": np.array(branches, dtype=np.int64)}
        if self.heat_loss is not None:
            labels["heat_loss"] = np.full(len(lams), heat_loss)
        return replace(states, T=np.array(T), Y=np.array(Y), labels=labels)

    def off_table(self, gas: ct.Solution, states: StateSet) -> StateSet:
        """At every heat-loss level, the flamelets halfway between neighbors (_off_table); with levels,
        also those of the S-curve solved halfway across the widest interval between them."""
        extra = [
            self._off_table(gas, group, f)
            for f, group in zip(self.levels(), [g for _, g in states.split("heat_loss")], strict=True)
        ]
        if self.heat_loss is not None:
            k = int(np.argmax(np.diff(self.levels())))
            f = 0.5 * (self.levels()[k] + self.levels()[k + 1])
            middle = self._states(self.curve(gas, heat_loss=f), states.mechanism, "")
            extra.append(self._off_table(gas, middle, f))
        out = extra[0]
        for e in extra[1:]:
            out = replace(
                out,
                T=np.concatenate([out.T, e.T]),
                Y=np.concatenate([out.Y, e.Y]),
                labels={k: np.concatenate([out.labels[k], e.labels[k]]) for k in out.labels},
            )
        return out


def physical(Y: NDArray[np.float64]) -> NDArray[np.float64]:
    """Mass fractions (n, K) of a converged flamelet as a state: max(Y, 0), renormalized. The solver's
    are within its tolerance of that, slightly negative where nothing pushes them back up."""
    Y = np.maximum(Y, 0.0)
    return np.asarray(Y / Y.sum(axis=1, keepdims=True))


WORKERS = 4
"""The most processes that solve the off-table flamelets at once."""
SPAWN = 2.0
"""About the seconds a worker process takes to start (Python, NumPy and Cantera imported): the
off-table flamelets are solved in parallel only when the rest would take longer than that per worker."""

_problem: CounterflowZspaceProblem | None = None
_settings: ContinuationSettings | None = None


def _workers() -> int:
    affinity = getattr(os, "sched_getaffinity", None)
    cpus = len(affinity(0)) if affinity is not None else (os.cpu_count() or 1)
    return max(1, min(WORKERS, cpus))


def _start(source: CounterflowZspaceSource, mechanism: str, phase: str, heat_loss: float) -> None:
    global _problem, _settings
    _problem = source.problem(ct.Solution(mechanism, phase), heat_loss)
    _settings = source.continuation()


def _solve(job: tuple[float, Array]) -> Array:
    assert _problem is not None
    lam, guess = job
    y, _ = solve_fixed(_problem.op, guess, lam, _settings)
    return y


def _solve_each(
    source: CounterflowZspaceSource,
    gas: ct.Solution,
    heat_loss: float,
    problem: CounterflowZspaceProblem,
    jobs: list[tuple[float, Array]],
) -> Iterator[Array]:
    """Each job (lambda, guess) solved at fixed lambda (solve_fixed), in order: the first here, and
    the rest in up to WORKERS processes when they would take longer than starting them, each worker
    solving its own copy of the problem from the mechanism's file (not for a mechanism from a
    string). Every flamelet is solved from its own guess, so the result is the same either way."""
    if not jobs:
        return
    start = time.perf_counter()
    yield solve_fixed(problem.op, jobs[0][1], jobs[0][0], source.continuation())[0]
    took, rest, n = time.perf_counter() - start, jobs[1:], _workers()
    if n > 1 and len(rest) > n and took * len(rest) / n > SPAWN and not gas.source.startswith("<"):
        context = multiprocessing.get_context("spawn")
        initial = (source, gas.source, gas.name, heat_loss)
        with ProcessPoolExecutor(n, mp_context=context, initializer=_start, initargs=initial) as pool:
            yield from pool.map(_solve, rest)
        return
    for lam, guess in rest:
        yield solve_fixed(problem.op, guess, lam, source.continuation())[0]
