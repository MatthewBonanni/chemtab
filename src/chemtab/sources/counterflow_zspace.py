"""The "counterflow_zspace" source: the counterflow Z-space solver's S-curve as states on Z."""

from __future__ import annotations

import hashlib
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, ClassVar, Protocol

import cantera as ct
import numpy as np
import scipy.sparse as sp
from numpy.typing import NDArray
from scipy.sparse.linalg import splu
from scipy.special import erfcinv

from chemtab.config import ConfigError, Reader, count
from chemtab.mechanism import Stream, stream_states
from chemtab.states import StateSet, Streams
from chemtab.solvers.counterflow_zspace import (
    BURNING,
    ContinuationSettings,
    CounterflowZspaceProblem,
    SCurve,
    s_curve,
    solve_fixed,
)

Array = NDArray[np.float64]


class CounterflowZspaceSource:
    """The "counterflow_zspace" source: the steady flamelets of the whole S-curve, solved in mixture-fraction space.

    nodes: of the Z grid (z_grid); chi_start, past_extinction: s_curve's range; max_angle, max_dT:
    the continuation's (ContinuationSettings). Its states are the S-curve's flamelets on the whole Z
    grid, labeled by chi_st and branch, with negative mass fractions (Newton's round-off, about
    -1e-40) set to zero.
    """

    name: ClassVar[str] = "counterflow_zspace"
    stores: ClassVar[bool] = True
    fuel: Stream
    oxidizer: Stream
    pressure: float
    nodes: int = 201
    chi_start: float = 0.01
    past_extinction: float = 3.0
    max_angle: float = 0.1
    max_dT: float = 50.0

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
        )
        if source.past_extinction <= 1.0:
            raise ConfigError("source.past_extinction must exceed 1")
        return source

    def describe(self) -> str:
        """What the source solves, for the command's output."""
        return f"the S-curve on {self.nodes} nodes in Z"

    def problem(self, gas: ct.Solution) -> CounterflowZspaceProblem:
        """The flamelet problem of these streams, pressure and nodes."""
        return CounterflowZspaceProblem(gas, self.fuel, self.oxidizer, self.pressure, self.nodes)

    def continuation(self) -> ContinuationSettings:
        """The continuation's settings."""
        return ContinuationSettings(max_angle=self.max_angle, max_dT=self.max_dT)

    def settings(self, problem: CounterflowZspaceProblem, mechanism_sha256: str) -> dict[str, Any]:
        """Everything that determines the S-curve: the flamelet store's key."""
        return {
            "source": "counterflow_zspace",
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

    def curve(self, gas: ct.Solution, mechanism_sha256: str = "", store: Path | None = None) -> SCurve:
        """The S-curve, from and to the flamelet store at that path if one is given."""
        from chemtab.store import FlameletStore

        problem = self.problem(gas)
        checkpoint = None
        if store is not None:
            checkpoint = FlameletStore(store).curve(self.settings(problem, mechanism_sha256))
        return s_curve(
            problem,
            chi_start=self.chi_start,
            past_extinction=self.past_extinction,
            settings=self.continuation(),
            checkpoint=checkpoint,
        )

    def solve(
        self, gas: ct.Solution, mechanism: str, mechanism_sha256: str, store: Path | None = None
    ) -> StateSet:
        """The S-curve's flamelets, labeled by chi_st and branch."""
        curve = self.curve(gas, mechanism_sha256, store)
        problem = curve.problem
        Y = np.array([np.maximum(problem.op.full(p.Y), 0.0) for p in curve.points])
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

    def off_table(self, gas: ct.Solution, states: StateSet) -> StateSet:
        """The burning flamelet halfway in ln(chi_st) across the widest step in peak temperature between
        neighbors on the burning branch."""
        problem = self.problem(gas)
        burning = np.flatnonzero(states.labels["branch"] == BURNING)
        peak = states.T[burning].max(axis=1)
        k = int(np.argmax(np.abs(np.diff(peak))))
        a, b = burning[k], burning[k + 1]
        lam = 0.5 * float(np.log(states.labels["chi_st"][a]) + np.log(states.labels["chi_st"][b]))
        Y, _ = solve_fixed(problem.op, states.Y[a, 1:-1], lam, self.continuation())
        return StateSet(
            states.mechanism,
            self.pressure,
            "Z",
            problem.Z.copy(),
            problem.temperature(Y)[None],
            np.maximum(problem.op.full(Y), 0.0)[None],
            {"chi_st": np.array([np.exp(lam)]), "branch": np.array([BURNING], dtype=np.int64)},
            states.streams,
            states.settings,
        )
