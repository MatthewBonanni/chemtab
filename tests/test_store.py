"""The flamelet store: an interrupted S-curve resumes to the same flamelets, and builds reuse it."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import cantera as ct
import h5py
import numpy as np
import pytest

from chemtab import api
from chemtab.config import PRESETS, parse
from chemtab.mechanism import Stream
from chemtab.solvers import counterflow_zspace as zspace
from chemtab.solvers.counterflow_zspace import CounterflowZspaceProblem, SCurve, s_curve, tracing
from chemtab.sources import counterflow_zspace as source
from chemtab.store import CurveCheckpoint, FlameletStore

AIR = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
H2_N2 = Stream({"H2": 0.5, "N2": 0.5}, 300.0)
SMALL = PRESETS["h2-air"].replace("[source]\n", "[source]\nnodes = 31\n")


def problem() -> CounterflowZspaceProblem:
    return CounterflowZspaceProblem(ct.Solution("h2o2.yaml"), H2_N2, AIR, 101325.0, 31)


def assert_same_curve(a: SCurve, b: SCurve) -> None:
    assert (a.reason, a.steps_rejected, len(a.points)) == (b.reason, b.steps_rejected, len(b.points))
    for p, q in zip(a.points, b.points, strict=True):
        assert (p.lam, p.branch, p.newton_iterations) == (q.lam, q.branch, q.newton_iterations)
        assert np.array_equal(p.Y, q.Y)


class Interrupted(Exception):
    pass


class Interrupting(CurveCheckpoint):
    """Stops the solve after every few accepted steps, as a killed run would."""

    def __init__(self, checkpoint: CurveCheckpoint, every: int):
        super().__init__(checkpoint.store, checkpoint.key, checkpoint.settings)
        self.every, self.steps = every, 0

    def step(self, phase: str, state: zspace.ContinuationState) -> None:
        super().step(phase, state)
        self.steps += 1
        if self.steps % self.every == 0:
            raise Interrupted


def no_solving(monkeypatch: pytest.MonkeyPatch, allowed: int = 0) -> None:
    """Refuse to solve flamelets beyond the allowed fixed-chi_st solves (the off-table flamelets')."""
    solve_fixed = zspace.solve_fixed

    def refuse(*args: object, **kwargs: object) -> None:
        raise AssertionError("solved a flamelet the store has")

    def fixed(*args: Any, **kwargs: Any) -> Any:
        nonlocal allowed
        allowed -= 1
        if allowed < 0:
            refuse()
        return solve_fixed(*args, **kwargs)

    monkeypatch.setattr(tracing, "solve_fixed", fixed)
    monkeypatch.setattr(source, "solve_fixed", fixed)
    monkeypatch.setattr(zspace.ArclengthContinuation, "corrector", refuse)


def test_interrupted_s_curve_resumes_to_the_same_flamelets(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    reference = s_curve(problem())
    checkpoint = FlameletStore(tmp_path / "f.h5").curve({"case": "h2"})
    interrupting = Interrupting(checkpoint, every=17)
    interruptions = 0
    while True:
        try:
            resumed = s_curve(problem(), checkpoint=interrupting)
            break
        except Interrupted:
            interruptions += 1
    assert interruptions >= 3
    assert_same_curve(resumed, reference)
    no_solving(monkeypatch)
    assert_same_curve(s_curve(problem(), checkpoint=checkpoint), reference)


def test_builds_reuse_the_store_and_table_options_keep_its_key(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    store = tmp_path / "f.h5"
    first = api.build(parse(SMALL), store)
    branch = first.states.labels["branch"]
    gaps = int(np.count_nonzero((branch[:-1] == branch[1:]) & (branch[:-1] <= zspace.UNSTABLE)))
    with monkeypatch.context() as m:
        no_solving(m, allowed=gaps)
        again = api.build(parse(SMALL), store)
    with monkeypatch.context() as m:
        no_solving(m, allowed=gaps)
        coarser = api.build(
            parse(SMALL.replace("[table]\n", "[table]\ngrids.LAMBDA = { nodes = 9 }\n")), store
        )
    for name, field in first.table.fields.items():
        assert np.array_equal(field.values, again.table.fields[name].values), name
    assert coarser.table.fields["T0"].values.size < first.table.fields["T0"].values.size
    api.build(parse(SMALL.replace("nodes = 31", "nodes = 31\nmax_dT = 100.0")), store)
    with h5py.File(store, "r") as f:
        assert len([k for k in f if isinstance(f[k], h5py.Group)]) == 2


def test_a_change_of_solver_version_changes_the_key(monkeypatch: pytest.MonkeyPatch) -> None:
    src = parse(SMALL).source
    gas = ct.Solution("h2o2.yaml")
    before = src.curve(gas, "sha", None).problem
    key = FlameletStore.curve
    old = key(FlameletStore.__new__(FlameletStore), src.settings(before, "sha")).key
    monkeypatch.setattr(source, "SOLVER_VERSION", source.SOLVER_VERSION + 1)
    assert key(FlameletStore.__new__(FlameletStore), src.settings(before, "sha")).key != old


def test_run_stores_next_to_the_table_unless_told_otherwise(tmp_path: Path) -> None:
    config = parse(SMALL)
    out = tmp_path / "h2.h5"
    assert api.store_path(config, out) == tmp_path / "h2.flamelets.h5"
    with_store = lambda value: parse(SMALL.replace("[source]\n", f"[source]\nstore = {value}\n"))  # noqa: E731
    assert api.store_path(with_store('"elsewhere.h5"'), out) == Path("elsewhere.h5")
    assert api.store_path(with_store("false"), out) is None
    api.run(config, out, store=False)
    assert not (tmp_path / "h2.flamelets.h5").exists()
