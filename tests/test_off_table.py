"""The off-table check: every gap between neighboring flamelets, and placement refined until it passes."""

from __future__ import annotations

from dataclasses import replace

import cantera as ct
import numpy as np
import pytest

from chemtab import api, fpv
from chemtab.config import PRESETS, parse
from chemtab.grids import Grid
from chemtab.solvers.counterflow_zspace import BURNING, UNSTABLE
from chemtab.states import StateSet

SMALL = PRESETS["h2-air"].replace("[source]\n", "[source]\nnodes = 31\n")


def test_a_flamelet_in_every_gap() -> None:
    """counterflow_zspace solves the flamelet halfway in ln(chi_st) between every two neighbors on the
    burning and the unstable branches."""
    config = parse(SMALL)
    gas = ct.Solution("h2o2.yaml")
    states = config.source.solve(gas, config.mechanism, "")
    extra = config.source.off_table(gas, states)
    branch, chi = states.labels["branch"], states.labels["chi_st"]
    pairs = [
        (a, a + 1)
        for a in range(len(states) - 1)
        if branch[a] == branch[a + 1] and branch[a] in (BURNING, UNSTABLE)
    ]
    assert len(extra) == len(pairs)
    for k, (a, b) in enumerate(pairs):
        assert extra.labels["branch"][k] == branch[a]
        assert extra.labels["chi_st"][k] == pytest.approx(np.sqrt(chi[a] * chi[b]), rel=1e-12)


def test_placement_refines_until_the_check_passes() -> None:
    """At a tolerance whose table misses some gap, the build places the grid again, tighter, until the
    worst gap is within the check's tolerance; with every axis fixed it cannot, and the check fails."""
    lines: list[str] = []
    loose = parse(SMALL.replace("tolerance = 1e-2", "tolerance = 5e-2"))
    result = api.build(loose, log=lines.append)
    assert any("placing again" in line for line in lines) and result.off_table.passed
    fixed = SMALL.replace(
        "[table]\n",
        "[table]\ngrids.Z = { nodes = 9 }\ngrids.SZ = { nodes = 5 }\ngrids.LAMBDA = { nodes = 9 }\n",
    )
    assert not api.build(parse(fixed)).off_table.passed


def test_the_check_measures_every_flamelet_at_its_own_C(monkeypatch: pytest.MonkeyPatch) -> None:
    """The check looks up every state the source returns: each flamelet of the whole S-curve, at its
    true C, which the table's adjustment may have moved, and the flamelets solved between every two
    neighbors on the burning and unstable branches."""
    checked: list[StateSet] = []
    off_table = api.off_table

    def spy(extra, gas, table, states=None):  # type: ignore[no-untyped-def]
        checked.append(extra)
        return off_table(extra, gas, table, states)

    monkeypatch.setattr(api, "off_table", spy)
    fixed = SMALL.replace(
        "[table]\n",
        "[table]\ngrids.Z = { nodes = 9 }\ngrids.SZ = { nodes = 5 }\ngrids.LAMBDA = { nodes = 9 }\n",
    )
    result = api.build(parse(fixed))
    states = result.states
    assert len(checked) == 1
    extra = checked[0]
    for i in range(len(states)):
        assert any(np.array_equal(extra.Y[k], states.Y[i]) for k in range(len(extra)))
    branch, chi = states.labels["branch"], states.labels["chi_st"]
    between = [
        np.sqrt(chi[a] * chi[a + 1])
        for a in range(len(states) - 1)
        if branch[a] == branch[a + 1] and branch[a] in (BURNING, UNSTABLE)
    ]
    assert len(extra) == len(states) + len(between)
    np.testing.assert_allclose(
        np.sort(extra.labels["chi_st"]), np.sort(np.concatenate([chi, between])), rtol=1e-12
    )


def test_a_moved_flamelet_fails_where_C_folds_back() -> None:
    """A flamelet whose C the adjustment moves, where another state of the S-curve shares its (Z, C)
    at another temperature, misses the table at its true C; the check says no grid fixes it."""
    gas = ct.Solution("h2o2.yaml")
    config = parse(SMALL)
    states = config.source.solve(gas, config.mechanism, "")
    k, n2 = gas.species_index("H2O"), gas.species_index("N2")
    unstable = np.flatnonzero(states.labels["branch"] == UNSTABLE)
    bad = unstable[len(unstable) // 2]
    Y = states.Y.copy()
    j = len(states.nodes) * 3 // 4
    rise = 0.5 * Y[bad, j, k]
    Y[bad, j, k] += rise
    Y[bad, j, n2] -= rise
    folded = replace(states, Y=Y)
    grids = {"Z": Grid("uniform", 31), "SZ": Grid("power", 3, {"exponent": 3.0})}
    grids["LAMBDA"] = Grid("uniform", 41)
    table, _ = fpv.build(gas, folded, {"H2O": 1.0}, ["OH"], api.provenance(config), grids=grids)
    check = api.off_table(folded.select(np.array([bad])), gas, table, folded)
    assert check.error > api.OFF_TABLE_TOLERANCE and check.labeled <= api.OFF_TABLE_TOLERANCE
    assert check.ambiguity > api.OFF_TABLE_TOLERANCE and check.adjustment > 0.0
