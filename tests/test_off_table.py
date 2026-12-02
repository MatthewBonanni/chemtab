"""The off-table check: every gap between neighboring flamelets, and placement refined until it passes."""

from __future__ import annotations

import cantera as ct
import numpy as np
import pytest
from numpy.typing import NDArray

from chemtab import api, fpv
from chemtab.config import PRESETS, parse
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


def test_the_check_measures_the_states_the_table_leaves_out(monkeypatch: pytest.MonkeyPatch) -> None:
    """Flamelets the table leaves out are states the source returns: the check looks up each of them,
    and the flamelets solved between every two neighbors of the whole S-curve, not only between those
    the table keeps. C labels a state left out nowhere, so no grid can fix its error."""
    labeled_by_C = fpv.labeled_by_C

    def lower_half_left_out(states: StateSet, C: NDArray[np.float64]) -> NDArray[np.int64]:
        kept = labeled_by_C(states, C)
        chi, branch = states.labels["chi_st"], states.labels["branch"]
        lower = (branch[kept] == UNSTABLE) & (chi[kept] <= np.median(chi[branch == UNSTABLE]))
        return np.asarray(kept[~lower], dtype=np.int64)

    checked: list[NDArray[np.float64]] = []
    off_table = api.off_table

    def spy(extra, gas, table, states=None):  # type: ignore[no-untyped-def]
        checked.append(extra.labels["chi_st"][extra.labels["branch"] == UNSTABLE])
        return off_table(extra, gas, table, states)

    monkeypatch.setattr(fpv, "labeled_by_C", lower_half_left_out)
    monkeypatch.setattr(api, "off_table", spy)
    fixed = SMALL.replace(
        "[table]\n",
        "[table]\ngrids.Z = { nodes = 9 }\ngrids.SZ = { nodes = 5 }\ngrids.LAMBDA = { nodes = 9 }\n",
    )
    result = api.build(parse(fixed))
    chi = result.states.labels["chi_st"][result.states.labels["branch"] == UNSTABLE]
    left_out = chi[chi <= np.median(chi)]
    between = np.sqrt(chi[1:] * chi[:-1])
    assert len(checked) == 1
    np.testing.assert_allclose(np.sort(checked[0]), np.sort(np.concatenate([between, left_out])), rtol=1e-12)
    states = result.states
    lower = (states.labels["branch"] == UNSTABLE) & (states.labels["chi_st"] <= np.median(chi))
    check = off_table(states.select(np.flatnonzero(lower)), ct.Solution("h2o2.yaml"), result.table, states)
    assert check.error > api.OFF_TABLE_TOLERANCE and check.labeled == 0.0
