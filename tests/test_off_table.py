"""The off-table check: every gap between neighboring flamelets, and placement refined until it passes."""

from __future__ import annotations

import cantera as ct
import numpy as np
import pytest

from chemtab import api
from chemtab.config import PRESETS, parse
from chemtab.solvers.counterflow_zspace import BURNING, UNSTABLE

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
