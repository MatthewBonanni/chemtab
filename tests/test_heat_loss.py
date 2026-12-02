"""The fpv-h model: S-curves at prescribed heat-loss levels, tabulated on an H_NORM axis."""

from __future__ import annotations

from pathlib import Path

import cantera as ct
import h5py
import numpy as np
import pytest

from chemtab import api, fpv
from chemtab.config import HEAT_LOSS, PRESETS, ConfigError, parse
from chemtab.io import mallard
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED

LEVELS = (0.0, 0.2, 0.4)
SMALL = PRESETS["h2-air"].replace("[source]\n", "[source]\nnodes = 31\n")
HEATED = SMALL.replace('model = "fpv"', 'model = "fpv-h"').replace(
    "[source]\n", f"[source]\nheat_loss = {list(LEVELS)}\n"
)


@pytest.fixture(scope="module")
def result() -> api.Result:
    return api.build(parse(HEATED))


def test_levels_hold_their_enthalpy(result: api.Result) -> None:
    """Every state of a level carries h_ad(Z) - f h_s(Z), with h_s the adiabatic equilibrium's
    sensible enthalpy; only the adiabatic level has an extinguished branch, and no state is colder
    than the mechanism's floor."""
    gas = ct.Solution("h2o2.yaml")
    source = parse(HEATED).source
    states = result.states
    h_ad = source.problem(gas).h
    h_s = source.problem(gas).sensible_enthalpy()
    assert sorted(set(states.labels["heat_loss"].tolist())) == list(LEVELS)
    for f, group in states.split("heat_loss"):
        h = fpv.enthalpy(gas, group)
        np.testing.assert_allclose(
            h, np.broadcast_to(h_ad - f * h_s, h.shape), atol=1e-6 * np.abs(h_ad).max()
        )
        assert (EXTINGUISHED in group.labels["branch"]) == (f == 0.0)
        if f > 0.0:
            assert np.min(group.T[:, 1:-1]) >= gas.min_temp
        assert np.count_nonzero(group.labels["branch"] == BURNING) >= 2


def test_table_on_an_enthalpy_axis(result: api.Result, tmp_path: Path) -> None:
    """The levels are the H_NORM nodes, 1 - f / f_max; each level's burning flamelets are looked up
    at their own enthalpy and not at the adiabatic one; the written table conforms to the format,
    which Mallard does not read yet."""
    table, states = result.table, result.states
    gas = ct.Solution("h2o2.yaml")
    assert list(table.axes) == ["Z", "SZ", "H_NORM", "LAMBDA"] and table.model == "fpv-h"
    np.testing.assert_allclose(table.axes["H_NORM"].nodes, 1 - np.array(LEVELS[::-1]) / LEVELS[-1], atol=1e-6)
    assert table.fields["C_MIN"].axes == ("Z", "SZ", "H_NORM")
    assert table.fields["H_MIN"].axes == ("Z", "SZ")
    adiabatic = fpv.enthalpy(gas, states.split("heat_loss")[0][1])[0]
    for _, group in states.split("heat_loss")[1:]:
        burning = np.flatnonzero(group.labels["branch"] == BURNING)
        hottest = burning[np.argmax(group.T[burning].max(axis=1))]
        C = group.progress(gas, table.progress_variable)[hottest]
        h = fpv.enthalpy(gas, group)[hottest]
        zeros = np.zeros_like(group.nodes)
        T = group.T[hottest]
        here = table.lookup("T0", group.nodes, zeros, C, H=h)
        there = table.lookup("T0", group.nodes, zeros, C, H=adiabatic)
        assert np.max(np.abs(here - T)) < 0.01 * T.max() < np.max(np.abs(there - T))
    assert result.off_table.passed
    path = tmp_path / "h.h5"
    mallard.write(table, path)
    assert mallard.check(path) == [] and mallard.unread(path) == ["the fpv-h model"]
    with pytest.raises(ValueError, match="enthalpy H"):
        table.lookup("T0", np.array([0.1]), np.array([0.0]), np.array([0.01]))


def test_off_table_at_every_level_and_between(monkeypatch: pytest.MonkeyPatch) -> None:
    """The off-table check looks up states of every level and of the S-curve solved halfway across
    the widest interval of levels. Levels 0.1 and 0.4 are too far apart: placing the grid again does
    not lower the error at 0.25, so the build stops after one more placement and says why."""
    checked: list[list[float]] = []
    off_table = api.off_table

    def spy(extra, gas, table, states=None):  # type: ignore[no-untyped-def]
        checked.append(sorted(set(extra.labels["heat_loss"].tolist())))
        return off_table(extra, gas, table, states)

    monkeypatch.setattr(api, "off_table", spy)
    result = api.build(parse(HEATED.replace(f"{list(LEVELS)}", "[0.0, 0.1, 0.4]")))
    assert checked[0] == pytest.approx([0.0, 0.1, 0.25, 0.4])
    assert not result.off_table.passed and result.off_table.labels["heat_loss"] == 0.25
    assert result.off_table.cause == "the heat-loss levels are too far apart" and len(checked) == 2


def test_checks_of_the_enthalpy_axis(result: api.Result, tmp_path: Path) -> None:
    path = tmp_path / "h.h5"
    mallard.write(result.table, path)
    with h5py.File(path, "a") as f:
        f["fields/H_MIN"][0, 0] = f["fields/H_MAX"][0, 0] + 1.0
    assert "H_MAX < H_MIN at some node" in mallard.check(path)
    mallard.write(result.table, path)
    with h5py.File(path, "a") as f:
        del f["fields/H_MAX"]
    assert "/fields/H_MAX is missing" in mallard.check(path)
    mallard.write(result.table, path)
    with h5py.File(path, "a") as f:
        f["axes/H_NORM"].attrs["transform"] = "identity"
    assert "/axes/H_NORM: transform must be 'bounds'" in mallard.check(path)
    mallard.write(result.table, path)
    with h5py.File(path, "a") as f:
        f.attrs["model"] = "fpv"
    assert "fpv axes must be Z, SZ, LAMBDA in this order, optionally after P" in mallard.check(path)


def test_heat_loss_input() -> None:
    assert parse(SMALL.replace('model = "fpv"', 'model = "fpv-h"')).source.heat_loss == HEAT_LOSS
    for levels in ("[0.0]", "[0.1, 0.2]", "[0.0, 0.3, 0.2]", "[0.0, 1.0]"):
        with pytest.raises(ConfigError, match="at least 2 increasing numbers from 0, below 1"):
            parse(HEATED.replace(f"{list(LEVELS)}", levels))
    with pytest.raises(ConfigError, match='needs table.model = "fpv-h"'):
        parse(HEATED.replace('model = "fpv-h"', 'model = "fpv"'))
    with pytest.raises(ConfigError, match="has no heat loss"):
        parse(
            SMALL.replace('model = "fpv"', 'model = "fpv-h"').replace(
                'type = "counterflow_zspace"', 'type = "counterflow_cantera"'
            )
        )
    with pytest.raises(ConfigError, match='must be "prescribed"'):
        parse(HEATED.replace("[source]\n", '[source]\nheat_loss_method = "radiative"\n'))


def test_defect_levels_keep_the_states_C_labels(result: api.Result) -> None:
    """A defect level's table takes its burning branch and the top of its unstable branch, along
    which C falls at every node; the deepest level leaves out the rest, whose C turns up on the rich
    side."""
    gas = ct.Solution("h2o2.yaml")
    kept = result.report.labels
    for f, group in result.states.split("heat_loss")[1:]:
        mine = kept["heat_loss"] == f
        burning = np.count_nonzero(group.labels["branch"] == BURNING)
        assert np.count_nonzero(kept["branch"][mine] == BURNING) == burning
        chosen = group.select(fpv.labeled_by_C(group, group.progress(gas, {"H2O": 1.0})))
        C = chosen.progress(gas, {"H2O": 1.0})
        Z_st = group.streams.Z_st
        burning_C = C[chosen.labels["branch"] == BURNING]
        top = burning_C[np.argmin([np.interp(Z_st, group.nodes, c) for c in burning_C])]
        unstable = C[chosen.labels["branch"] != BURNING]
        unstable = unstable[np.argsort([-np.interp(Z_st, group.nodes, c) for c in unstable])]
        assert np.all(np.diff(np.vstack([top, unstable])[:, 1:-1], axis=0) <= 0)
        assert np.count_nonzero(mine) == len(chosen)
    assert np.count_nonzero(kept["heat_loss"] == LEVELS[-1]) < np.count_nonzero(
        result.states.labels["heat_loss"] == LEVELS[-1]
    )
