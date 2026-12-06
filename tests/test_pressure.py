"""A pressure axis P: flamelets solved at each pressure, tabulated on shared Z, SZ and LAMBDA nodes."""

from __future__ import annotations

from pathlib import Path

import cantera as ct
import h5py
import numpy as np
import pytest

from chemtab import api
from chemtab.config import PRESETS, ConfigError, parse
from chemtab.io import mallard
from chemtab.manifold import state_fields
from chemtab.solvers.counterflow_zspace import BURNING

PRESSURES = (70000.0, 140000.0)
SMALL = PRESETS["h2-air"].replace("[source]\n", "[source]\nnodes = 31\n")
MULTI = SMALL.replace("pressure = 101325.0", f"pressure = {list(PRESSURES)}")


@pytest.fixture(scope="module")
def result() -> api.Result:
    return api.build(parse(MULTI))


def test_table_on_a_pressure_axis(result: api.Result, tmp_path: Path) -> None:
    """Each pressure's slice tabulates that pressure's flamelets (the source term, unlike T at given
    Z and C, depends strongly on pressure), and the table, written, conforms to
    the format with P first and no root pressure, which Mallard does not read yet."""
    table, states = result.table, result.states
    gas = ct.Solution("h2o2.yaml")
    assert list(table.axes) == ["P", "Z", "SZ", "LAMBDA"] and table.pressure is None
    np.testing.assert_array_equal(table.axes["P"].nodes, PRESSURES)
    assert table.fields["C_MIN"].axes == ("P", "Z", "SZ")
    for p, group in states.pressures():
        burning = np.flatnonzero(group.labels["branch"] == BURNING)
        hottest = burning[np.argmax(group.T[burning].max(axis=1))]
        C = group.progress(gas, table.progress_variable)[hottest]
        exact = state_fields(
            gas,
            group.T[hottest : hottest + 1],
            group.Y[hottest : hottest + 1],
            p,
            table.progress_variable,
            table.species,
        )["OMEGA_C"][0]
        zeros = np.zeros_like(group.nodes)
        here = table.lookup("OMEGA_C", group.nodes, zeros, C, p)
        other = table.lookup("OMEGA_C", group.nodes, zeros, C, sum(PRESSURES) - p)
        scale = np.max(np.abs(exact))
        assert np.max(np.abs(here - exact)) < 0.01 * scale and np.max(np.abs(other - exact)) > 0.2 * scale
    assert result.off_table.passed
    path = tmp_path / "p.h5"
    mallard.write(table, path)
    assert mallard.check(path) == [] and mallard.unread(path) == ["a pressure axis P"]
    with h5py.File(path, "r") as f:
        assert "pressure" not in f.attrs
    assert mallard.read(path).pressure is None


def test_off_table_between_pressures(monkeypatch: pytest.MonkeyPatch) -> None:
    """The off-table check also solves at the geometric mean of the widest interval of P, and measures
    the ambiguity of C there against that pressure's own S-curve, as at the table's pressures, so a
    fold of C is told apart there too (#81)."""
    checked: list[tuple[float, api.OffTable]] = []
    off_table = api.off_table

    def spy(extra, gas, table, states=None):  # type: ignore[no-untyped-def]
        check = off_table(extra, gas, table, states)
        checked.append((extra.pressure, check))
        return check

    monkeypatch.setattr(api, "off_table", spy)
    api.build(parse(MULTI.replace(f"{list(PRESSURES)}", "[50000.0, 60000.0, 200000.0]")))
    pressures = [p for p, _ in checked[:4]]
    assert pressures == pytest.approx([50000.0, 60000.0, 200000.0, np.sqrt(60000.0 * 200000.0)])
    assert all(check.bound > 0.0 for _, check in checked[:4])


def test_checks_of_the_axis(result: api.Result, tmp_path: Path) -> None:
    path = tmp_path / "p.h5"
    mallard.write(result.table, path)
    with h5py.File(path, "a") as f:
        f.attrs["pressure"] = 101325.0
        f["axes/P"].attrs["transform"] = "identity"
    assert mallard.check(path) == [
        "root attribute pressure must be absent on a P axis",
        "/axes/P: transform must be 'log'",
    ]


@pytest.mark.parametrize(
    ("pressure", "match"),
    [("[200000.0, 50000.0]", "increasing"), ("[101325.0]", "at least 2"), ("[0.0, 1.0]", "positive")],
)
def test_pressure_input(pressure: str, match: str) -> None:
    with pytest.raises(ConfigError, match=match):
        parse(SMALL.replace("pressure = 101325.0", f"pressure = {pressure}"))
    text = SMALL.replace('type = "counterflow_zspace"', 'type = "precomputed"\nformat = "csv"\npath = "x"')
    with pytest.raises(ConfigError, match="takes one pressure"):
        parse(text.replace("pressure = 101325.0", "pressure = [1.0, 2.0]"))
