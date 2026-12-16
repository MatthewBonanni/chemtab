"""Heat loss: S-curves at prescribed heat-loss levels, tabulated on the H_NORM axis of fpv."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import cantera as ct
import h5py
import numpy as np
import pytest

from chemtab import api, fpv
from chemtab.config import PRESETS, ConfigError, parse
from chemtab.io import mallard
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED

FIXTURE = Path(__file__).parent / "data" / "mallard" / "fixture_fpv_heat_loss.h5"
LEVELS = (0.0, 0.2, 0.4)
SMALL = PRESETS["h2-air"].replace("[source]\n", "[source]\nnodes = 31\n")
HEATED = SMALL.replace("[source]\n", f"[source]\nheat_loss = {list(LEVELS)}\n").replace(
    "[table]\n", "[table]\nmemory_limit = 0.5\n"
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
    at their own enthalpy and not at the adiabatic one; the off-table check passes, missing only where C
    folds back, at the deepest level (FPV_FOLD); the written table conforms to the format, which Mallard
    does not run yet."""
    table, states = result.table, result.states
    gas = ct.Solution("h2o2.yaml")
    assert list(table.axes) == ["Z", "SZ", "H_NORM", "LAMBDA"] and table.model == "fpv"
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
    off = result.off_table
    assert off.passed and off.labeled <= api.OFF_TABLE_TOLERANCE and off.cause == api.FPV_FOLD
    assert off.labels["heat_loss"] == LEVELS[-1] and off.adjustment > 0.0
    path = tmp_path / "h.h5"
    mallard.write(table, path)
    assert mallard.check(path) == [] and mallard.pending(path) == ["the heat-loss axis H_NORM"]
    with pytest.raises(ValueError, match="enthalpy H"):
        table.lookup("T0", np.array([0.1]), np.array([0.0]), np.array([0.01]))


def _layout(path: Path) -> tuple[str, list[tuple[str, ...]], dict[str, tuple[tuple[str, ...], str]]]:
    with h5py.File(path, "r") as f:
        names = [n.decode() if isinstance(n, bytes) else str(n) for n in f.attrs["axes"]]
        axes = [
            (n, *(str(f[f"axes/{n}"].attrs.get(k)) for k in ("units", "quantity", "transform", "of")))
            for n in names
        ]
        fields = {
            n: (
                tuple(a.decode() if isinstance(a, bytes) else str(a) for a in d.attrs["axes"]),
                str(d.attrs["units"]),
            )
            for n, d in f["fields"].items()
        }
        return str(f.attrs["model"]), axes, fields


def test_written_table_has_the_layout_of_mallards_heat_loss_fixture(
    result: api.Result, tmp_path: Path
) -> None:
    """The reader contract of mallard#1904, as its fixture holds it: the tag fpv, the axes Z, SZ,
    H_NORM, LAMBDA in this order with their units, quantity, transform and of, and each field of the
    fixture on the same axes in the same units (H_MIN, H_MAX on (Z, SZ); C_MIN, C_MAX on (Z, SZ,
    H_NORM))."""
    path = tmp_path / "h.h5"
    mallard.write(result.table, path)
    model, axes, fields = _layout(path)
    want_model, want_axes, want_fields = _layout(FIXTURE)
    assert model == want_model == "fpv" and axes == want_axes
    assert {n: fields[n] for n in want_fields if not n.startswith("Y_") or n in fields} == {
        n: v for n, v in want_fields.items() if not n.startswith("Y_") or n in fields
    }
    assert {"H_MIN", "C_MIN", "T0", "Y_H2O"} <= fields.keys()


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
        f.attrs["model"] = "fpv-h"
    assert any("'fpv-h' is retired" in p for p in mallard.check(path))
    mallard.write(result.table, path)
    with h5py.File(path, "a") as f:
        f.attrs["axes"] = np.array(["Z", "SZ", "LAMBDA", "H_NORM"], dtype=h5py.string_dtype())
    assert any("with heat loss Z, SZ, H_NORM, LAMBDA, in this order" in p for p in mallard.check(path))


def test_heat_loss_input() -> None:
    assert parse(SMALL).source.heat_loss is None and parse(HEATED).source.heat_loss == LEVELS
    with pytest.raises(
        ConfigError, match='"fpv-h" is retired: heat loss is table.model = "fpv" with source.heat_loss'
    ):
        parse(SMALL.replace('model = "fpv"', 'model = "fpv-h"'))
    for levels in ("[0.0]", "[0.1, 0.2]", "[0.0, 0.3, 0.2]", "[0.0, 1.0]"):
        with pytest.raises(ConfigError, match="at least 2 increasing numbers from 0, below 1"):
            parse(HEATED.replace(f"{list(LEVELS)}", levels))
    with pytest.raises(ConfigError, match="source.heat_loss: a counterflow_cantera source has no heat loss"):
        parse(HEATED.replace('type = "counterflow_zspace"', 'type = "counterflow_cantera"'))
    with pytest.raises(ConfigError, match='must be "prescribed"'):
        parse(HEATED.replace("[source]\n", '[source]\nheat_loss_method = "radiative"\n'))


def test_defect_levels_keep_every_flamelet(result: api.Result) -> None:
    """Every level's table keeps every flamelet of its S-curve, including those of the deepest level
    whose C turns up on the rich side."""
    kept = result.report.labels
    for f, group in result.states.split("heat_loss"):
        mine = kept["heat_loss"] == f
        own = kept["branch"][mine] != fpv.MIXING
        np.testing.assert_array_equal(np.sort(kept["chi_st"][mine][own]), np.sort(group.labels["chi_st"]))


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_enthalpy_bounds_keep_their_order_however_the_means_round(
    monkeypatch: pytest.MonkeyPatch, sign: float
) -> None:
    """H_MIN <= H_MAX at every node, where the levels coincide (Z = 0 and 1, S_Z = 1) too, when each
    profile's beta-PDF means are rounded differently, as matrix products may round on another
    machine."""
    integrate = fpv.integrate

    def rounded(fields: Any, *args: Any) -> dict[str, Any]:
        out = integrate(fields, *args)
        return {
            n: v * (1.0 + sign * 1e-15 * np.linspace(-1.0, 1.0, len(v)))[:, None, None]
            for n, v in out.items()
        }

    monkeypatch.setattr(fpv, "integrate", rounded)
    nodes = np.linspace(0.0, 1.0, 31)
    h_s = 4.0 * nodes * (1.0 - nodes)
    profiles = np.array([[-2e5 + 1e5 * nodes - f * 1e6 * h_s for f in LEVELS]])
    Z, SZ = np.linspace(0.0, 1.0, 21), np.array([0.0, 0.01, 0.5, 1.0])
    H_MAX, H_MIN, norm = fpv.enthalpy_bounds(profiles, nodes, Z, SZ)
    assert np.all(H_MIN <= H_MAX) and np.any(H_MIN == H_MAX)
    inside = H_MAX - H_MIN > 1e-9 * np.abs(H_MAX).max()
    np.testing.assert_allclose(norm[0, 1][inside[0]], 1.0 - LEVELS[1] / LEVELS[2], rtol=1e-9)
