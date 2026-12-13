"""The premixed_cantera source and the fpi model: the continuation in phi, the levels of progress,
the mixing outside the flammability limits, the column-wise off-table check and the table."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path
from typing import Any

import cantera as ct
import h5py
import numpy as np
import pytest

from chemtab import api, fpi, fpv
from chemtab.cli import main
from chemtab.config import PRESETS, ConfigError, parse
from chemtab.io import mallard
from chemtab.mechanism import equivalence_ratio, mixture_fraction
from chemtab.sources.premixed_cantera import LIMIT, PremixedCanteraSource, _Flame, progress, shared_levels
from chemtab.states import weight_vector

H2 = """
[mechanism]
file = "h2o2.yaml"
[streams.fuel]
X = { H2 = 1.0 }
T = 300.0
[streams.oxidizer]
X = { O2 = 0.21, N2 = 0.79 }
T = 300.0
[source]
type = "premixed_cantera"
pressure = 101325.0
phi_min = 0.6
phi_max = 1.2
phi_factor = 1.05
levels = 41
[table]
model = "fpi"
progress_variable = { H2O = 1.0 }
output = "h2_fpi.h5"
species = ["OH", "H2O"]
[table.grids.SZ]
nodes = 9
"""


@pytest.fixture(scope="module")
def result() -> api.Result:
    return api.build(parse(H2))


def test_phi_and_Z_are_one_map() -> None:
    Z_st = 0.0285
    for phi in (0.5, 1.0, 2.7):
        assert equivalence_ratio(np.array(mixture_fraction(phi, Z_st)), Z_st) == pytest.approx(phi)
    assert mixture_fraction(1.0, Z_st) == pytest.approx(Z_st)


def _fake(phi: float) -> _Flame:
    grid = np.linspace(0.0, 1.0, 5)
    return _Flame(None, phi, phi / 10.0, 1.0, 1e-3, grid, 300.0 + 1500.0 * grid, np.ones((1, 5)))


def test_the_continuation_stops_within_LIMIT_of_each_limit(monkeypatch: pytest.MonkeyPatch) -> None:
    """Flames that burn only for 0.63 <= phi <= 1.57: the continuation reaches each limit to within a
    factor LIMIT in phi, and every flame it keeps burns."""
    source = parse(H2).source
    source = replace(source, phi_min=0.2, phi_max=5.0)

    def flame(self: Any, gas: Any, st: Any, phi: float, saved: Any = None) -> float:
        return phi

    monkeypatch.setattr(PremixedCanteraSource, "_flame", flame)
    monkeypatch.setattr(
        PremixedCanteraSource,
        "_solve",
        lambda self, f, rise, phi, stage, clock, auto=False: 0.63 <= f <= 1.57,
    )
    monkeypatch.setattr(PremixedCanteraSource, "_record", lambda self, st, f, phi, w: _fake(phi))
    flames = source._flames(None, None, None)
    phi = np.array([fl.phi for fl in flames])
    assert np.all(np.diff(phi) > 0) and 1.0 in phi
    assert 0.63 <= phi[0] < 0.63 * LIMIT and 1.57 / LIMIT < phi[-1] <= 1.57


def test_the_continuation_stops_at_phi_min_and_phi_max(monkeypatch: pytest.MonkeyPatch) -> None:
    source = parse(H2).source
    monkeypatch.setattr(PremixedCanteraSource, "_flame", lambda self, gas, st, phi, saved=None: phi)
    monkeypatch.setattr(
        PremixedCanteraSource, "_solve", lambda self, f, rise, phi, stage, clock, auto=False: True
    )
    monkeypatch.setattr(PremixedCanteraSource, "_record", lambda self, st, f, phi, w: _fake(phi))
    phi = [fl.phi for fl in source._flames(None, None, None)]
    assert phi[0] == source.phi_min and phi[-1] == source.phi_max


def test_progress_keeps_every_part_of_a_flame_where_C_falls_back() -> None:
    C = np.array([0.0, 0.1, 0.3, 0.25, 0.4])
    s = progress(C)
    assert np.all(np.diff(s) > 0) and s[0] == 0.0 and s[-1] == 1.0
    np.testing.assert_allclose(progress(np.array([0.0, 0.1, 0.4])), [0.0, 0.25, 1.0])


def test_shared_levels_gather_where_T_rises_at_little_change_of_C() -> None:
    """A flame whose last tenth of progress holds half its rise in temperature gets the share of
    levels its arc length in (progress, T normalized) has there, a third; levels uniform in C would
    give it a tenth."""
    s = np.linspace(0.0, 1.0, 1001)
    T = 300.0 + np.where(s < 0.9, s / 0.9 * 900.0, 900.0 + (s - 0.9) / 0.1 * 900.0)
    flame = _Flame(None, 1.0, 0.03, 1.0, 1e-3, s, T, np.ones((1, len(s))))
    levels = shared_levels([flame], 101)
    assert levels[0] == 0.0 and levels[-1] == 1.0 and np.all(np.diff(levels) > 0)
    share = np.hypot(0.1, 0.5) / (np.hypot(0.9, 0.5) + np.hypot(0.1, 0.5))
    assert np.mean(levels > 0.9) == pytest.approx(share, abs=0.01)


def test_fpi_takes_only_premixed_flames_and_only_it_does() -> None:
    with pytest.raises(ConfigError, match="premixed"):
        parse(H2.replace('model = "fpi"', 'model = "fpv"'))
    with pytest.raises(ConfigError, match="premixed"):
        parse(PRESETS["h2-air"].replace('model = "fpv"', 'model = "fpi"'))


def test_the_flames_span_the_range_with_their_speed(result: api.Result) -> None:
    states = result.states
    phi, SL = states.columns["phi"], states.columns["SL"]
    assert phi[0] == pytest.approx(0.6) and phi[-1] == pytest.approx(1.2) and 1.0 in phi
    np.testing.assert_allclose(states.nodes, [mixture_fraction(p, states.streams.Z_st) for p in phi])
    assert np.all(SL > 0.5) and np.all(states.columns["DELTA_L"] > 0)
    assert states.T.shape == (41, len(phi))
    np.testing.assert_allclose(states.T[0], 300.0, atol=1.0)
    assert np.all(states.T[-1] > 1500.0)


def test_mixing_conserves_enthalpy_and_the_streams(result: api.Result) -> None:
    """Outside the limits each level is the limit flame's state mixed with the pure stream at constant
    enthalpy: at Z = 0 the oxidizer, at the lean limit the limit flame, Y and h linear between."""
    gas = ct.Solution("h2o2.yaml")
    states = result.states
    Z_lean = states.nodes[0]
    mixed = fpi.mixing(gas, states, np.array([0.0, 0.5 * Z_lean, 0.999999 * Z_lean, 1.0]))
    st = states.streams.states
    np.testing.assert_allclose(mixed.Y[:, 0], np.broadcast_to(st.Y_oxidizer, mixed.Y[:, 0].shape), atol=1e-12)
    np.testing.assert_allclose(mixed.T[:, 0], 300.0, atol=1e-6)
    np.testing.assert_allclose(mixed.T[:, 2], states.T[:, 0], rtol=1e-4)
    np.testing.assert_allclose(mixed.Y[:, 1], 0.5 * (mixed.Y[:, 0] + states.Y[:, 0]), atol=1e-12)
    h, h_limit = fpv.enthalpy(gas, mixed), fpv.enthalpy(gas, states)[:, 0]
    np.testing.assert_allclose(h[:, 1], 0.5 * (h[:, 0] + h_limit), rtol=1e-6, atol=1.0)
    np.testing.assert_allclose(mixed.Y[:, 3], np.broadcast_to(st.Y_fuel, mixed.Y[:, 3].shape), atol=1e-12)
    assert np.all(mixed.columns["branch"] == fpi.MIXING) and np.all(mixed.columns["SL"] == 0.0)
    with pytest.raises(ValueError, match="outside"):
        fpi.mixing(gas, states, states.nodes[:1])


def test_the_table_holds_every_flame_and_the_mixing(result: api.Result) -> None:
    """At S_Z = 0 the table looks up every level of every flame at its own (Z, C), and the mixing
    states between its nodes outside the limits, within the off-table tolerance; SL is the flames'
    at their Z and 0 outside the limits."""
    gas = ct.Solution("h2o2.yaml")
    table, states = result.table, result.states
    assert table.model == "fpi" and list(table.axes) == ["Z", "SZ", "LAMBDA"]
    assert table.model_data == {"flame": "free", "flammability": [states.nodes[0], states.nodes[-1]]}
    w = weight_vector(gas, table.progress_variable)
    for extra in (states, fpi.mixing_checks(gas, states)):
        C = extra.Y @ w
        Z = np.broadcast_to(extra.nodes, C.shape)
        T = table.lookup("T0", Z, np.zeros_like(C), C)
        assert np.max(np.abs(T - extra.T) / extra.T.max(axis=0)) < api.OFF_TABLE_TOLERANCE
    SL = table.fields["SL"]
    assert SL.axes == ("Z", "SZ") and table.fields["DELTA_L"].axes == ("Z", "SZ")
    Z_nodes = table.axes["Z"].nodes
    columns = result.report.columns
    np.testing.assert_allclose(SL.values[:, 0], np.interp(Z_nodes, columns["Z"], columns["SL"]), rtol=1e-9)
    assert set(states.columns["SL"]) <= set(columns["SL"])
    outside = (Z_nodes < states.nodes[0]) | (Z_nodes > states.nodes[-1])
    assert np.all(SL.values[outside, 0] == 0.0)
    assert result.report.columns["branch"][0] == fpi.MIXING
    assert set(result.report.columns["branch"]) == {fpi.FLAME, fpi.MIXING}


def test_the_off_table_check_passes_between_flames_and_levels(result: api.Result) -> None:
    off = result.off_table
    assert off.passed, off
    assert "progress" in off.labels and "Z" in off.labels


def test_a_missing_flame_fails_the_check_between_its_neighbors(result: api.Result) -> None:
    """Without every other flame, the table misses the flames it lost, which the column-wise check
    finds at their own Z and attributes to the flames' spacing in phi."""
    gas = ct.Solution("h2o2.yaml")
    states = result.states
    keep = np.arange(len(states.nodes)) % 4 == 0
    keep[-1] = True
    sparse = replace(
        states,
        nodes=states.nodes[keep],
        T=states.T[:, keep],
        Y=states.Y[:, keep],
        columns={k: v[keep] for k, v in states.columns.items()},
    )
    config = parse(H2)
    table, _ = fpi.build(gas, sparse, {"H2O": 1.0}, ["OH", "H2O"], api.provenance(config), tolerance=0.01)
    lost = replace(
        states,
        nodes=states.nodes[~keep],
        T=states.T[:, ~keep],
        Y=states.Y[:, ~keep],
        columns={k: v[~keep] for k, v in states.columns.items()},
    )
    off = api.off_table_columns(lost, gas, table)
    assert not off.within
    assert api._column_cause(off, sparse).startswith("the flames are too far apart")


def test_the_written_table_passes_the_check(result: api.Result, tmp_path: Path) -> None:
    path = tmp_path / "fpi.h5"
    mallard.write(result.table, path)
    assert mallard.check(path) == []
    assert mallard.unread(path) == ["the fpi model"]
    again = mallard.read(path)
    assert again.model == "fpi" and again.model_data == result.table.model_data
    with h5py.File(path, "r+") as f:
        f["model_data"].attrs["flammability"] = np.array([0.3, 0.1])
        f["model_data"].attrs["flame"] = "stirred"
    problems = mallard.check(path)
    assert any("flammability" in p for p in problems) and any("flame" in p for p in problems)


def test_run_reports_the_flames_and_that_mallard_does_not_read_fpi_yet(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    config = tmp_path / "fpi.toml"
    config.write_text(H2)
    assert main(["run", str(config), "-o", str(tmp_path / "fpi.h5")]) == 0
    out = capsys.readouterr().out
    assert "free flames, phi 0.6 to 1.2" in out and "flammability limits reached at phi = 0.6 and 1.2" in out
    assert "C adjusted to rise through each flame" in out
    assert "Mallard does not read yet" in out and "the fpi model" in out
