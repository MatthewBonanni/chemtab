"""The Cantera counterflow source: its S-curve, and its table against the Z-space source's."""

from __future__ import annotations

from pathlib import Path

import cantera as ct
import numpy as np
import pytest

from chemtab import api
from chemtab.config import PRESETS, ConfigError, parse
from chemtab.io import mallard
from chemtab.progress import Clock
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED, UNSTABLE
from chemtab.sources.cantera import _restore
from chemtab.sources.counterflow_cantera import CounterflowCanteraSource
from chemtab.states import StateSet, weight_vector
from chemtab.table import Table

ZSPACE = PRESETS["h2-air"].replace("[source]\n", "[source]\nnodes = 101\n")
COUNTERFLOW = ZSPACE.replace('type = "counterflow_zspace" ', 'type = "counterflow_cantera"')


@pytest.fixture(scope="module")
def results() -> tuple[api.Result, api.Result]:
    return api.build(parse(ZSPACE)), api.build(parse(COUNTERFLOW))


def lookup_error(table: Table, states: StateSet) -> float:
    """The largest error of the table's T0 at the states' own Z and C, S_Z = 0, relative to each
    state's peak temperature."""
    w = weight_vector(ct.Solution("h2o2.yaml"), table.progress_variable)
    errors = []
    for T, Y in zip(states.T, states.Y, strict=True):
        looked_up = table.lookup("T0", states.nodes, np.zeros_like(states.nodes), Y @ w)
        errors.append(float(np.max(np.abs(looked_up - T)) / T.max()))
    return max(errors)


def test_counterflow_traces_all_three_branches(results: tuple[api.Result, api.Result]) -> None:
    zspace, counterflow = results
    states = counterflow.states
    chi_st, branch = states.labels["chi_st"], states.labels["branch"]
    assert {BURNING, UNSTABLE, EXTINGUISHED} == set(branch)
    chi_ext, _ = api.extinction(states)
    assert chi_ext == pytest.approx(api.extinction(zspace.states)[0], rel=0.02)
    burning, lower = chi_st[branch == BURNING], chi_st[branch == EXTINGUISHED]
    assert lower.min() <= burning.min() * (1 + 1e-9) and lower.max() >= 3.0 * chi_ext
    assert states.Y.min() >= 0.0
    np.testing.assert_allclose(states.T[branch == EXTINGUISHED], 300.0, atol=1e-6)


def test_the_streams_stay_at_the_inlets() -> None:
    """The domain widens to Peclet number PECLET at the first flame's inlet flux, so even the least
    strained flame keeps the streams at its inlets: the burning branch reaches low chi_st."""
    source = parse(COUNTERFLOW).source
    gas = source.solution(ct.Solution("h2o2.yaml"))
    st = source.streams(gas)
    assert source.domain(gas, st) == pytest.approx(0.397, rel=1e-2)
    f = source._flame(gas, st)
    f.solve(loglevel=0, auto=True)
    first = source._record(gas, f, st, weight_vector(gas, {"H2O": 1.0}))
    assert first.leak < 1e-6 and first.chi_st < 0.1


def test_the_two_sources_tables_agree(tmp_path: Path, results: tuple[api.Result, api.Result]) -> None:
    """Each table looks up the other source's burning and unstable flamelets, within the chi_st both
    cover, to within 1% of their peak temperature; the cantera table passes its own off-table check,
    whose worst state lies within the burning branch's chi_st."""
    zspace, counterflow = results
    reacting = counterflow.states.select(counterflow.states.labels["branch"] != EXTINGUISHED)
    assert lookup_error(zspace.table, reacting) < 0.01
    chi = reacting.labels["chi_st"]
    z = zspace.states
    inside = (z.labels["branch"] != EXTINGUISHED) & (z.labels["chi_st"] >= chi.min())
    assert lookup_error(counterflow.table, z.select(inside)) < 0.01
    off = counterflow.off_table
    assert off.passed
    chi = counterflow.states.labels["chi_st"][counterflow.states.labels["branch"] == BURNING]
    assert chi.min() < off.labels["chi_st"] < chi.max()
    mallard.write(counterflow.table, tmp_path / "cf.h5")
    assert mallard.check(tmp_path / "cf.h5") == []


def test_counterflow_input() -> None:
    config = parse(COUNTERFLOW.replace("[source]\n", "[source]\nstrain_factor = 2.0\nwidth = 0.05\n"))
    assert isinstance(config.source, CounterflowCanteraSource)
    assert (config.source.strain_factor, config.source.width, config.source.nodes) == (2.0, 0.05, 101)
    assert api.store_path(config, "t.h5") is None
    with pytest.raises(ConfigError, match="strain_factor"):
        parse(COUNTERFLOW.replace("[source]\n", "[source]\nstrain_factor = 1.0\n"))
    with pytest.raises(ConfigError, match="source.chi_start"):
        parse(COUNTERFLOW.replace("[source]\n", "[source]\nchi_start = 0.1\n"))


def test_differential_diffusion(tmp_path: Path, results: tuple[api.Result, api.Result]) -> None:
    """Mixture-averaged transport: the table records it and passes the format's checks, and the
    diluted hydrogen flame, its fuel's Lewis number well below 1, survives to a hotter extinction
    turning point, reached at a smaller chi_st than at unity Lewis number. On its rich side Y_H2O barely
    changes along the burning branch while T falls toward extinction, so C labels the slow flamelets
    only at some Z: the off-table check fails there and says no grid fixes it."""
    _, unity = results
    result = api.build(parse(COUNTERFLOW.replace("[source]\n", '[source]\ntransport = "mixture-averaged"\n')))
    assert result.table.transport == "mixture-averaged"
    mallard.write(result.table, tmp_path / "dd.h5")
    assert mallard.check(tmp_path / "dd.h5") == []
    off = result.off_table
    assert not off.within and off.labeled <= api.OFF_TABLE_TOLERANCE and off.cause == api.FPV_FOLD
    (chi, T), (chi_unity, T_unity) = api.extinction(result.states), api.extinction(unity.states)
    assert chi < 0.95 * chi_unity and T > T_unity + 40.0
    with pytest.raises(ConfigError, match="source.transport"):
        parse(COUNTERFLOW.replace("[source]\n", '[source]\ntransport = "unity-Lewis-number"\n'))


def test_off_table_flames_where_straining_puts_them_out(monkeypatch: pytest.MonkeyPatch) -> None:
    """Where straining a flame toward its neighbor puts it out, as near extinction, the off-table flame
    comes from two-point control instead, and burns between its neighbors."""
    source = parse(COUNTERFLOW).source
    assert isinstance(source, CounterflowCanteraSource)
    gas = ct.Solution("h2o2.yaml")
    states = source.solve(gas, "h2o2.yaml", "", None)
    scale = CounterflowCanteraSource._scale
    monkeypatch.setattr(CounterflowCanteraSource, "_scale", staticmethod(lambda f, k: scale(f, 1e3 * k)))
    extra = source.off_table(gas, states)
    T = states.T[states.labels["branch"] == BURNING].max(axis=1)
    peaks = extra.T.max(axis=1)
    assert np.all((np.minimum(T[:-1], T[1:]) - 1.0 <= peaks) & (peaks <= np.maximum(T[:-1], T[1:]) + 1.0))


def test_a_resized_flame_keeps_its_solution() -> None:
    """Cutting or widening the domain starts the new flame from the old one, not from Cantera's
    burning default guess: the streams mixed cold stay cold, as they do on the domain they came from.
    Widening reaches the new inlets on a grid growing from the old inlets' spacing, however fine."""
    source = parse(COUNTERFLOW).source
    assert isinstance(source, CounterflowCanteraSource)
    gas = source.solution(ct.Solution("h2o2.yaml"))
    st = source.streams(gas)
    edges = np.array([0.0, 1e-5, 0.25, 0.5, 0.75, 1.0 - 1e-5, 1.0])
    f = source._flame(gas, st, source.domain(gas, st) * edges)
    f.set_initial_guess()
    f.flame.set_profile("T", [0.0, 1.0], [300.0, 300.0])
    for k, name in enumerate(gas.species_names):
        f.flame.set_profile(name, [0.0, 1.0], [st.Y_fuel[k], st.Y_oxidizer[k]])
    f.solve(loglevel=0, refine_grid=False)
    assert np.max(f.T) < 301.0
    for width in (0.5 * f.grid[-1], 2.0 * f.grid[-1]):
        n = source._resize(gas, st, f, width)
        assert np.max(n.T) < 301.0 and len(n.grid) < 200 and n.grid[-1] == width


def test_a_widened_unstable_flame_stays_on_its_branch() -> None:
    """Widening the domain down the unstable branch keeps two-point control at the flame's control
    temperatures, so the widened flame is the same flame rather than one drifting off the branch."""
    source = parse(COUNTERFLOW).source
    assert isinstance(source, CounterflowCanteraSource)
    gas = source.solution(ct.Solution("h2o2.yaml"))
    st = source.streams(gas)
    f, flames = source._burning(gas, st, weight_vector(gas, {"H2O": 1.0}), Clock())
    unstable = flames[int(np.argmax([fl.chi_st for fl in flames])) + 5]
    _restore(f, unstable.saved)
    f.fuel_inlet.mdot, f.oxidizer_inlet.mdot = unstable.mdot
    f.two_point_control_enabled = True
    T_c = float(np.min(f.T) + 0.95 * (np.max(f.T) - np.min(f.T)))
    f.set_left_control_point(T_c)
    f.set_right_control_point(T_c)
    n = source._resize(gas, st, f, 2.0 * f.grid[-1])
    assert np.max(n.T) == pytest.approx(unstable.T_max, abs=1.0)
