"""Beta-PDF integration, the LAMBDA remap, Mallard's table writer and the independent check."""

from __future__ import annotations

import logging
import shutil
import tracemalloc
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path

import cantera as ct
import h5py
import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import betainc

from chemtab import fpv
from chemtab.config import PRESETS, parse
from chemtab.grids import Grid
from chemtab.io import mallard
from chemtab.mechanism import Stream
from chemtab.pdf import beta_weights
from chemtab.remap import adjusted, columns, remap
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED, UNSTABLE
from chemtab.sources.counterflow_zspace import CounterflowZspaceSource
from chemtab.states import StateSet
from chemtab.table import Provenance

FIXTURES = Path(__file__).parent / "data" / "mallard"
FIXTURE = FIXTURES / "fixture_fpv.h5"
FIXTURE_F32 = FIXTURES / "fixture_fpv_f32.h5"
FIXTURE_HEAT_LOSS = FIXTURES / "fixture_fpv_heat_loss.h5"

Z = np.concatenate([[0.0], np.sort(np.random.default_rng(3).uniform(0.0, 1.0, 23)), [1.0]])
PHI = np.random.default_rng(4).normal(size=Z.size)


def by_parts(z: np.ndarray, phi: np.ndarray, mean: float, sz: float) -> float:
    """int phi P dz = phi(1) - int phi'(z) F(z) dz, phi' constant per segment: independent of the weights."""
    a, b = mean * (1 / sz - 1), (1 - mean) * (1 / sz - 1)
    total = phi[-1]
    for i in range(len(z) - 1):
        slope = (phi[i + 1] - phi[i]) / (z[i + 1] - z[i])
        area, _ = quad(lambda x: betainc(a, b, x), z[i], z[i + 1], epsabs=1e-14, epsrel=1e-13)
        total -= slope * area
    return float(total)


@pytest.mark.parametrize("mean", [0.003, 0.05, 0.3, 0.5, 0.91, 0.999])
@pytest.mark.parametrize("sz", [1e-4, 0.01, 0.2, 0.6, 0.95])
def test_beta_weights_exact_for_piecewise_linear(mean: float, sz: float) -> None:
    w = beta_weights(Z, mean, sz)
    assert w @ PHI == pytest.approx(by_parts(Z, PHI, mean, sz), abs=1e-9)
    assert w.sum() == pytest.approx(1.0, abs=1e-12)
    assert w @ Z == pytest.approx(mean, abs=1e-12)


def test_beta_weights_are_never_negative() -> None:
    """A mean of nonnegative mass fractions must be nonnegative, which Mallard's table checks."""
    z = np.linspace(0.0, 1.0, 201)
    w = np.array([beta_weights(z, m, sz) for m in z[1:-1] for sz in (1e-3, 0.01, 0.1, 0.5, 0.9)])
    assert w.min() >= 0.0


def test_beta_weights_limits() -> None:
    m = 0.37
    assert beta_weights(Z, m, 0.0) @ PHI == pytest.approx(np.interp(m, Z, PHI), abs=1e-14)
    assert beta_weights(Z, m, 1e-9) @ PHI == pytest.approx(np.interp(m, Z, PHI), abs=1e-6)
    two_deltas = (1 - m) * PHI[0] + m * PHI[-1]
    assert beta_weights(Z, m, 1.0) @ PHI == pytest.approx(two_deltas, abs=1e-14)
    assert beta_weights(Z, m, 1 - 1e-9) @ PHI == pytest.approx(two_deltas, abs=1e-6)
    assert beta_weights(Z, 0.0, 0.3) @ PHI == pytest.approx(PHI[0], abs=1e-14)
    assert beta_weights(Z, 1.0, 0.3) @ PHI == pytest.approx(PHI[-1], abs=1e-14)


def test_remap_consistent_where_C_rises_along_the_s_curve() -> None:
    lam = np.linspace(0.0, 1.0, 7)
    C = np.array([[0.0, 0.0], [0.1, 0.3], [0.2, 0.5], [0.4, 0.6], [0.7, 0.9]])
    r = remap(C, {"F": 3.0 * C + 2.0, "Y": C}, lam)
    assert r.adjustment.tolist() == [0.0, 0.0]
    assert r.C_MIN.tolist() == [0.0, 0.0] and r.C_MAX.tolist() == [0.7, 0.9]
    C_nodes = r.C_MIN[:, None] + lam * (r.C_MAX - r.C_MIN)[:, None]
    np.testing.assert_allclose(r.fields["Y"], C_nodes, rtol=0, atol=1e-15)
    np.testing.assert_allclose(r.fields["F"], 3.0 * C_nodes + 2.0, rtol=0, atol=1e-14)


def test_adjusted_C_changes_only_the_values_another_flamelet_shares() -> None:
    """Where C folds back along the S-curve, the adjustment changes exactly the flamelets whose C
    another one shares (a larger C before them or a smaller after), to between C's monotone envelopes;
    the rest keep their C, every step rises, and the bounds are C's own."""
    c = np.array([0.0, 0.1, 0.18, 0.3, 0.2, 0.25, 0.5, 1.0])
    fit = adjusted(c)
    shared = np.array([False, False, False, True, True, True, False, False])
    np.testing.assert_array_equal(fit[~shared], c[~shared])
    assert np.all(fit[shared] != c[shared])
    upper, lower = np.maximum.accumulate(c), np.minimum.accumulate(c[::-1])[::-1]
    assert np.all((fit >= lower - 1e-15) & (fit <= upper + 1e-15))
    assert np.all(np.diff(fit) > 0) and fit[0] == c.min() and fit[-1] == c.max()
    rising = np.array([0.0, 0.0, 0.1, 0.4, 0.4, 0.9])
    np.testing.assert_array_equal(adjusted(rising), rising)
    np.testing.assert_allclose(adjusted(c + 1e-9 * np.sin(np.arange(len(c)))), fit, atol=1e-8)


def test_a_fold_at_the_column_end_whose_sides_agree_in_T_keeps_the_true_bounds() -> None:
    """A column whose C first falls along the S-curve, then rises, with T the same function of C on
    both sides, is ordered by its true C: no C moves, C_MIN is the S-curve's least C, and the state
    there is tabulated at its own T. Where the sides differ in T, or the fold is inside the column, C
    is adjusted as before."""
    c = np.array([0.5, 0.45, 0.4, 0.3, 0.35, 0.42, 0.6, 1.0])
    T = 1000.0 + 500.0 * c
    lam = np.linspace(0.0, 1.0, 11)
    plan = columns(c[:, None], lam, True, T[:, None])
    assert plan.C_MIN[0] == c.min() and plan.adjustment[0] == 0.0
    assert plan(T[:, None])[0, 0] == T[3]
    np.testing.assert_allclose(plan(T[:, None])[0], 1000.0 + 500.0 * (c.min() + lam * (1.0 - c.min())))
    hot = T + np.where(np.arange(len(c)) < 3, 50.0, 0.0)
    assert columns(c[:, None], lam, True, hot[:, None]).C_MIN[0] == adjusted(c)[0] > c.min()
    inside = np.concatenate([[0.0], c])
    assert columns(inside[:, None], lam, True, (1000.0 + 500.0 * inside)[:, None]).adjustment[0] > 0.0


def test_remap_keeps_every_flamelet_of_a_folded_column() -> None:
    """A column whose C folds back keeps every flamelet: LAMBDA passes through each at its adjusted C,
    and the bounds' C differs from the flamelets' by at most the adjustment."""
    C = np.array([[0.0], [0.1], [0.3], [0.2], [0.25], [0.5], [1.0]])
    F = np.arange(len(C), dtype=float)[:, None] ** 2
    fit = adjusted(C[:, 0])
    lam = np.sort(np.concatenate([np.linspace(0, 1, 5), (fit - fit[0]) / (fit[-1] - fit[0])]))
    r = remap(C, {"F": F, "Y": C}, np.unique(lam))
    at = np.unique(lam)
    for k in range(len(C)):
        node = int(np.argmin(np.abs(at - (fit[k] - fit[0]) / (fit[-1] - fit[0]))))
        assert r.fields["F"][0, node] == pytest.approx(F[k, 0], abs=1e-12)
    assert r.adjustment[0] == pytest.approx(np.max(np.abs(fit - C[:, 0])), abs=1e-15)
    C_nodes = r.C_MIN[0] + at * (r.C_MAX[0] - r.C_MIN[0])
    assert np.max(np.abs(r.fields["Y"][0] - C_nodes)) <= r.adjustment[0] + 1e-15


def test_opt_out_leaves_C_unadjusted() -> None:
    """Without the adjustment, a folded column keeps every flamelet ordered by its C as it is: nothing
    is adjusted, and sum_k w_k Y_k is the node's C to rounding."""
    C = np.array([[0.0], [0.1], [0.3], [0.2], [0.25], [0.5], [1.0]])
    F = np.arange(len(C), dtype=float)[:, None]
    lam = np.linspace(0.0, 1.0, 11)
    r = remap(C, {"F": F, "Y": C}, lam, monotone=False)
    assert r.adjustment[0] == 0.0 and (r.C_MIN[0], r.C_MAX[0]) == (0.0, 1.0)
    np.testing.assert_allclose(r.fields["Y"][0], lam, rtol=0, atol=1e-15)
    order = np.argsort(C[:, 0], kind="stable")
    np.testing.assert_allclose(r.fields["F"][0], np.interp(lam, C[order, 0], F[order, 0]), atol=1e-14)
    assert remap(C, {"F": F}, lam).adjustment[0] > 0.0


def test_remap_single_flamelet_column() -> None:
    r = remap(np.zeros((3, 1)), {"F": np.array([[5.0], [6.0], [7.0]])}, np.linspace(0, 1, 4))
    assert r.C_MIN[0] == r.C_MAX[0] == 0.0
    assert r.fields["F"][0].tolist() == [5.0] * 4 and r.adjustment[0] == 0.0


@pytest.mark.parametrize("fixture", [FIXTURE, FIXTURE_F32, FIXTURE_HEAT_LOSS])
def test_check_accepts_mallard_fixtures(fixture: Path) -> None:
    assert mallard.check(fixture) == []


def test_heat_loss_fixture_tag_and_lookup() -> None:
    """Mallard's heat-loss fixture (mallard#1904) is tagged fpv and is looked up as Mallard does:
    H_NORM from H between H_MIN and H_MAX at (Z, SZ), then LAMBDA from C between C_MIN and C_MAX at
    (Z, SZ, H_NORM), each clipped. Its fields are multilinear in the axes, so a lookup returns the
    formulas of its /provenance/input; the retired tag fpv-h is refused."""
    assert mallard.pending(FIXTURE_HEAT_LOSS) == ["the heat-loss axis H_NORM"]
    table = mallard.read(FIXTURE_HEAT_LOSS)
    assert table.model == "fpv" and list(table.axes) == ["Z", "SZ", "H_NORM", "LAMBDA"]
    Z, SZ, h, lam = np.random.default_rng(5).uniform(size=(4, 200))
    H_MAX = -1e5 + 2e5 * Z
    H_MIN = H_MAX - 3e5 * (1.0 - 0.5 * SZ)
    C_MIN, C_MAX = 0.01 * h, (0.1 + 0.2 * Z) * (1.0 - 0.5 * SZ) * (0.5 + 0.5 * h)
    C = C_MIN + lam * (C_MAX - C_MIN)
    T0 = 300.0 + 1500.0 * lam * (1.0 - 0.5 * SZ) * (0.6 + 0.4 * h) + 20.0 * Z
    H = H_MIN + h * (H_MAX - H_MIN)
    np.testing.assert_allclose(table.lookup("T0", Z, SZ, C, H=H), T0, rtol=1e-12)
    colder = table.lookup("T0", Z, SZ, np.full_like(Z, 1.0), H=H_MIN - 1e4)
    np.testing.assert_allclose(colder, 300.0 + 1500.0 * (1.0 - 0.5 * SZ) * 0.6 + 20.0 * Z, rtol=1e-12)


def test_check_refuses_the_retired_heat_loss_tag(tmp_path: Path) -> None:
    path = tmp_path / "t.h5"
    shutil.copy(FIXTURE_HEAT_LOSS, path)
    with h5py.File(path, "a") as f:
        f.attrs["model"] = "fpv-h"
    assert mallard.check(path) == [
        "model 'fpv-h' is retired: heat-loss tables are fpv with the axis H_NORM; regenerate the table"
    ]


@pytest.mark.parametrize("precision", ["float64", "float32"])
def test_write_read_round_trip(tmp_path: Path, precision: str) -> None:
    table = mallard.read(FIXTURE)
    out = tmp_path / "t.h5"
    mallard.write(table, out, precision)
    assert mallard.check(out) == []
    again = mallard.read(out)
    dtype = np.float32 if precision == "float32" else np.float64
    for name, field in table.fields.items():
        assert again.fields[name].values.dtype == dtype
        assert np.array_equal(again.fields[name].values, field.values.astype(dtype))
        assert again.fields[name].axes == field.axes and again.fields[name].units == field.units
    for name, axis in table.axes.items():
        assert np.array_equal(again.axes[name].nodes, axis.nodes)
        assert (again.axes[name].quantity, again.axes[name].transform, again.axes[name].of) == (
            axis.quantity,
            axis.transform,
            axis.of,
        )
    assert again.species == table.species and again.streams == table.streams
    assert again.progress_variable == table.progress_variable and again.pdf == table.pdf
    assert again.provenance == table.provenance
    with h5py.File(out) as f:
        assert f["fields/T0"].dims[2]["LAMBDA"] == f["axes/LAMBDA"]
        assert f["fields/T0"].id.get_create_plist().get_nfilters() == 0


def _attr(path: str, name: str, value: object) -> Callable[[h5py.File], None]:
    def edit(f: h5py.File) -> None:
        f[path].attrs[name] = value

    return edit


def _data(path: str, change: Callable[[np.ndarray], np.ndarray]) -> Callable[[h5py.File], None]:
    def edit(f: h5py.File) -> None:
        values = change(f[path][()].copy())
        attrs = dict(f[path].attrs)
        del f[path]
        d = f.create_dataset(path, data=values)
        for k, v in attrs.items():
            if k not in ("DIMENSION_LIST", "REFERENCE_LIST", "CLASS", "NAME"):
                d.attrs[k] = v

    return edit


def _set(a: np.ndarray, index: tuple[int, ...], value: float) -> np.ndarray:
    a[index] = value
    return a


def _compress(f: h5py.File) -> None:
    values, attrs = f["fields/RHO0"][()], dict(f["fields/RHO0"].attrs)
    del f["fields/RHO0"]
    d = f.create_dataset("fields/RHO0", data=values, compression="gzip")
    d.attrs["axes"], d.attrs["units"] = attrs["axes"], attrs["units"]


def _delete(path: str) -> Callable[[h5py.File], None]:
    def edit(f: h5py.File) -> None:
        del f[path]

    return edit


MUTATIONS: dict[str, tuple[Callable[[h5py.File], None], str]] = {
    "format": (_attr("/", "format", "other"), "format"),
    "version": (_attr("/", "version", 2), "version"),
    "reserved model": (_attr("/", "model", "fgm"), "reserved"),
    "thermodynamics": (_attr("/", "thermodynamics", "low-mach"), "thermodynamics"),
    "pressure": (_attr("/", "pressure", -1.0), "pressure"),
    "axis order": (_attr("/", "axes", np.array(["SZ", "Z", "LAMBDA"], dtype=h5py.string_dtype())), "Z, SZ"),
    "decreasing axis": (_data("axes/Z", lambda a: a[::-1].copy()), "/axes/Z"),
    "SZ above 1": (_data("axes/SZ", lambda a: _set(a, (-1,), 1.5)), "/axes/SZ"),
    "LAMBDA from 0.1": (_data("axes/LAMBDA", lambda a: _set(a, (0,), 0.1)), "/axes/LAMBDA"),
    "SZ transform": (_attr("axes/SZ", "transform", "identity"), "/axes/SZ"),
    "missing field": (_delete("fields/T0"), "/fields/T0 is missing"),
    "units": (_attr("fields/MU", "units", "kg m-1 s-1"), "/fields/MU: units"),
    "gamma": (_data("fields/GAMMA0", lambda a: _set(a, (0, 0, 0), 1.0)), "/fields/GAMMA0"),
    "density": (_data("fields/RHO0", lambda a: _set(a, (1, 1, 1), 0.0)), "/fields/RHO0"),
    "non-finite": (_data("fields/OMEGA_C", lambda a: _set(a, (2, 1, 3), np.nan)), "non-finite"),
    "mass fraction": (_data("fields/Y_N2", lambda a: _set(a, (0, 0, 0), 1.2)), "/fields/Y_N2"),
    "bounds order": (_data("fields/C_MIN", lambda a: _set(a, (4, 0), 1.0)), "C_MAX < C_MIN"),
    "compressed": (_compress, "filters"),
    "field axes": (
        _attr("fields/T0", "axes", np.array(["Z", "LAMBDA", "SZ"], dtype=h5py.string_dtype())),
        "T0",
    ),
    "unknown species": (
        _attr("/", "species", np.array(["H2", "O2", "N2"], dtype=h5py.string_dtype())),
        "H2O",
    ),
    "C inconsistent": (_data("fields/Y_H2O", lambda a: a * (1 + 1e-6)), "differs"),
    "stream sum": (_attr("model_data/streams/fuel/Y", "N2", 0.8), "does not sum to 1"),
    "transport": (_attr("model_data", "transport", "le-1"), "transport"),
    "Z_st": (_attr("model_data", "stoichiometric_mixture_fraction", 1.5), "stoichiometric"),
    "sha256": (_attr("provenance/mechanism", "sha256", "ABC"), "sha256"),
    "no provenance input": (_delete("provenance/input"), "input"),
}


@pytest.mark.parametrize("mutation", MUTATIONS)
def test_check_refuses(tmp_path: Path, mutation: str) -> None:
    edit, expected = MUTATIONS[mutation]
    path = tmp_path / "t.h5"
    shutil.copy(FIXTURE, path)
    with h5py.File(path, "r+") as f:
        edit(f)
    problems = mallard.check(path)
    assert any(expected in p for p in problems), problems


PROVENANCE = Provenance("chemtab", "test", "2026-01-01T00:00:00Z", "h2o2.yaml", "0" * 64, {}, "")
GRIDS = {"SZ": Grid("power", 5, {"exponent": 3.0}), "LAMBDA": Grid("uniform", 11)}


@pytest.fixture(scope="module")
def h2_states() -> StateSet:
    gas = ct.Solution("h2o2.yaml")
    fuel, air = Stream({"H2": 0.5, "N2": 0.5}, 300.0), Stream({"O2": 0.21, "N2": 0.79}, 300.0)
    return CounterflowZspaceSource(fuel, air, 101325.0, 41).solve(gas, "h2o2.yaml", "0" * 64)


@pytest.fixture(scope="module")
def h2_table(h2_states: StateSet) -> tuple[fpv.Table, fpv.Report]:
    return fpv.build(ct.Solution("h2o2.yaml"), h2_states, {"H2O": 1.0}, ["OH"], PROVENANCE, grids=GRIDS)


def test_every_flamelet_is_kept_and_C_rises_in_every_column(h2_states: StateSet) -> None:
    """The adiabatic table keeps every flamelet of all three branches and the mixing solution, in the
    order of the S-curve, even where C folds back; and in every (Z, SZ) column their adjusted C rises
    along the S-curve."""
    gas = ct.Solution("h2o2.yaml")
    k, n2 = gas.species_index("H2O"), gas.species_index("N2")
    branch, Y = h2_states.labels["branch"], h2_states.Y.copy()
    unstable = np.flatnonzero(branch == UNSTABLE)
    Z, Z_st = h2_states.nodes, h2_states.streams.Z_st
    j = int(np.argmin(np.abs(Z - min(3 * Z_st, 0.8))))
    bad = unstable[len(unstable) // 2]
    rise = 0.3 * Y[bad, j, k]
    Y[bad, j, k] += rise
    Y[bad, j, n2] -= rise
    states = replace(h2_states, Y=Y)
    table, report = fpv.build(
        gas, states, {"H2O": 1.0}, ["OH"], PROVENANCE, grids={**GRIDS, "Z": Grid("uniform", 21)}
    )
    kept = report.labels["branch"]
    for b in (BURNING, UNSTABLE, EXTINGUISHED, fpv.MIXING):
        assert np.count_nonzero(kept == b) == np.count_nonzero(np.append(branch, fpv.MIXING) == b)
    np.testing.assert_array_equal(
        np.sort(report.labels["chi_st"][kept != fpv.MIXING]), np.sort(h2_states.labels["chi_st"])
    )
    assert np.max(report.adjustment) > 0.0 and table.progress_adjustment == np.max(report.adjustment)
    ordered = fpv.with_mixing(gas, states)
    ordered = ordered.select(fpv.s_curve_order(ordered))
    C = ordered.progress(gas, {"H2O": 1.0})
    nodes = table.axes["Z"].nodes, table.axes["SZ"].nodes, table.axes["LAMBDA"].nodes
    means = fpv.Manifold(ordered.nodes, {}, C).evaluate(*nodes).mean(C)
    for column in means.reshape(len(means), -1).T:
        rise = np.diff(adjusted(column))
        assert np.all(rise >= 0.0)
        assert np.all(rise[np.diff(column) != 0] > 0)


def test_opt_out_table_keeps_every_flamelet_with_C_as_it_is(h2_states: StateSet) -> None:
    """table.monotone_progress = false: the table keeps every flamelet, adjusts nothing, and its mass
    fractions give the C of its nodes to rounding; the default adjusts."""
    gas = ct.Solution("h2o2.yaml")
    table, report = fpv.build(gas, h2_states, {"H2O": 1.0}, ["OH"], PROVENANCE, grids=GRIDS, monotone=False)
    assert table.progress_adjustment == 0.0 and np.max(report.adjustment) == 0.0
    assert len(report.labels["branch"]) == len(h2_states) + 1
    np.testing.assert_allclose(table.C(), table.fields["Y_H2O"].values, rtol=0, atol=1e-12)
    preset = PRESETS["h2-air"]
    assert parse(preset).monotone_progress
    assert not parse(preset.replace("[table]\n", "[table]\nmonotone_progress = false\n")).monotone_progress


def test_fpv_table_is_valid_and_consistent(tmp_path: Path, h2_table: tuple[fpv.Table, fpv.Report]) -> None:
    table, report = h2_table
    assert table.species == ["OH", "H2O"]
    branch = report.labels["branch"]
    assert set(branch) == {fpv.MIXING, BURNING, UNSTABLE, EXTINGUISHED}
    frozen = np.isin(branch, [fpv.MIXING, EXTINGUISHED])
    assert np.all(np.abs(report.C_st[frozen]) < 1e-12) and np.all(report.C_st[~frozen] > 0.01)
    path = tmp_path / "h2.h5"
    mallard.write(table, path)
    assert mallard.check(path) == []
    assert np.max(np.abs(table.C() - table.fields["Y_H2O"].values)) <= table.progress_adjustment + 1e-12


def test_fpv_laminar_and_fully_segregated_columns(h2_table: tuple[fpv.Table, fpv.Report]) -> None:
    table, _ = h2_table
    T0 = table.fields["T0"].values
    lam_T = T0[:, 0, -1]
    assert lam_T.max() > 1900.0
    np.testing.assert_allclose(T0[[0, -1], :, :], 300.0, atol=1e-6)
    C_MIN, C_MAX = table.fields["C_MIN"].values, table.fields["C_MAX"].values
    np.testing.assert_allclose(C_MAX[:, -1], C_MIN[:, -1], atol=1e-15)
    np.testing.assert_allclose(T0[:, -1, :], 300.0, atol=1e-6)
    assert np.all(np.diff(T0[:, :, -1].max(axis=0)) < 0)


def test_controlled_fields_skip_exponents_unnamed_species_and_round_off() -> None:
    C = np.linspace(0.0, 1.0, 3)[:, None] * np.ones(4)
    fields = {"T0": C, "T_A": C, "Y_OH": 1e-3 * C, "Y_HE": 1e-24 * C, "Y_H2O2": 1e-4 * C}
    manifolds = [fpv.Manifold(np.linspace(0.0, 1.0, 4), fields, C)]
    assert fpv.controlled_fields(manifolds, ["OH", "HE"]) == ["C_MIN", "C_MAX", "T0", "Y_OH"]


def test_interpolation_error_of_a_field_quadratic_in_lambda() -> None:
    """Flamelets with C = k / (n - 1) everywhere and a field C^2: in LAMBDA the field is (C_MAX LAMBDA)^2,
    whose linear interpolation errs by h^2 / 4 of its range at the midpoints; in Z and SZ it is exact."""
    n, Zs = 201, np.linspace(0.0, 1.0, 11)
    C = np.repeat(np.linspace(0.0, 1.0, n)[:, None], len(Zs), axis=1)
    manifold = fpv.Manifold(Zs, {"F": C**2, "G": C + Zs}, C)
    Z, SZ, LAMBDA = np.linspace(0.0, 1.0, 6), np.array([0.0, 0.3, 1.0]), np.linspace(0.0, 1.0, 5)
    axes = {"Z": Z, "SZ": SZ, "LAMBDA": LAMBDA}
    error = fpv.interpolation_error(manifold, axes, manifold.evaluate(Z, SZ, LAMBDA), ["F"])
    np.testing.assert_allclose(error.fields["F"], 0.25**2 / 4, rtol=1e-3)
    assert error.fields["G"] < 1e-12 and error.fields["C_MIN"] == 0.0
    np.testing.assert_allclose(error.intervals["LAMBDA"], 0.25**2 / 4, rtol=1e-3)
    assert np.max(error.intervals["Z"]) < 1e-12 and np.max(error.intervals["SZ"]) < 1e-12


def test_interpolation_error_of_the_bounds_is_relative_to_the_range_of_C() -> None:
    """Frozen flamelets whose C is round-off (1e-29) set C_MIN; its error is measured against the
    range of C, not against C_MIN's own range of round-off, which no grid can meet."""
    n, Zs = 11, np.linspace(0.0, 1.0, 11)
    C = np.repeat(np.linspace(0.0, 1.0, n)[:, None], len(Zs), axis=1)
    C[0] = 1e-29 * np.random.default_rng(5).uniform(size=len(Zs))
    manifold = fpv.Manifold(Zs, {"F": C}, C)
    Z, SZ, LAMBDA = np.linspace(0.0, 1.0, 3), np.array([0.0, 1.0]), np.linspace(0.0, 1.0, 3)
    axes = {"Z": Z, "SZ": SZ, "LAMBDA": LAMBDA}
    error = fpv.interpolation_error(manifold, axes, manifold.evaluate(Z, SZ, LAMBDA), ["C_MIN"])
    assert error.fields["C_MIN"] < 1e-12


def test_interpolation_error_sees_flamelets_closer_than_the_nodes() -> None:
    """Two flamelets 1e-3 apart in C, the second hotter, both inside one LAMBDA interval and away from
    its midpoint: the midpoints see no error, the flamelets the whole jump. Like the rich side of a
    hydrogen flame at low pressure, where Y_H2O barely changes along the burning branch while T does."""
    Zs = np.linspace(0.0, 1.0, 3)
    c = np.array([0.0, 0.5, 0.995, 0.996, 1.0])
    C = np.repeat(c[:, None], len(Zs), axis=1)
    F = np.repeat(np.array([0.0, 0.5, 0.995, 2.0, 1.0])[:, None], len(Zs), axis=1)
    manifold = fpv.Manifold(Zs, {"F": F}, C)
    Z, SZ, LAMBDA = Zs, np.array([0.0, 1.0]), np.array([0.0, 0.5, 1.0])
    axes = {"Z": Z, "SZ": SZ, "LAMBDA": LAMBDA}
    error = fpv.interpolation_error(manifold, axes, manifold.evaluate(Z, SZ, LAMBDA), ["F"])
    np.testing.assert_allclose(error.fields["F"], 2.0 - 0.996, rtol=1e-9)
    np.testing.assert_allclose(error.intervals["LAMBDA"], [0.0, 2.0 - 0.996], atol=1e-9)


def test_interpolation_error_between_columns_measures_a_moving_front_by_its_displacement() -> None:
    """A front in LAMBDA that moves with Z, like the oxidation of CO toward a fold of C: between two
    columns 0.05 apart the lookup blends their fronts, 0.01 apart in LAMBDA, into two half steps,
    half the step off at fixed LAMBDA, but within 0.01 of LAMBDA of the manifold's front. A field
    that is not steep keeps its error, here Z^2's between the columns."""
    Zs = np.linspace(0.0, 1.0, 41)
    C = np.repeat(np.linspace(0.0, 1.0, 2001)[:, None], len(Zs), axis=1)
    fields = {"F": np.tanh((C - 0.4 - 0.2 * Zs) / 1e-3), "G": 0.3 * C + Zs**2}
    manifold = fpv.Manifold(Zs, fields, C)
    axes = {"Z": Zs[::2], "SZ": np.array([0.0, 1e-6]), "LAMBDA": np.linspace(0.0, 1.0, 101)}
    table = manifold.evaluate(axes["Z"], axes["SZ"], axes["LAMBDA"])
    plain = fpv.interpolation_error(manifold, axes, table, ["F", "G"])
    shifted = fpv.interpolation_error(manifold, axes, table, ["F", "G"], width=1e-2)
    assert np.max(plain.intervals["Z"]) > 0.1 and np.max(shifted.intervals["Z"]) < 1e-3
    assert shifted.fields["G"] == plain.fields["G"] > 0.0


def test_placement_meets_the_tolerance_and_refines_where_the_field_turns() -> None:
    """A field steep in LAMBDA around 0.8 and linear in Z: LAMBDA's nodes crowd there, Z's stay put."""
    n, Zs = 401, np.linspace(0.0, 1.0, 41)
    C = np.repeat(np.linspace(0.0, 1.0, n)[:, None], len(Zs), axis=1)
    manifold = fpv.Manifold(Zs, {"F": np.tanh((C - 0.8) / 0.03), "G": C + Zs}, C)
    placed = fpv.place([manifold], 0.2, 1e-2, ["F", "G"], fixed={"SZ": np.array([0.0, 1.0])})
    assert placed.errors.largest(["F", "G"]) <= 1e-2
    assert np.array_equal(placed.axes["SZ"], [0.0, 1.0]) and len(placed.axes["Z"]) == 17
    h = np.diff(placed.axes["LAMBDA"])
    mid = 0.5 * (placed.axes["LAMBDA"][1:] + placed.axes["LAMBDA"][:-1])
    assert h[np.abs(mid - 0.8) < 0.05].max() < 0.2 * h[mid < 0.5].min()


def test_placement_refines_Z_between_the_source_nodes() -> None:
    """At S_Z > 0 the beta PDF reaches past a source interval's ends, so the table errs inside it even
    though every flamelet is linear there: Z gains nodes between the source's until the tolerance."""
    Zs = np.array([0.0, 0.5, 1.0])
    C = np.array([[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    manifold = fpv.Manifold(Zs, {"F": C}, C)
    fixed = {"SZ": np.array([0.02, 0.0201]), "LAMBDA": np.array([0.0, 1.0])}
    placed = fpv.place([manifold], 0.5, 1e-2, ["F"], fixed=fixed)
    assert placed.errors.largest(["F"]) <= 1e-2
    assert len(np.setdiff1d(placed.axes["Z"], Zs)) > 0


@pytest.mark.parametrize(("decline", "iterations"), [(0.0, 2), (0.01, fpv.STALL + 1)])
def test_placement_stops_when_the_error_stalls(
    monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture, decline: float, iterations: int
) -> None:
    """A jump that refining cannot remove ends the placement instead of raising after
    max_iterations: at once when an iteration leaves the error unchanged, after fpv.STALL iterations
    when it falls by less than a tenth."""
    n, Zs = 11, np.linspace(0.0, 1.0, 11)
    C = np.repeat(np.linspace(0.0, 1.0, n)[:, None], len(Zs), axis=1)
    manifold = fpv.Manifold(Zs, {"F": C**2}, C)
    real = fpv.interpolation_error
    calls = [0]

    def stuck(*args: object, **kwargs: object) -> fpv.Errors:
        e = real(*args, **kwargs)  # type: ignore[arg-type]
        F = 0.05 * (1.0 - decline) ** calls[0]
        calls[0] += 1
        return fpv.Errors({**e.fields, "F": F}, {a: np.maximum(v, F) for a, v in e.intervals.items()})

    monkeypatch.setattr(fpv, "interpolation_error", stuck)
    fixed = {"Z": Zs, "SZ": np.array([0.0, 1.0])}
    placed = fpv.place([manifold], 0.3, 1e-2, ["F"], fixed=fixed)
    assert placed.iterations == iterations and "stalls" in caplog.records[-1].getMessage()
    assert caplog.records[-1].levelno == logging.WARNING


def _peak(run: Callable[[], object]) -> int:
    tracemalloc.start()
    try:
        run()
        return tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()


def test_measuring_a_table_holds_one_field_at_a_time() -> None:
    """Measuring the interpolation error takes no more memory for 64 fields than for 2: every field
    at once on every grid is what took a ch4-air build with all of FFCM-2's species to 88 GB (#69)."""
    n, Zs = 60, np.linspace(0.0, 1.0, 41)
    C = np.repeat(np.linspace(0.0, 1.0, n)[:, None], len(Zs), axis=1) * (0.5 + Zs)
    axes = {"Z": np.linspace(0.0, 1.0, 33), "SZ": np.linspace(0.0, 1.0, 9), "LAMBDA": np.linspace(0, 1, 33)}

    def measure(k: int) -> int:
        fields = {f"F{i}": np.sin((i + 1) * C) + Zs for i in range(k)}
        manifold = fpv.Manifold(Zs, fields, C)
        return _peak(lambda: fpv.measure([manifold], axes, list(fields)))

    assert measure(64) < 1.3 * measure(2)


def test_table_built_written_and_checked_within_its_memory_estimate(
    tmp_path: Path, h2_states: StateSet
) -> None:
    """Building, writing and checking a table with every species allocates less than fpv.memory()
    estimates for its grid, which does not count the fields: they are made, written and checked one
    at a time."""
    gas = ct.Solution("h2o2.yaml")
    grids = {
        "Z": Grid("piecewise", 61, {"break": 0.2, "fraction": 0.5}),
        "SZ": Grid("power", 9, {"exponent": 3.0}),
        "LAMBDA": Grid("uniform", 33),
    }
    axes = {a: g.nodes() for a, g in grids.items()}
    n_states = len(h2_states) + 1
    manifold = fpv.Manifold(h2_states.nodes, {}, np.zeros((n_states, len(h2_states.nodes))))

    def run() -> None:
        table, _ = fpv.build(gas, h2_states, {"H2O": 1.0}, gas.species_names, PROVENANCE, grids=grids)
        mallard.write(table, tmp_path / "t.h5")
        assert mallard.check(tmp_path / "t.h5") == []

    flamelets = n_states * len(h2_states.nodes) * 8 * (len(fpv.UNITS) + gas.n_species)
    assert _peak(run) < fpv.memory([manifold], axes) + 4 * flamelets


def test_placement_stops_before_a_grid_above_the_memory_limit(caplog: pytest.LogCaptureFixture) -> None:
    """A grid whose memory estimate exceeds the limit is not measured: the placement keeps the grid
    before it and says so, and raises when it is the first."""
    n, Zs = 401, np.linspace(0.0, 1.0, 41)
    C = np.repeat(np.linspace(0.0, 1.0, n)[:, None], len(Zs), axis=1)
    manifold = fpv.Manifold(Zs, {"F": np.tanh((C - 0.8) / 0.03)}, C)
    fixed = {"SZ": np.array([0.0, 1.0])}
    first = fpv.memory([manifold], {"Z": np.zeros(17), "SZ": np.zeros(2), "LAMBDA": np.zeros(17)})
    placed = fpv.place([manifold], 0.2, 1e-2, ["F"], fixed=fixed, memory_limit=first)
    assert placed.iterations == 1 and len(placed.axes["LAMBDA"]) == 17
    message = caplog.records[-1].getMessage()
    assert "above the memory limit" in message and "raise table.memory_limit" in message
    with pytest.raises(ValueError, match="above the memory limit"):
        fpv.place([manifold], 0.2, 1e-2, ["F"], fixed=fixed, memory_limit=0.5 * first)


def test_measuring_on_a_short_Z_axis_stays_within_the_memory_estimate() -> None:
    """On few Z nodes and many SZ and LAMBDA nodes, one block of the midpoint grid could be larger
    than the table itself; the error is measured in blocks small enough to stay within fpv.memory()."""
    n, Zs = 30, np.linspace(0.0, 1.0, 11)
    C = np.repeat(np.linspace(0.0, 1.0, n)[:, None], len(Zs), axis=1) * (0.5 + Zs)
    manifold = fpv.Manifold(Zs, {"F": np.sin(3 * C) + Zs}, C)
    axes = {"Z": np.linspace(0.0, 1.0, 11), "SZ": np.linspace(0.0, 1.0, 65), "LAMBDA": np.linspace(0, 1, 129)}
    assert _peak(lambda: fpv.measure([manifold], axes, ["F"], 1e-2)) < fpv.memory([manifold], axes)
