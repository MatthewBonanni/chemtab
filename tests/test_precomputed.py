"""The precomputed source: flamelets written in each format read back to the same states and table."""

from __future__ import annotations

from pathlib import Path

import cantera as ct
import h5py
import numpy as np
import pytest

from chemtab import api, fpv
from chemtab.config import PRESETS, ConfigError, parse
from chemtab.mechanism import Stream, stream_states
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED, UNSTABLE
from chemtab.sources import counterflow_zspace as zspace_source
from chemtab.sources.precomputed import PrecomputedSource, infer_branches
from chemtab.states import StateSet, Streams

SMALL = PRESETS["h2-air"].replace("[source]\n", "[source]\nnodes = 31\n")
NAMES = {BURNING: "burning", UNSTABLE: "unstable", EXTINGUISHED: "extinguished"}


@pytest.fixture(scope="module")
def solved(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, api.Result]:
    d = tmp_path_factory.mktemp("solved")
    store = d / "h2.flamelets.h5"
    return store, api.build(parse(SMALL), store)


def write(states: StateSet, fmt: str, d: Path, branches: bool = True) -> str:
    """The states as files of the format; the source's path to them."""
    gas = ct.Solution("h2o2.yaml")
    names = gas.species_names
    labels = zip(states.labels["chi_st"].tolist(), states.labels["branch"].tolist(), strict=True)
    if fmt == "hdf5":
        with h5py.File(d / "f.h5", "w") as f:
            for i, (chi, b) in enumerate(labels):
                g = f.create_group(f"flamelet{i:03d}")
                g["Z"], g["T"] = states.nodes, states.T[i]
                for k, name in enumerate(names):
                    g[f"Y_{name}"] = states.Y[i, :, k]
                g.attrs["chi_st"] = chi
                if branches:
                    g.attrs["branch"] = NAMES[int(b)]
        return str(d / "f.h5")
    for i, (chi, b) in enumerate(labels):
        branch = f"branch = {NAMES[int(b)]}\n" if branches else ""
        if fmt == "csv":
            head = (
                f"# chi_st = {chi!r}\n" + (f"# {branch}" if branches else "") + ",".join(["Z", "T", *names])
            )
            rows = np.column_stack([states.nodes, states.T[i], states.Y[i]])
            np.savetxt(d / f"f{i:03d}.csv", rows, delimiter=",", header=head, comments="", fmt="%.17g")
        else:
            lines = [
                f"chi_st = {chi!r} [1/s]",
                branch,
                "body",
                "Z",
                *map(repr, states.nodes.tolist()),
                "temperature [K]",
            ]
            lines += map(repr, states.T[i].tolist())
            for k, name in enumerate(names):
                lines += [f"massfraction-{name}", *map(repr, states.Y[i, :, k].tolist())]
            (d / f"f{i:03d}.kg").write_text("\n".join([*lines, "trailer", ""]))
    return str(d / ("*.csv" if fmt == "csv" else "*.kg"))


def config(fmt: str, path: str) -> str:
    return SMALL.replace(
        'type = "counterflow_zspace"', f'type = "precomputed"\nformat = "{fmt}"\npath = "{path}"'
    )


@pytest.mark.parametrize("fmt", ["hdf5", "csv", "flamemaster", "store"])
def test_each_format_reads_back_the_solved_flamelets(
    tmp_path: Path, solved: tuple[Path, api.Result], fmt: str
) -> None:
    """Written on the source's own Z nodes, every format reads back the solved states exactly, but for
    the held-out flamelet; the table passes the off-table check, which measures every flamelet."""
    store, result = solved
    path = str(store) if fmt == "store" else write(result.states, fmt, tmp_path)
    read = api.build(parse(config(fmt, path)))
    states, mine = result.states, read.states
    held = np.flatnonzero(~np.isin(states.labels["chi_st"], mine.labels["chi_st"]))
    assert len(held) == 1 and states.labels["branch"][held[0]] == BURNING
    keep = np.delete(np.arange(len(states)), held)
    order = np.lexsort((states.labels["chi_st"][keep], states.labels["branch"][keep]))
    np.testing.assert_allclose(mine.T, states.T[keep][order], rtol=0, atol=1e-9)
    np.testing.assert_allclose(mine.Y, states.Y[keep][order], rtol=0, atol=1e-12)
    np.testing.assert_array_equal(mine.labels["branch"], states.labels["branch"][keep][order])
    assert read.off_table.passed


def test_branches_are_inferred_when_not_given(tmp_path: Path, solved: tuple[Path, api.Result]) -> None:
    _, result = solved
    read = api.build(parse(config("csv", write(result.states, "csv", tmp_path, branches=False))))
    s, r = result.states, read.states
    pairs = sorted(zip(r.labels["chi_st"].tolist(), r.labels["branch"].tolist(), strict=True))
    truth = sorted(zip(s.labels["chi_st"].tolist(), s.labels["branch"].tolist(), strict=True))
    chi_ext = s.labels["chi_st"].max(where=s.labels["branch"] != EXTINGUISHED, initial=0.0)
    wrong = set(pairs) - set(truth)
    assert len(pairs) == len(truth) - 1 and all(chi > 0.99 * chi_ext for chi, _ in wrong)


def test_missing_branches_are_reported(tmp_path: Path, solved: tuple[Path, api.Result]) -> None:
    """Without the extinguished branch the fpv model refuses, naming what is missing."""
    _, result = solved
    s = result.states
    reacting = s.select(np.flatnonzero(s.labels["branch"] != EXTINGUISHED))
    with pytest.raises(ValueError, match="extinguished branch spans chi_st none"):
        api.build(parse(config("hdf5", write(reacting, "hdf5", tmp_path))))
    assert fpv.coverage(s) == []


def test_inference_rule() -> None:
    fuel, air = Stream({"H2": 1.0}, 300.0), Stream({"O2": 0.21, "N2": 0.79}, 300.0)
    streams = Streams(fuel, air, stream_states(ct.Solution("h2o2.yaml"), fuel, air, 101325.0))
    chi = np.array([1.0, 10.0, 100.0, 90.0, 10.0, 1.0, 1000.0])
    T = np.array([2000.0, 1900.0, 1500.0, 1300.0, 900.0, 300.0, 300.0])
    branch = infer_branches(chi, T, [None] * 7, streams)
    assert branch.tolist() == [BURNING, BURNING, BURNING, UNSTABLE, UNSTABLE, EXTINGUISHED, EXTINGUISHED]
    assert infer_branches(chi, T, [UNSTABLE] + [None] * 6, streams)[0] == UNSTABLE


def test_input_errors(tmp_path: Path) -> None:
    with pytest.raises(ConfigError, match="source.format"):
        parse(config("flamelet", "x"))
    source = parse(config("csv", str(tmp_path / "none*.csv"))).source
    assert isinstance(source, PrecomputedSource)
    with pytest.raises(ConfigError, match="names no file"):
        source.files()
    (tmp_path / "bad.csv").write_text("# chi_st = 1\nZ,T,XE\n0,300,0.1\n1,300,0.2\n")
    with pytest.raises(ConfigError, match="species XE"):
        api.build(parse(config("csv", str(tmp_path / "bad.csv"))))


def test_cantera_solutions(tmp_path: Path) -> None:
    """Counterflow flames saved by Cantera read back with the counterflow_cantera source's chi_st."""
    from chemtab.sources.counterflow_cantera import CounterflowCanteraSource
    from chemtab.states import default_progress_variable, weight_vector

    fuel, air = Stream({"H2": 0.5, "N2": 0.5}, 300.0), Stream({"O2": 0.21, "N2": 0.79}, 300.0)
    cf = CounterflowCanteraSource(fuel, air, 101325.0)
    gas = ct.Solution("h2o2.yaml")
    g = cf.solution(gas)
    st = cf.streams(g)
    w = weight_vector(g, default_progress_variable(g))
    f = cf._flame(g, st)
    f.solve(loglevel=0, auto=True)
    expected = []
    for name in ("flame0", "flame1"):
        f.save(str(tmp_path / "flames.h5"), name=name, overwrite=True)
        expected.append(cf._record(g, f, st, w).chi_st)
        cf._scale(f, 4.0)
        f.solve(loglevel=0)
    source = PrecomputedSource(fuel, air, 101325.0, "cantera", str(tmp_path / "flames.h5"))
    flamelets = source.read(gas, "")
    assert [fl.chi_st for fl in flamelets] == pytest.approx(expected, rel=1e-12)
    assert flamelets[0].T.max() > 1900.0 and flamelets[0].branch is None


def test_a_store_of_another_solver_version_is_refused(
    solved: tuple[Path, api.Result], monkeypatch: pytest.MonkeyPatch
) -> None:
    store, _ = solved
    monkeypatch.setattr(zspace_source, "SOLVER_VERSION", zspace_source.SOLVER_VERSION + 1)
    with pytest.raises(ConfigError, match="another version of the counterflow_zspace solver"):
        api.build(parse(config("store", str(store))))
