"""The TOML input, provenance, and the chemtab command end to end."""

from __future__ import annotations

import contextlib
import hashlib
import io
import re
import shutil
from pathlib import Path

import cantera as ct
import h5py
import numpy as np
import pytest

from chemtab import api
from chemtab._console import WIDTH
from chemtab.cli import main
from chemtab.config import PRESETS, ConfigError, parse
from chemtab.io import mallard
from chemtab.mechanism import mechanism_path
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED

SMALL = PRESETS["h2-air"].replace("[source]\n", "[source]\nnodes = 31\n")
SMALL = SMALL.replace("tolerance = 1e-2", "grids = { SZ = { nodes = 4 } }")


def test_presets_parse() -> None:
    h2, ch4 = parse(PRESETS["h2-air"]), parse(PRESETS["ch4-air"])
    assert h2.mechanism == "h2o2.yaml" and h2.fuel.X == {"H2": 0.5, "N2": 0.5}
    assert ch4.mechanism == "ffcm2.yaml" and ch4.progress_variable == {"CO2": 1, "CO": 1, "H2O": 1, "H2": 1}
    assert h2.tolerance == 1e-2 and h2.grids == {} and h2.source.nodes == 201 and h2.precision == "float64"
    assert h2.text == PRESETS["h2-air"]
    # Without progress_variable the table takes the default from the fuel's elements
    assert parse(PRESETS["h2-air"].replace("progress_variable = { H2O = 1.0 }", "")).progress_variable is None


@pytest.mark.parametrize(
    "change, message",
    [
        (("[table]", "[table]\ntolerence = 1e-3"), "table.tolerence"),
        (("[table]", "[source.extra]\nx = 1\n\n[table]"), "unknown keys: source.extra"),
        (('file = "h2o2.yaml"', ""), "mechanism.file is required"),
        (("pressure = 101325.0", 'pressure = "1 atm"'), "source.pressure must be a float"),
        (("pressure = 101325.0", "pressure = -1.0"), "source.pressure must be positive"),
        (('species = ["OH", "H2O"]', 'species = "OH"'), "table.species"),
        (("tolerance = 1e-2", "grids = { SZ = { nodes = 1 } }"), "table.grids.SZ.nodes must be at least 2"),
        (("tolerance = 1e-2", 'grids = { SZ = { kind = "cubic", nodes = 5 } }'), "table.grids.SZ.kind"),
        (("tolerance = 1e-2", "grids = { Q = { nodes = 5 } }"), "unknown keys: table.grids.Q"),
        (("tolerance = 1e-2", "grids = { SZ = { nodes = 5, break = 0.2 } }"), "a power grid takes"),
        (('model = "fpv"', 'model = "fgm"'), "table.model"),
        (('type = "counterflow_zspace"', 'type = "premixed"'), "source.type"),
        (("[source]", "[source]\npast_extinction = 1.0"), "source.past_extinction must exceed 1"),
        (("X = { H2 = 0.5, N2 = 0.5 }", "X = { H2 = -0.5 }"), "streams.fuel.X.H2"),
        (("[table]", '[table]\nprecision = "float16"'), "table.precision"),
    ],
)
def test_config_refuses(change: tuple[str, str], message: str) -> None:
    text = PRESETS["h2-air"].replace(*change, 1)
    assert text != PRESETS["h2-air"]
    with pytest.raises(ConfigError, match=message.replace(".", r"\.")):
        parse(text)


def test_provenance_checksums_the_resolved_mechanism() -> None:
    for preset in PRESETS.values():
        config = parse(preset)
        prov = api.provenance(config)
        file = api.mechanism_file(config.mechanism)
        assert prov.mechanism_sha256 == hashlib.sha256(file.read_bytes()).hexdigest()
        assert prov.input == preset and prov.generator == "chemtab"
    assert api.mechanism_file("ffcm2.yaml") == Path(mechanism_path("ffcm2.yaml"))
    with pytest.raises(ConfigError, match="not found"):
        api.mechanism_file("no_such_mechanism.yaml")


def test_init_writes_and_refuses_to_overwrite(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    out = tmp_path / "c.toml"
    assert main(["init", "ch4-air", "-o", str(out)]) == 0
    assert out.read_text() == PRESETS["ch4-air"]
    assert main(["init", "h2-air", "-o", str(out)]) == 1
    assert out.read_text() == PRESETS["ch4-air"]


@pytest.fixture(scope="module")
def run_h2(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, api.Result, str]:
    """The small h2-air table, its result, and what chemtab run printed."""
    d = tmp_path_factory.mktemp("run")
    config = d / "c.toml"
    config.write_text(SMALL)
    out = d / "h2.h5"
    printed = io.StringIO()
    with contextlib.redirect_stdout(printed):
        assert main(["run", str(config), "-o", str(out)]) == 0
    result, problems = api.run(parse(SMALL), d / "again.h5")
    assert problems == []
    return out, result, printed.getvalue()


def test_run_writes_a_valid_table_with_its_provenance(run_h2: tuple[Path, api.Result, str]) -> None:
    out, _, _ = run_h2
    assert mallard.check(out) == []
    table = mallard.read(out)
    assert table.provenance.input == SMALL and table.provenance.generator == "chemtab"
    assert table.species == ["OH", "H2O"] and table.fields["T0"].values.shape[1] == 4
    axes = table.axes
    assert axes["Z"].grid == "error-controlled" and 0.0 < axes["Z"].grid_parameters["tolerance"] <= 1e-2
    assert (axes["SZ"].grid, axes["SZ"].grid_parameters) == ("power", {"exponent": 3.0})
    assert axes["LAMBDA"].grid == "error-controlled"
    assert main(["check", str(out)]) == 0
    assert main(["info", str(out)]) == 0


SECTION = re.compile(r"^== (\S.*?) =+(?: (\S.*))?$")
DURATION = r"(?:\d+(?:\.\d+)? m?s|\d+m \d\ds|\d+h \d\dm)"
STATE = re.compile(rf"^ +(\d+)  (burning|unstable|extinguished) +(\S+) +(\S+) +(\d+|-) +({DURATION})$")
GRID = re.compile(r"^ +(\d+) +(\d+) +(\d+) +(\d+) +[\d.]+ [KMG]?i?B +([\d.]+)% +(\w+)$")


def _sections(text: str) -> dict[str, list[str]]:
    """The lines under each section header, which spans the width; the banner under ""."""
    sections: dict[str, list[str]] = {"": []}
    title = ""
    for line in text.splitlines():
        m = SECTION.match(line)
        if m:
            assert len(line) == WIDTH, line
            title = m.group(1)
            sections[title] = []
        else:
            sections[title].append(line)
    return sections


def test_run_prints_sections_and_progress_rows_that_parse(run_h2: tuple[Path, api.Result, str]) -> None:
    out, result, printed = run_h2
    sections = _sections(printed)
    assert list(sections) == [
        "",
        "Case",
        "S-curve",
        "Off-table states",
        "Grid",
        "Table",
        "Off-table check",
        "Summary",
    ]
    assert sections[""][0].startswith("chemtab ") and sections[""][1].split()[:2] == [
        "Input",
        str(out.parent / "c.toml"),
    ]
    states = [STATE.match(line) for line in sections["S-curve"] if STATE.match(line)]
    assert [int(m.group(1)) for m in states] == list(range(1, len(states) + 1))
    assert {m.group(2) for m in states} == {"burning", "unstable", "extinguished"}
    T = np.array([float(m.group(4)) for m in states])
    chi = np.array([float(m.group(3)) for m in states])
    assert np.all(chi > 0) and np.all((T >= 299) & (T < 3000))
    assert any(STATE.match(line) for line in sections["Off-table states"])
    grid = [GRID.match(line) for line in sections["Grid"] if GRID.match(line)]
    assert grid and int(grid[-1].group(2)) == len(result.table.axes["Z"].nodes)
    summary = "\n".join(sections["Summary"])
    assert f"  Table              {out}" in summary and re.search(rf"  total +{DURATION} +100\.0%", summary)
    assert (
        printed.rstrip().splitlines()[-1] == f"wrote {out}; it passes every check of Mallard's table format"
    )


def test_check_and_info_print_the_same_sections(
    run_h2: tuple[Path, api.Result, str], capsys: pytest.CaptureFixture[str]
) -> None:
    out = run_h2[0]
    assert main(["check", str(out)]) == 0
    printed = capsys.readouterr().out
    assert list(_sections(printed)) == ["", "Check"] and printed.rstrip().endswith("1 of 1 valid")
    assert main(["info", str(out)]) == 0
    sections = _sections(capsys.readouterr().out)
    assert list(sections) == ["", "Table", "Axes", "Fields", "Provenance"]
    axes = [line.split() for line in sections["Axes"][1:] if line.strip()]
    assert [row[:2] for row in axes] == [[a, str(len(ax.nodes))] for a, ax in run_h2[1].table.axes.items()]


def test_all_species_are_stored_and_only_the_progress_variable_s_control_the_grid() -> None:
    result = api.build(parse(SMALL.replace('species = ["OH", "H2O"]', 'species = "all"')))
    assert result.table.species == ct.Solution("h2o2.yaml").species_names
    species = [n for n in result.report.controlled if n.startswith("Y_")]
    assert species == ["Y_H2O"] and "T0" in result.report.controlled


def test_table_spans_all_three_branches(run_h2: tuple[Path, api.Result, str]) -> None:
    """The flamelets include the extinguished branch over the burning branch's chi_st range and past
    extinction, and LAMBDA = 0 of the laminar column is that branch's state: the streams mixed."""
    out, result, _ = run_h2
    report, table = result.report, result.table
    chi_ext, _ = api.extinction(result.states)
    chi_st, branch = report.labels["chi_st"], report.labels["branch"]
    burning, lower = chi_st[branch == BURNING], chi_st[branch == EXTINGUISHED]
    assert lower.min() <= burning.min() * (1 + 1e-12) and lower.max() >= 3.0 * chi_ext
    np.testing.assert_allclose(table.fields["T0"].values[:, 0, 0], 300.0, atol=1e-6)
    assert table.fields["T0"].values[:, 0, -1].max() > 1900.0


def test_check_command_fails_on_a_bad_table(tmp_path: Path, run_h2: tuple[Path, api.Result, str]) -> None:
    bad = tmp_path / "bad.h5"
    shutil.copy(run_h2[0], bad)
    with h5py.File(bad, "r+") as f:
        f["fields/GAMMA0"][0, 0, 0] = 0.5
    assert main(["check", str(bad)]) == 1


def test_off_table_check_passes_the_table_and_fails_a_coarse_one(
    tmp_path: Path, run_h2: tuple[Path, api.Result, str]
) -> None:
    out, result, _ = run_h2
    off = result.off_table
    assert off.passed and off.error > 0
    assert np.all(np.abs(result.states.labels["chi_st"] / off.labels["chi_st"] - 1) > 1e-6)
    store = out.with_name("h2.flamelets.h5")
    coarse = tmp_path / "c.toml"
    coarse.write_text(
        SMALL.replace("SZ = { nodes = 4 }", "SZ = { nodes = 4 }, LAMBDA = { nodes = 9 }").replace(
            "[source]\n", f'[source]\nstore = "{store}"\n'
        )
    )
    assert main(["run", str(coarse), "-o", str(tmp_path / "coarse.h5")]) == 1


@pytest.mark.parametrize(
    ("T", "line"),
    [
        (1100.0, "autoignition: no extinguished flamelet below the ignition point, chi_st = "),
        (2000.0, "monotonic S-curve: no extinction or ignition"),
    ],
)
def test_preheated_air_builds_and_says_why_the_s_curve_is_short(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], T: float, line: str
) -> None:
    """Air preheated past autoignition: the table builds, and run says the extinguished branch starts
    at the ignition point (1100 K) or that the S-curve has no turning point at all (2000 K)."""
    text = PRESETS["h2-air"].replace("[source]\n", "[source]\nnodes = 101\n")
    text = text.replace("X = { O2 = 0.21, N2 = 0.79 }\nT = 300.0", f"X = {{ O2 = 0.21, N2 = 0.79 }}\nT = {T}")
    config = tmp_path / "hot.toml"
    config.write_text(text)
    out = tmp_path / "hot.h5"
    assert main(["run", str(config), "-o", str(out), "--no-store"]) == 0
    assert line in capsys.readouterr().out
    assert mallard.check(out) == []


def test_memory_limit_defaults_to_half_the_available_memory(monkeypatch: pytest.MonkeyPatch) -> None:
    """Without table.memory_limit the grid may use half the memory available when the build starts;
    a given limit is kept as it is."""
    monkeypatch.setattr("chemtab.system.available_memory", lambda: 10 * 2**30)
    config = parse(PRESETS["h2-air"])
    assert config.memory_limit is None and api.memory_limit(config) == 5.0
    given = parse(PRESETS["h2-air"].replace("[table]\n", "[table]\nmemory_limit = 2\n"))
    assert api.memory_limit(given) == 2.0


def test_available_memory_is_read_on_linux_and_macos() -> None:
    from chemtab import system

    available = system.available_memory()
    assert available is not None and 0 < available <= (system._physical() or available)
