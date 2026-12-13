"""The chemtab command: init, run, check and info."""

from __future__ import annotations

import argparse
import logging
import platform
import sys
from collections.abc import Sequence
from dataclasses import replace
from datetime import datetime
from pathlib import Path
from typing import Any

import cantera as ct
import h5py
import numpy as np

from chemtab import api, fpi, fpv
from chemtab._console import Console, duration, percent, size
from chemtab.config import PRESETS, Config, ConfigError, load
from chemtab.io import mallard
from chemtab.mechanism import Stream
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED, UNSTABLE
from chemtab.states import StateSet

VERSION = api._version("chemtab")
STAGES = {"S-curve": "S-curve", "flames": "Flames", "off-table": "Off-table states"}
"""The section of each stage of state events."""


def _init(args: argparse.Namespace) -> int:
    out = Path(args.output)
    if out.exists() and not args.force:
        print(f"{out} exists; pass --force to overwrite it", file=sys.stderr)
        return 1
    out.write_text(PRESETS[args.preset])
    print(f"wrote {out}; run it with: chemtab run {out}")
    return 0


def _banner(console: Console, rows: Sequence[tuple[str, str]]) -> None:
    console.line(f"chemtab {VERSION}")
    console.items(rows)
    console.opened = True


def _stream(s: Stream) -> str:
    return ", ".join(f"{k} {v:g}" for k, v in s.X.items()) + f"; {s.T:g} K"


def _weights(weights: dict[str, float]) -> str:
    return " + ".join(f"{w:g} {k}" if w != 1 else k for k, w in weights.items())


def _case(console: Console, config: Config, store: Path | None, limit_given: bool = True) -> None:
    source = config.source
    axes = {"fpv": "Z, SZ, LAMBDA", "fpv-h": "Z, SZ, H_NORM, LAMBDA", "fpi": "Z, SZ, LAMBDA"}[config.model]
    pressures = config.pressures or (source.pressure,)
    if len(pressures) > 1:
        axes = "P, " + axes
    species = config.species
    fixed = [f"{a} {g.nodes} nodes, {g.kind}" for a, g in config.grids.items()]
    limit = size(int((config.memory_limit or 0.0) * 2**30))
    if not limit_given:
        limit += " (half the available memory)"
    placed = f"placed to the tolerance {percent(config.tolerance)}, within {limit}"
    console.section("Case")
    console.items(
        [
            ("Model", f"{config.model}, on {axes}"),
            ("Source", f"{type(source).name}: {source.describe().rstrip(',')}"),
            ("Pressure", ", ".join(f"{p:g}" for p in pressures) + " Pa"),
            ("Fuel", _stream(config.fuel)),
            ("Oxidizer", _stream(config.oxidizer)),
            (
                "Progress variable",
                _weights(config.progress_variable)
                if config.progress_variable
                else "the default of the fuel's elements",
            ),
            ("Species", "all" if species == "all" else ", ".join(species) or "the progress variable's"),
            ("Grid", "; ".join(fixed + ([placed] if len(fixed) < 3 else []))),
            ("Precision", config.precision),
            ("Output", config.output),
            ("Flamelet store", str(store) if store is not None else "none"),
        ]
    )


def _states_summary(console: Console, states: StateSet) -> None:
    for p, at_p in states.pressures():
        pad = "  "
        if "P" in states.labels:
            console.line(f"{pad}at {p:g} Pa:")
            pad += "  "
        for f, group in at_p.split("heat_loss"):
            at = pad
            if "heat_loss" in states.labels:
                console.line(f"{pad}heat loss {f:g}:")
                at += "  "
            labels = group.labels
            if "chi_st" in labels and "branch" in labels:
                for name, b in (("burning", BURNING), ("unstable", UNSTABLE), ("extinguished", EXTINGUISHED)):
                    chi = labels["chi_st"][labels["branch"] == b]
                    if len(chi):
                        span = f"chi_st {chi.min():.4g} to {chi.max():.4g} 1/s"
                        console.line(f"{at}{name:12s} branch: {len(chi):4d} flamelets, {span}")
                if not np.any(labels["branch"] == UNSTABLE):
                    console.line(
                        f"{at}monotonic S-curve: no extinction or ignition, "
                        "the mixture autoignites at every chi_st"
                    )
                    continue
                chi_ext, T_ext = api.extinction(group)
                console.line(f"{at}extinction at chi_st = {chi_ext:.5g} 1/s, T_max = {T_ext:.1f} K")
                chi_ign = fpv.ignition(group)
                if chi_ign is not None:
                    console.line(
                        f"{at}autoignition: no extinguished flamelet below the ignition point, "
                        f"chi_st = {chi_ign:.4g} 1/s"
                    )
            elif "progress" in labels and "phi" in group.columns:
                phi, SL, Z = group.columns["phi"], group.columns["SL"], group.nodes
                console.line(
                    f"{at}{len(Z)} free flames, phi {phi[0]:.4g} to {phi[-1]:.4g} "
                    f"(Z {Z[0]:.4g} to {Z[-1]:.4g}), each at {len(group)} levels of progress"
                )
                k = int(np.argmax(SL))
                console.line(
                    f"{at}flame speed {SL.min():.3g} to {SL.max():.3g} m/s, the fastest at phi = {phi[k]:.4g}"
                )
                console.text(
                    f"flammability limits reached at phi = {phi[0]:.4g} and {phi[-1]:.4g}; beyond them, "
                    "the limit flames mixed with the pure streams (branch mixing)",
                    at,
                )
            else:
                console.line(f"{at}{len(group)} states")


def _cell(value: Any, width: int, spec: str) -> str:
    return "-".rjust(width) if value is None else format(value, f">{width}{spec}")


class _Progress(logging.Handler):
    """Formats chemtab's log records: progress events as sections and rows, warnings on stderr."""

    def __init__(self, console: Console, verbose: bool):
        super().__init__(logging.DEBUG)
        self.console, self.verbose = console, verbose
        self.stage: str | None = None
        self.rows = 0
        self.phases: list[tuple[str, float]] = []
        self.warnings = 0

    def emit(self, record: logging.LogRecord) -> None:
        event = getattr(record, "event", None)
        fields: dict[str, Any] = getattr(record, "fields", {})
        if record.levelno >= logging.WARNING:
            self.warnings += 1
            self.console.warning(record.getMessage())
        elif event == "state":
            self._state(fields)
        elif event == "grid":
            self._grid(fields)
        elif event == "phase":
            self._phase(fields)
        elif event == "note":
            self.console.note(record.getMessage())
        elif self.verbose:
            self.console.line(f"  {record.name}: {record.getMessage()}")

    def _open(self, stage: str, header: str, units: str) -> None:
        if self.stage != stage:
            self.stage, self.rows = stage, 0
            self.console.section(STAGES[stage.split(" ")[0]])
            self.console.line(header)
            self.console.line(units.rstrip())

    def _state(self, f: dict[str, Any]) -> None:
        if "phi" in f:
            self._open(
                f["stage"],
                f"  {'#':>5}  {'phi':>8}  {'S_L':>9}  {'T_max':>8}  {'burns':>5}  {'elapsed':>9}",
                f"  {'':>5}  {'':>8}  {'m/s':>9}  {'K':>8}",
            )
            self.rows += 1
            self.console.line(
                f"  {self.rows:>5}  {f['phi']:>8.4g}  {_cell(f.get('SL'), 9, '.4g')}  "
                f"{_cell(f.get('T_max'), 8, '.1f')}  {'yes' if f.get('burns') else 'no':>5}  "
                f"{duration(f['elapsed']):>9}"
            )
            return
        heat = f.get("heat_loss") is not None
        self._open(
            f["stage"] + (" heat" if heat else ""),
            f"  {'#':>5}  {'branch':<12}  {'chi_st':>10}  {'T_max':>8}  {'iter':>4}  {'elapsed':>9}"
            + ("  heat loss" if heat else ""),
            f"  {'':>5}  {'':<12}  {'1/s':>10}  {'K':>8}",
        )
        self.rows += 1
        self.console.line(
            f"  {self.rows:>5}  {f['branch']:<12}  {f['chi_st']:>10.4e}  {f['T_max']:>8.1f}  "
            f"{_cell(f.get('iterations'), 4, 'd')}  {duration(f['elapsed']):>9}"
            + (f"  {f['heat_loss']:>9.3g}" if heat else "")
        )

    def _grid(self, f: dict[str, Any]) -> None:
        if self.stage != "grid":
            self.stage = "grid"
            self.console.section("Grid")
            self.console.line(
                f"  {'iteration':>9}  {'Z':>5}  {'SZ':>5}  {'LAMBDA':>6}  {'memory':>10}  {'error':>7}  field"
            )
        n = f["nodes"]
        self.console.line(
            f"  {f['iteration']:>9}  {n['Z']:>5}  {n['SZ']:>5}  {n['LAMBDA']:>6}  {size(f['memory']):>10}  "
            f"{percent(f['error']):>7}  {f['field']}"
        )

    def _phase(self, f: dict[str, Any]) -> None:
        self.phases.append((f["name"], f["seconds"]))
        if f["name"] == "states":
            states = f["states"]
            stage = "flames" if "progress" in states.labels else "S-curve"
            if self.stage not in (stage, stage + " heat"):
                self.console.section(STAGES[stage])
                self.console.line("  read from the flamelet store")
            self.console.line()
            _states_summary(self.console, states)
            self.stage = None


def _setup(console: Console, verbose: bool) -> _Progress:
    handler = _Progress(console, verbose)
    log = logging.getLogger("chemtab")
    log.addHandler(handler)
    log.setLevel(logging.DEBUG if verbose else logging.WARNING if console.quiet else logging.INFO)
    return handler


def _mechanism(name: str) -> str:
    gas = ct.Solution(str(api.mechanism_file(name)))
    return f"{name}: {gas.n_species} species, {gas.n_reactions:,} reactions"


def _table_section(console: Console, config: Config, result: api.Result) -> float:
    report, table = result.report, result.table
    fields = table.fields
    C_range = float(np.max(fields["C_MAX"].values) - np.min(fields["C_MIN"].values)) or 1.0
    moved = report.adjustment > 1e-9 * C_range
    along, kept = (
        ("through each flame", "state") if config.model == "fpi" else ("along the S-curve", "flamelet")
    )
    console.section("Table")
    console.item("Nodes", " x ".join(f"{len(a.nodes)} {name}" for name, a in table.axes.items()))
    if config.monotone_progress:
        console.item("Progress variable", f"every {kept} kept; C adjusted to rise {along}")
        console.item(
            "",
            f"in {int(np.count_nonzero(moved)):,} of {moved.size:,} columns, by at most "
            f"{100 * float(np.max(report.adjustment)) / C_range:.2g}% of the range of C",
        )
    else:
        console.item(
            "Progress variable",
            f"every {kept} kept; C not adjusted (table.monotone_progress = false): columns ordered by C",
        )
    errors = sorted(report.interpolation_error.items(), key=lambda kv: -kv[1])
    controlling = [(n, e) for n, e in errors if n in report.controlled]
    largest = controlling[0][1] if controlling else 0.0
    if controlling:
        met = "within" if largest <= config.tolerance else "above"
        console.item(
            "Largest error",
            f"{percent(largest)} ({controlling[0][0]}), {met} the tolerance {percent(config.tolerance)}",
        )
    console.line("  Interpolation error, the largest relative to each field's range:")
    for heading, listed in (
        ("controlling", controlling),
        ("not controlling", [(n, e) for n, e in errors if n not in report.controlled]),
    ):
        for k in range(0, len(listed), 6):
            console.item(
                f"  {heading if k == 0 else ''}", ", ".join(f"{n} {e:.2g}" for n, e in listed[k : k + 6])
            )
    return largest


def _off_table_section(console: Console, config: Config, result: api.Result) -> None:
    off = result.off_table
    premixed = config.model == "fpi"
    where = ", ".join(
        f"{k} = {fpi.BRANCHES.get(int(v), v)}" if premixed and k == "branch" else f"{k} = {v:.4g}"
        for k, v in off.labels.items()
    )
    fold, folds = ("FPI_FOLD", "C falls back through the flame") if premixed else ("FPV_FOLD", "C folds back")
    curve = "flame" if premixed else "S-curve"
    tol = 100 * api.OFF_TABLE_TOLERANCE
    verdict = "within" if off.within else "NOT within"
    console.section("Off-table check", "passed" if off.passed else "FAILED")
    console.text(
        f"worst state at {where}: T0 within {100 * off.error:.2f}% of its peak, {verdict} {tol:.1f}%"
    )
    if not off.within and off.labeled <= api.OFF_TABLE_TOLERANCE:
        if off.ambiguity > api.OFF_TABLE_TOLERANCE:
            console.text(
                f"{fold}: there {folds}; another state of the {curve} with its (Z, C) differs by "
                f"{100 * off.ambiguity:.2g}% of its peak T, and the table's C is adjusted by "
                f"{100 * off.adjustment:.2g}% of the range of C"
            )
        else:
            console.text(
                f"{fold}: there {folds} and the table's C is adjusted by "
                f"{100 * off.adjustment:.2g}% of the range of C; no other state of the {curve} with its "
                f"(Z, C) differs by more than {100 * off.ambiguity:.2g}% of its peak T"
            )
        console.text(
            f"no (Z, C) table can miss this {curve} by less than {100 * off.bound:.2g}% somewhere; where C "
            f"labels the states, within {100 * off.labeled:.2f}% (at near-ties of C within a LAMBDA cell, "
            f"{100 * off.near:.2f}% from the temperatures they tie); elsewhere {100 * off.excess:.2f}% "
            "beyond twice that"
        )
        if off.passed:
            console.text(f"{off.cause}")


def _summary(
    console: Console,
    progress: _Progress,
    path: Path,
    store: Path | None,
    config: Config,
    result: api.Result,
    largest: float,
    wall: float,
) -> None:
    off = result.off_table
    console.section("Summary", duration(wall))
    met = "within" if largest <= config.tolerance else "above"
    rows = [
        ("Table", f"{path}, {size(path.stat().st_size)}, {config.precision}"),
        ("Largest error", f"{percent(largest)}, {met} the tolerance {percent(config.tolerance)}"),
        (
            "Off-table check",
            f"{'passed' if off.passed else 'FAILED'}, T0 within {100 * off.error:.2f}% of its peak"
            + (
                ""
                if off.within or not off.passed
                else (", at FPI_FOLD" if config.model == "fpi" else ", at FPV_FOLD")
            ),
        ),
    ]
    if store is not None and store.exists():
        rows.append(("Flamelet store", f"{store}, {size(store.stat().st_size)}"))
    peak = api.peak_memory()
    if peak is not None:
        rows.append(("Peak memory", size(peak)))
    if progress.warnings:
        rows.append(("Warnings", f"{progress.warnings}, above"))
    console.items(rows)
    console.line()
    console.table(
        ["phase", "wall time", "of the total"],
        [[name, duration(s), f"{100 * s / wall:.1f}%"] for name, s in progress.phases]
        + [["total", duration(wall), "100.0%"]],
        [False, True, True],
    )


def _run(args: argparse.Namespace) -> int:
    console = Console(quiet=args.quiet)
    progress = _setup(console, args.verbose)
    try:
        return _build(args, console, progress)
    finally:
        logging.getLogger("chemtab").removeHandler(progress)


def _build(args: argparse.Namespace, console: Console, progress: _Progress) -> int:
    started = datetime.now().astimezone()
    try:
        config = load(args.config)
        store = api.store_path(config, args.output) if not args.no_store else None
        _banner(
            console,
            [
                ("Input", args.config),
                ("Mechanism", _mechanism(config.mechanism)),
                ("Cantera, Python", f"{ct.__version__}, {platform.python_version()}"),
                ("Started", started.strftime("%Y-%m-%d %H:%M:%S %Z")),
            ],
        )
        given = config.memory_limit is not None
        config = replace(config, memory_limit=api.memory_limit(config))
        _case(console, config, store, given)
        result, problems = api.run(config, args.output, store=not args.no_store)
    except ConfigError as e:
        console.error(f"{args.config}: {e}")
        return 1
    wall = (datetime.now().astimezone() - started).total_seconds()
    path = Path(args.output or config.output)
    largest = _table_section(console, config, result)
    _off_table_section(console, config, result)
    _summary(console, progress, path, store, config, result, largest, wall)
    console.line()
    off = result.off_table
    if not off.passed:
        console.error(f"{path} fails the off-table check: {off.cause}")
        return 1
    if problems:
        console.error(f"{path} fails the table format's checks:")
        for problem in problems:
            console.error(f"  {problem}")
        return 1
    unread = mallard.unread(path)
    if unread:
        console.result(
            f"wrote {path}; it passes every check of the table format, but Mallard does not read yet"
        )
        console.result(f"  {', '.join(unread)}")
    else:
        console.result(f"wrote {path}; it passes every check of Mallard's table format")
    return 0


def _check(args: argparse.Namespace) -> int:
    console = Console(quiet=args.quiet)
    _banner(console, [("Tables", ", ".join(args.tables))])
    console.section("Check")
    rows, failed = [], []
    for path in args.tables:
        problems = mallard.check(path)
        if problems:
            failed.append((path, problems))
            rows.append([path, "-", f"{len(problems)} problems"])
            continue
        unread = mallard.unread(path)
        result = "valid" + (f"; Mallard does not read yet: {', '.join(unread)}" if unread else "")
        rows.append([path, size(Path(path).stat().st_size), result])
    console.table(["table", "size", "result"], rows, [False, True, False])
    for path, problems in failed:
        console.error(f"{path}: {len(problems)} problems")
        for p in problems:
            console.error(f"  {p}")
    console.line()
    console.result(f"{len(args.tables) - len(failed)} of {len(args.tables)} valid")
    return 1 if failed else 0


def _text(value: Any) -> str:
    return value.decode() if isinstance(value, bytes) else str(value)


def _info(args: argparse.Namespace) -> int:
    console = Console()
    path = Path(args.table)
    with h5py.File(path, "r") as f:
        a = f.attrs
        _banner(console, [("Table", str(path))])
        console.section("Table")
        rows = [
            ("Format", f"{_text(a.get('format'))} version {a.get('version')}"),
            ("Model", _text(a.get("model"))),
            ("Thermodynamics", _text(a.get("thermodynamics"))),
        ]
        if "pressure" in a:
            rows.append(("Pressure", f"{float(a['pressure']):g} Pa"))
        md = f.get("model_data")
        if md is not None:
            rows.append(("Transport", _text(md.attrs.get("transport"))))
            rows.append(("Z_st", f"{float(md.attrs.get('stoichiometric_mixture_fraction')):.6g}"))
            if "progress_variable" in md:
                weights = {k: float(v) for k, v in md["progress_variable"].attrs.items()}
                rows.append(("Progress variable", _weights(weights)))
        rows.append(("Size", size(path.stat().st_size)))
        unread = mallard.unread(path)
        if unread:
            rows.append(("Mallard", f"does not read yet: {', '.join(unread)}"))
        console.items(rows)
        console.section("Axes")
        console.table(
            ["axis", "nodes", "from", "to", "transform"],
            [
                [name, str(d.shape[0]), f"{d[0]:.4g}", f"{d[-1]:.4g}", _text(d.attrs.get("transform"))]
                for name, d in ((_text(n), f["axes"][_text(n)]) for n in a.get("axes", []))
            ],
            [False, True, True, True, False],
        )
        console.section("Fields")
        console.table(
            ["field", "units", "on", "type"],
            [
                [
                    name,
                    _text(d.attrs.get("units")),
                    ", ".join(_text(s) for s in d.attrs.get("axes", [])),
                    str(d.dtype),
                ]
                for name, d in f.get("fields", {}).items()
            ],
            [False, False, False, False],
        )
        pr = f.get("provenance")
        if pr is not None:
            console.section("Provenance")
            rows = []
            gen, mech = pr.get("generator"), pr.get("mechanism")
            if gen is not None:
                rows.append(("Made by", f"{_text(gen.attrs.get('name'))} {_text(gen.attrs.get('version'))}"))
            rows.append(("Created", _text(pr.attrs.get("created"))))
            if mech is not None:
                rows.append(("Mechanism", _text(mech.attrs.get("name"))))
                rows.append(("SHA-256", _text(mech.attrs.get("sha256"))))
            console.items(rows)
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point of the chemtab command; returns the exit status."""
    parser = argparse.ArgumentParser(prog="chemtab", description="Chemistry tables for CFD.")
    parser.add_argument("--version", action="version", version=f"chemtab {VERSION}")
    sub = parser.add_subparsers(dest="command", required=True)
    output = argparse.ArgumentParser(add_help=False)
    loudness = output.add_mutually_exclusive_group()
    loudness.add_argument(
        "-q", "--quiet", action="store_true", help="print only warnings, errors and the result"
    )
    loudness.add_argument(
        "-v", "--verbose", action="store_true", help="also print the solvers' debug messages"
    )
    p = sub.add_parser("init", help="write a sample input file")
    p.add_argument("preset", choices=sorted(PRESETS))
    p.add_argument("-o", "--output", default="chemtab.toml")
    p.add_argument("--force", action="store_true", help="overwrite an existing file")
    p.set_defaults(func=_init)
    p = sub.add_parser(
        "run", parents=[output], help="solve the flamelets, build the table, write and check it"
    )
    p.add_argument("config")
    p.add_argument("-o", "--output", help="the table's path, instead of table.output")
    p.add_argument("--no-store", action="store_true", help="neither read nor write the flamelet store")
    p.set_defaults(func=_run)
    p = sub.add_parser("check", parents=[output], help="check tables against Mallard's table format")
    p.add_argument("tables", nargs="+")
    p.set_defaults(func=_check)
    p = sub.add_parser("info", help="print a table's tags, axes, fields and provenance")
    p.add_argument("table")
    p.set_defaults(func=_info)
    args = parser.parse_args(argv)
    status: int = args.func(args)
    return status


if __name__ == "__main__":
    sys.exit(main())
