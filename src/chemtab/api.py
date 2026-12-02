"""chemtab as a library: a Config -> its source's states, its model's table, and the table written and
checked."""

from __future__ import annotations

import hashlib
import sys
from collections.abc import Callable, Mapping
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab import fpv
from chemtab.config import Config, ConfigError, GridInput
from chemtab.grids import PARAMETERS, Grid
from chemtab.io import mallard
from chemtab.mechanism import mechanism_path
from chemtab.models import MODELS
from chemtab.solvers.counterflow_zspace import fold
from chemtab.sources import Source
from chemtab.states import StateSet, at_pressures, default_progress_variable
from chemtab.table import Field, Provenance, Table

OFF_TABLE_TOLERANCE = 0.005
REFINEMENTS = 4
FPV_LIMIT = (
    "it misses only where C does not label the state, the single-valuedness limit of FPV "
    "(docs/theory/tables.md#the-single-valuedness-limit): no grid fixes it, another progress variable may"
)


@dataclass(frozen=True)
class OffTable:
    """A state of the source's that the table does not hold, solved between two of its states or left
    out of it, compared with the table's lookup at S_Z = 0: its labels, the largest temperature error
    relative to its peak temperature, that error only at the Z where C labels the state (labeled:
    elsewhere a flamelet before it in C_st has as large a C, and the remap keeps that one), and what
    to change when it fails (cause)."""

    labels: dict[str, float]
    error: float
    labeled: float
    cause: str = "refine its grid"

    @property
    def passed(self) -> bool:
        """Whether the error is within OFF_TABLE_TOLERANCE (0.5% of the peak)."""
        return self.error <= OFF_TABLE_TOLERANCE


@dataclass(frozen=True)
class Result:
    """A built table with the states it came from (labeled P on a P axis), the build's report and the
    off-table check: the worst of the source's off-table states, on a P axis of each pressure's and
    those at the geometric mean of the widest interval of P, whose states the source solves for it."""

    table: Table
    states: StateSet
    report: fpv.Report
    off_table: OffTable


def mechanism_file(name: str) -> Path:
    """The file a mechanism name resolves to: bundled with chemtab, a path, or in Cantera's data."""
    path = Path(mechanism_path(name))
    if path.is_file():
        return path
    for directory in ct.get_data_directories():
        candidate = Path(directory) / name
        if candidate.is_file():
            return candidate
    raise ConfigError(f"mechanism {name!r} not found (bundled, as a path or in Cantera's data)")


def _version(package: str) -> str:
    try:
        return version(package)
    except PackageNotFoundError:
        return "unknown"


def provenance(config: Config) -> Provenance:
    """chemtab's version, the time, the mechanism's checksum, dependency versions and the input."""
    file = mechanism_file(config.mechanism)
    return Provenance(
        generator="chemtab",
        version=_version("chemtab"),
        created=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        mechanism=config.mechanism,
        mechanism_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
        dependencies={p: _version(p) for p in ("cantera", "numpy", "scipy", "h5py")},
        input=config.text,
    )


def store_path(config: Config, output: str | Path | None = None) -> Path | None:
    """The flamelet store of a run: config.store's path, next to the table by default, or None."""
    if config.store is False or not config.source.stores:
        return None
    if config.store is True:
        table = Path(output or config.output)
        return table.with_name(table.stem + ".flamelets.h5")
    return Path(config.store)


def grid(axis: str, given: GridInput, Z_st: float) -> Grid:
    """A fixed grid from the input, with the kind's default parameters: exponent 3, break 2 Z_st
    (0.5 off the Z axis) with half the intervals below it, smallest 1e-3."""
    kind = given.kind
    defaults = {
        "exponent": 3.0,
        "break": min(2.0 * Z_st, 0.5) if axis == "Z" else 0.5,
        "fraction": 0.5,
        "smallest": 1e-3,
    }
    parameters = {k: given.parameters.get(k, defaults[k]) for k in PARAMETERS[kind]}
    try:
        g = Grid(kind, given.nodes, parameters)
        g.nodes()
    except ValueError as e:
        raise ConfigError(f"table.grids.{axis}: {e}") from e
    return g


def build(
    config: Config, store: str | Path | None = None, log: Callable[[str], None] | None = None
) -> Result:
    """Solve the source's states and build the model's table; only the store is written.

    With a store, the source reads its states from it when they are there, resumes them when they
    were interrupted, and writes them as it solves; the table is the same as without a store. log,
    if given, gets a line per iteration of the grid's placement.

    The source's off-table states are solved once. While the worst of them misses
    OFF_TABLE_TOLERANCE, the table is placed again at a tolerance scaled by 0.8 times the ratio of
    OFF_TABLE_TOLERANCE to that error (at least a quarter), from the nodes of the placement before,
    up to REFINEMENTS times, and kept at its best; it stops when a placement lowers the error by less
    than a tenth, as when the failing state lies between two heat-loss levels or pressures, when the
    state misses only where C does not label it, which no grid fixes (OffTable.cause), and with every
    axis fixed by table.grids it is not placed again.
    """
    gas = ct.Solution(str(mechanism_file(config.mechanism)))
    for stream in (config.fuel, config.oxidizer):
        unknown = [s for s in stream.X if s not in gas.species_names]
        if unknown:
            raise ConfigError(f"species {unknown} are not in {config.mechanism}")
    weights = config.progress_variable or default_progress_variable(gas)
    unknown = [s for s in weights if s not in gas.species_names]
    if unknown:
        raise ConfigError(f"progress variable species {unknown} are not in {config.mechanism}")
    if config.species == "all":
        species = list(gas.species_names)
    else:
        species = list(config.species)
        unknown = [s for s in species if s not in gas.species_names]
        if unknown:
            raise ConfigError(f"table.species {unknown} are not in {config.mechanism}")
    prov = provenance(config)
    sources = [replace(config.source, pressure=p) for p in config.pressures or (config.source.pressure,)]
    solved = [s.solve(gas, config.mechanism, prov.mechanism_sha256, store and Path(store)) for s in sources]
    states = solved[0] if len(solved) == 1 else at_pressures(solved)
    Z_st = states.streams.Z_st if states.streams is not None else 0.5
    grids = {a: grid(a, g, Z_st) for a, g in config.grids.items()}
    extra = [_unseen(src, s, gas, weights) for src, s in zip(sources, solved, strict=True)]
    if len(sources) > 1:
        lnP = np.log([s.pressure for s in sources])
        k = int(np.argmax(np.diff(lnP)))
        between = replace(config.source, pressure=float(np.exp(0.5 * (lnP[k] + lnP[k + 1]))))
        middle = between.solve(gas, config.mechanism, prov.mechanism_sha256, store and Path(store))
        extra.append(_unseen(between, middle, gas, weights))
    tolerance = config.tolerance
    best: tuple[Table, fpv.Report, OffTable] | None = None
    start = None
    for _ in range(REFINEMENTS + 1):
        table, report = MODELS[config.model](
            gas,
            states,
            weights,
            species,
            prov,
            grids=grids,
            tolerance=tolerance,
            log=log,
            start=start,
            memory_limit=config.memory_limit * 2**30,
        )
        start = {a: table.axes[a].nodes for a in fpv.AXES}
        check = max((off_table(e, gas, table, states) for e in extra), key=lambda c: c.error)
        stalled = best is not None and check.error > 0.9 * best[2].error
        if best is None or check.error < best[2].error:
            best = (table, report, check)
        if check.passed or check.labeled <= OFF_TABLE_TOLERANCE or stalled or len(grids) == 3:
            break
        tolerance *= max(0.25, 0.8 * OFF_TABLE_TOLERANCE / check.labeled)
        if log is not None:
            log(
                f"off-table error {100 * check.error:.2f}% at "
                + ", ".join(f"{k} = {v:.4g}" for k, v in check.labels.items())
                + f": placing again at tolerance {tolerance:.3g}"
            )
    assert best is not None
    table, report, check = best
    if not check.passed:
        check = replace(check, cause=_cause(check, sources, config))
    return Result(table, states, report, check)


def _unseen(source: Source, states: StateSet, gas: ct.Solution, weights: Mapping[str, float]) -> StateSet:
    """Every state of the source's that the table does not hold: those it solves between all of
    states (Source.off_table), and the states of each heat-loss level that C does not label
    (fpv.labeled_by_C), which the table leaves out."""
    extra = source.off_table(gas, states)
    level = states.labels.get("heat_loss", np.zeros(len(states)))
    left_out = np.zeros(len(states), dtype=bool)
    for f in np.unique(level):
        at = np.flatnonzero(level == f)
        group = states.select(at)
        left_out[at] = True
        left_out[at[fpv.labeled_by_C(group, group.progress(gas, weights))]] = False
    if not left_out.any():
        return extra
    out = states.select(np.flatnonzero(left_out))
    keys = extra.labels.keys() & out.labels.keys()
    return replace(
        extra,
        T=np.concatenate([extra.T, out.T]),
        Y=np.concatenate([extra.Y, out.Y]),
        labels={k: np.concatenate([extra.labels[k], out.labels[k]]) for k in keys},
    )


def _cause(check: OffTable, sources: list[Source], config: Config) -> str:
    """What to change when refining the grid does not pass the check: the axis whose solved values
    the failing state lies between, or the grid."""
    if check.labeled <= OFF_TABLE_TOLERANCE:
        return FPV_LIMIT
    levels = getattr(config.source, "heat_loss", None)
    if levels is not None and "heat_loss" in check.labels and check.labels["heat_loss"] not in levels:
        return "the heat-loss levels are too far apart"
    if "P" in check.labels and check.labels["P"] not in [s.pressure for s in sources]:
        return "the pressures are too far apart"
    return "refine its grid"


def off_table(extra: StateSet, gas: ct.Solution, table: Table, states: StateSet | None = None) -> OffTable:
    """Compare the temperature of each state the table did not see with the table's T0 at its own Z
    and C, S_Z = 0, its pressure on a P axis (then a label P) and its enthalpy on an H_NORM axis; the
    worst of them. With the table's states, also only at the Z where C labels each (OffTable)."""
    C = extra.progress(gas, table.progress_variable)
    T0 = table.fields["T0"]
    table = replace(table, fields={**table.fields, "T0": Field(T0.values, T0.axes, T0.units)})
    P = extra.pressure if "P" in table.axes else None
    H = fpv.enthalpy(gas, extra) if "H_NORM" in table.axes else None
    checks = []
    for i in range(len(extra)):
        T = extra.T[i]
        h = None if H is None else H[i]
        looked_up = table.lookup("T0", extra.nodes, np.zeros_like(extra.nodes), C[i], P, h)
        labels = {k: float(v[i]) for k, v in extra.labels.items()}
        if P is not None:
            labels["P"] = P
        error = np.abs(looked_up - T) / np.max(T)
        labeled = error if states is None else error[_labeled_at(extra, i, C[i], states, gas, table)]
        checks.append(OffTable(labels, float(np.max(error)), float(np.max(labeled, initial=0.0))))
    return max(checks, key=lambda c: c.error)


def _labeled_at(
    extra: StateSet, i: int, C: NDArray[np.float64], states: StateSet, gas: ct.Solution, table: Table
) -> NDArray[np.bool_]:
    """Where C labels state i of extra among the table's states of its pressure and heat-loss level:
    the Z at which no flamelet before it in C_st has a C as large, so the remap would keep it; nowhere
    for a state the table leaves out (fpv.labeled_by_C)."""
    same = np.ones(len(states), dtype=bool)
    if "P" in states.labels:
        same &= np.isclose(states.labels["P"], extra.pressure)
    elif states.pressure != extra.pressure:
        same[:] = False
    if "heat_loss" in states.labels:
        f = extra.labels["heat_loss"][i]
        same &= states.labels["heat_loss"] == f
    if not same.any() or not np.array_equal(states.nodes, extra.nodes):
        return np.ones(len(extra.nodes), dtype=bool)
    group = states.select(np.flatnonzero(same))
    group_C = group.progress(gas, table.progress_variable)
    kept = fpv.labeled_by_C(group, group_C)
    left_out = np.setdiff1d(np.arange(len(group)), kept)
    if any(np.array_equal(group.Y[k], extra.Y[i]) for k in left_out):
        return np.zeros(len(extra.nodes), dtype=bool)
    group, group_C = group.select(kept), group_C[kept]
    Z_st = group.streams.Z_st if group.streams is not None else 0.5
    at = np.array([np.interp(Z_st, group.nodes, c) for c in group_C])
    before = group_C[at < np.interp(Z_st, extra.nodes, C)]
    if len(before) == 0:
        return np.ones(len(extra.nodes), dtype=bool)
    return np.asarray(C > before.max(axis=0))


def extinction(states: StateSet) -> tuple[float, float]:
    """chi_st (1/s) and peak temperature (K) at the extinction turning point of flamelets labeled by
    chi_st and branch, in the order of the S-curve, at one pressure."""
    lam, T = fold(np.log(states.labels["chi_st"]), states.labels["branch"], states.T.max(axis=1))
    return float(np.exp(lam)), T


def run(
    config: Config,
    output: str | Path | None = None,
    store: bool = True,
    log: Callable[[str], None] | None = None,
) -> tuple[Result, list[str]]:
    """Build, write and check: the result and the check's problems (empty for a valid table).

    The flamelets go to the store config.store names (store_path) unless store is False. log, if
    given, also gets the peak resident memory of the process at the end.
    """
    result = build(config, store_path(config, output) if store else None, log)
    path = Path(output or config.output)
    mallard.write(result.table, path, config.precision)
    problems = mallard.check(path)
    peak = peak_memory()
    if log is not None and peak is not None:
        log(f"peak memory {peak / 2**30:.2f} GiB")
    return result, problems


def peak_memory() -> int | None:
    """The peak resident memory of this process so far (bytes), where the platform reports it."""
    try:
        import resource
    except ImportError:
        return None
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(peak if sys.platform == "darwin" else 1024 * peak)
