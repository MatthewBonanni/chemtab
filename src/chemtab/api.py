"""chemtab as a library: a Config -> its source's states, its model's table, and the table written and
checked."""

from __future__ import annotations

import hashlib
import sys
from collections.abc import Callable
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
from chemtab.remap import adjusted
from chemtab.solvers.counterflow_zspace import fold
from chemtab.sources import Source
from chemtab.states import StateSet, at_pressures, default_progress_variable
from chemtab.table import Field, Provenance, Table

OFF_TABLE_TOLERANCE = 0.005
MOVED = 1e-6
REFINEMENTS = 4
FPV_FOLD = (
    "it misses only where C folds back along the S-curve: another state of the S-curve shares the "
    "state's (Z, C) at another temperature, and no single-valued (Z, C) table holds both, the "
    "single-valuedness limit of FPV (docs/theory/tables.md#the-single-valuedness-limit); no grid fixes it, "
    "another progress variable may"
)


@dataclass(frozen=True)
class OffTable:
    """The source's states, flamelets and those solved between two, each compared at its own C with
    the table's lookup at S_Z = 0: the largest temperature error relative to the state's peak
    temperature (error), and the labels of the state that decides the check (off_table); at its Z of
    largest error, the largest difference in temperature from another
    state of the S-curve with its (Z, C), relative to its peak (ambiguity: what C cannot tell apart),
    and the change of C the table's adjustment made there, relative to the range of C there
    (adjustment). Over every state: the largest error where C labels the state, its ambiguity within
    OFF_TABLE_TOLERANCE and its C not adjusted (labeled); half the largest ambiguity, a lower bound on
    the worst error of any (Z, C) table (bound); and by how much the largest error elsewhere exceeds
    twice that bound (excess). And what to change when it fails, or why it errs (cause)."""

    labels: dict[str, float]
    error: float
    labeled: float
    ambiguity: float = 0.0
    adjustment: float = 0.0
    excess: float = 0.0
    bound: float = 0.0
    cause: str = "refine its grid"

    @property
    def within(self) -> bool:
        """Whether every state's error is within OFF_TABLE_TOLERANCE (0.5% of its peak)."""
        return self.error <= OFF_TABLE_TOLERANCE

    @property
    def passed(self) -> bool:
        """Whether the table is within OFF_TABLE_TOLERANCE of every state wherever C labels it, and
        elsewhere within that of twice the bound: within a factor of two of the best any
        single-valued (Z, C) table can do."""
        return self.within or (self.labeled <= OFF_TABLE_TOLERANCE and self.excess <= OFF_TABLE_TOLERANCE)


@dataclass(frozen=True)
class Result:
    """A built table with the states it came from (labeled P on a P axis), the build's report and the
    off-table check: the worst of the source's states, on a P axis of each pressure's and those at the
    geometric mean of the widest interval of P, whose states the source solves for it."""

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
    OFF_TABLE_TOLERANCE where C labels it (OffTable.labeled), the table is placed again at a tolerance
    scaled by 0.8 times the ratio of OFF_TABLE_TOLERANCE to that error (at least a quarter), from the
    nodes of the placement before, up to REFINEMENTS times, and kept at its best; it stops when a
    placement lowers that error by less than a tenth, as when the failing state lies between two
    heat-loss levels or pressures, when the states miss only where C does not label them, which no
    grid fixes (OffTable.cause), and with every axis fixed by table.grids it is not placed again.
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
    extra = [_unseen(src, s, gas) for src, s in zip(sources, solved, strict=True)]
    if len(sources) > 1:
        lnP = np.log([s.pressure for s in sources])
        k = int(np.argmax(np.diff(lnP)))
        between = replace(config.source, pressure=float(np.exp(0.5 * (lnP[k] + lnP[k + 1]))))
        middle = between.solve(gas, config.mechanism, prov.mechanism_sha256, store and Path(store))
        extra.append(_unseen(between, middle, gas))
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
            monotone=config.monotone_progress,
        )
        start = {a: table.axes[a].nodes for a in fpv.AXES}
        check = _worst([off_table(e, gas, table, states) for e in extra])
        stalled = best is not None and check.labeled > 0.9 * best[2].labeled
        if best is None or check.labeled < best[2].labeled:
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
    if not check.within:
        check = replace(check, cause=_cause(check, sources, config))
    return Result(table, states, report, check)


def _worst(checks: list[OffTable]) -> OffTable:
    """The worst of several checks, with the largest labeled error, excess and bound of any of them."""
    worst = max(
        checks,
        key=lambda c: (
            c.labeled > OFF_TABLE_TOLERANCE,
            c.labeled if c.labeled > OFF_TABLE_TOLERANCE else c.error,
        ),
    )
    return replace(
        worst,
        error=max(c.error for c in checks),
        labeled=max(c.labeled for c in checks),
        excess=max(c.excess for c in checks),
        bound=max(c.bound for c in checks),
    )


def _unseen(source: Source, states: StateSet, gas: ct.Solution) -> StateSet:
    """Every state of the source's, at its true C: those it solves between all of states
    (Source.off_table) and every flamelet of states, whose C the table's adjustment may have moved."""
    extra = source.off_table(gas, states)
    keys = extra.labels.keys() & states.labels.keys()
    return replace(
        extra,
        T=np.concatenate([extra.T, states.T]),
        Y=np.concatenate([extra.Y, states.Y]),
        labels={k: np.concatenate([extra.labels[k], states.labels[k]]) for k in keys},
    )


def _cause(check: OffTable, sources: list[Source], config: Config) -> str:
    """What to change when refining the grid does not pass the check: the axis whose solved values
    the failing state lies between, or the grid."""
    if check.labeled <= OFF_TABLE_TOLERANCE:
        return FPV_FOLD
    levels = getattr(config.source, "heat_loss", None)
    if levels is not None and "heat_loss" in check.labels and check.labels["heat_loss"] not in levels:
        return "the heat-loss levels are too far apart"
    if "P" in check.labels and check.labels["P"] not in [s.pressure for s in sources]:
        return "the pressures are too far apart"
    return "refine its grid"


def off_table_errors(
    extra: StateSet, gas: ct.Solution, table: Table, states: StateSet | None = None
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """At every node of every state, the error of the table's T0 at the state's own Z and C, S_Z = 0,
    its pressure on a P axis and its enthalpy on an H_NORM axis, relative to the state's peak
    temperature; and with the table's states, the ambiguity of C there and the change of its C the
    adjustment makes, relative to the range of C there (OffTable), else zeros: three arrays
    (n, n_points)."""
    C = extra.progress(gas, table.progress_variable)
    T0 = table.fields["T0"]
    table = replace(table, fields={**table.fields, "T0": Field(T0.values, T0.axes, T0.units)})
    P = extra.pressure if "P" in table.axes else None
    H = fpv.enthalpy(gas, extra) if "H_NORM" in table.axes else None
    error, ambiguity, shift = (np.zeros(extra.T.shape) for _ in range(3))
    for i in range(len(extra)):
        h = None if H is None else H[i]
        looked_up = table.lookup("T0", extra.nodes, np.zeros_like(extra.nodes), C[i], P, h)
        error[i] = np.abs(looked_up - extra.T[i]) / np.max(extra.T[i])
        group = None if states is None else _group(extra, i, states)
        if group is not None:
            ambiguity[i] = _ambiguity(extra, i, C[i], group, gas, table)
            shift[i] = _shifts(extra, i, C[i], group, gas, table)
    return error, ambiguity, shift


def off_table(extra: StateSet, gas: ct.Solution, table: Table, states: StateSet | None = None) -> OffTable:
    """The states' largest error by off_table_errors and, with the table's states, the rest of
    OffTable; the labels (and P on a P axis), ambiguity and adjustment are those of the state that
    decides the check: the worst where C labels it when that misses OFF_TABLE_TOLERANCE, which a grid
    or closer levels can fix, else the worst."""
    error, ambiguity, shift = off_table_errors(extra, gas, table, states)
    fold = (ambiguity > OFF_TABLE_TOLERANCE) | (shift > MOVED)
    labeled = float(np.max(error[~fold], initial=0.0))
    decisive = np.where(~fold, error, -1.0) if labeled > OFF_TABLE_TOLERANCE else error
    i, j = np.unravel_index(int(np.argmax(decisive)), error.shape)
    labels = {k: float(v[i]) for k, v in extra.labels.items()}
    if "P" in table.axes:
        labels["P"] = extra.pressure
    bound = 0.5 * float(np.max(ambiguity))
    excess = max(0.0, float(np.max(error[fold], initial=0.0)) - 2.0 * bound)
    return OffTable(
        labels, float(np.max(error)), labeled, float(ambiguity[i, j]), float(shift[i, j]), excess, bound
    )


def _group(extra: StateSet, i: int, states: StateSet) -> StateSet | None:
    """The table's states of the pressure and heat-loss level of state i of extra, on its nodes, or
    None."""
    same = np.ones(len(states), dtype=bool)
    if "P" in states.labels:
        same &= np.isclose(states.labels["P"], extra.pressure)
    elif states.pressure != extra.pressure:
        same[:] = False
    if "heat_loss" in states.labels:
        same &= states.labels["heat_loss"] == extra.labels["heat_loss"][i]
    if not same.any() or not np.array_equal(states.nodes, extra.nodes):
        return None
    return states.select(np.flatnonzero(same))


def _with(group: StateSet, extra: StateSet, i: int) -> tuple[StateSet, int]:
    """The states of group in S-curve order with state i of extra inserted where it belongs, and
    where: between the two neighbors of its branch whose chi_st bracket its own and whose mean is
    nearest its composition (a branch can bracket it more than once where it folds back in chi_st),
    or at either end of its branch."""
    ordered = group.select(fpv.s_curve_order(group))
    chi, branch = ordered.labels["chi_st"], ordered.labels["branch"]
    x, b = extra.labels["chi_st"][i], extra.labels["branch"][i]
    mine = np.flatnonzero(branch == b)
    best, k = np.inf, int(mine[-1]) + 1 if len(mine) else len(ordered)
    for p in mine[:-1]:
        if (chi[p] - x) * (chi[p + 1] - x) <= 0.0:
            gap = float(np.sum((0.5 * (ordered.Y[p] + ordered.Y[p + 1]) - extra.Y[i]) ** 2))
            if gap < best:
                best, k = gap, int(p) + 1
    if not np.isfinite(best) and len(mine):
        k = int(mine[0]) if abs(chi[mine[0]] - x) < abs(chi[mine[-1]] - x) else int(mine[-1]) + 1
    keys = ordered.labels.keys() & extra.labels.keys()
    both = replace(
        ordered,
        T=np.insert(ordered.T, k, extra.T[i], axis=0),
        Y=np.insert(ordered.Y, k, extra.Y[i], axis=0),
        labels={key: np.insert(ordered.labels[key], k, extra.labels[key][i]) for key in keys},
    )
    return both, k


def _ambiguity(
    extra: StateSet, i: int, C: NDArray[np.float64], group: StateSet, gas: ct.Solution, table: Table
) -> NDArray[np.float64]:
    """At each Z, the largest difference in temperature between state i and the states of the S-curve,
    piecewise linear between group's states and it in S-curve order, with its C there, relative to
    its peak temperature: zero where C labels it."""
    both, _ = _with(group, extra, i)
    c, T = both.progress(gas, table.progress_variable), both.T
    a, b = c[:-1] - C, c[1:] - C
    crosses = (a * b <= 0.0) & (a != b)
    w = np.where(crosses, a / np.where(a != b, a - b, 1.0), 0.0)
    T_root = T[:-1] + w * (T[1:] - T[:-1])
    gap = np.where(crosses, np.abs(T_root - extra.T[i]), 0.0)
    return np.asarray(gap.max(axis=0) / np.max(extra.T[i]))


def _shifts(
    extra: StateSet, i: int, C: NDArray[np.float64], group: StateSet, gas: ct.Solution, table: Table
) -> NDArray[np.float64]:
    """At each node, the change of state i's C that the adjustment of C along the S-curve
    (remap.adjusted) makes among group's states, relative to the range of C there; zeros for a table
    built without it."""
    out = np.zeros(len(extra.nodes))
    if table.progress_adjustment == 0.0:
        return out
    both, k = _with(group, extra, i)
    c = both.progress(gas, table.progress_variable)
    for j in range(len(extra.nodes)):
        span = float(np.max(c[:, j]) - np.min(c[:, j]))
        if span > 0:
            out[j] = abs(adjusted(c[:, j])[k] - C[j]) / span
    return out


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
