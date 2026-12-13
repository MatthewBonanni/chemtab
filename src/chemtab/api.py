"""chemtab as a library: a Config -> its source's states, its model's table, and the table written and
checked."""

from __future__ import annotations

import hashlib
import sys
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab import fpi, fpv, progress
from chemtab.config import Config, ConfigError, GridInput
from chemtab.grids import PARAMETERS, Grid
from chemtab.io import mallard
from chemtab.mechanism import mechanism_path
from chemtab.models import COLUMNWISE, MODELS
from chemtab.progress import Clock
from chemtab.remap import plan
from chemtab.solvers.counterflow_zspace import fold
from chemtab.sources import Source
from chemtab.states import StateSet, at_pressures, default_progress_variable
from chemtab.system import memory_budget
from chemtab.table import Field, Provenance, Table

OFF_TABLE_TOLERANCE = 0.005
MOVED = 1e-6
REFINEMENTS = 4
FPV_FOLD = (
    "it misses only where C folds back along the S-curve, where the table adjusts C to rise or another "
    "state of the S-curve shares the state's (Z, C) at another temperature: the single-valuedness limit "
    "of FPV (docs/theory/tables.md#the-single-valuedness-limit); no grid fixes it, another progress "
    "variable may"
)
FPI_FOLD = (
    "it misses only where C falls back through a flame, where the table adjusts C to rise or another "
    "state of the flame shares the state's (Z, C) at another temperature; no grid fixes it, another "
    "progress variable may"
)


@dataclass(frozen=True)
class OffTable:
    """The source's states, flamelets and those solved between two, each compared at its own C with
    the table's lookup at S_Z = 0: the largest temperature error relative to the state's peak
    temperature (error), and the labels of the state that decides the check (off_table); at its Z of
    largest error, the largest difference in temperature from another
    state of the S-curve with its (Z, C), relative to its peak (ambiguity: what C cannot tell apart),
    and the change of C the table's adjustment made there, relative to the range of C there
    (adjustment). Over every state with its ambiguity within OFF_TABLE_TOLERANCE and its C not
    adjusted: the largest error where C labels the state, its tie within OFF_TABLE_TOLERANCE too, and
    at a near-tie, where it exceeds that, the error from the nearest temperature between the state's
    and those it ties with (labeled; off_table_errors), the latter alone (near); half the largest
    ambiguity, a lower bound on the worst error of any (Z, C) table (bound); and by how much the
    largest error elsewhere exceeds twice that bound (excess). And what to change when it fails, or
    why it errs (cause)."""

    labels: dict[str, float]
    error: float
    labeled: float
    ambiguity: float = 0.0
    adjustment: float = 0.0
    excess: float = 0.0
    bound: float = 0.0
    near: float = 0.0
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
    geometric mean of the widest interval of P, whose states the source solves for it. checked: the
    states the check compared with the table."""

    table: Table
    states: StateSet
    report: fpv.Report
    off_table: OffTable
    checked: tuple[StateSet, ...] = ()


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


def memory_limit(config: Config) -> float:
    """The largest estimated memory (GiB) the build's grid may need: table.memory_limit, or half the
    memory available now (system.memory_budget)."""
    return config.memory_limit if config.memory_limit is not None else memory_budget() / 2**30


def build(config: Config, store: str | Path | None = None) -> Result:
    """Solve the source's states and build the model's table; only the store is written.

    With a store, the source reads its states from it when they are there, resumes them when they
    were interrupted, and writes them as it solves; the table is the same as without a store. Its
    progress is reported through logging (chemtab.progress): every state solved, every iteration of
    the grid's placement, and each phase's time.

    The source's off-table states are solved once, and each pressure's are checked against its own
    S-curve, the one solved between pressures too, so that a fold of C is told apart there as at the
    table's pressures. While the worst of them misses
    OFF_TABLE_TOLERANCE where C labels it (OffTable.labeled), the table is placed again at a tolerance
    scaled by 0.8 times the ratio of OFF_TABLE_TOLERANCE to that error (at least a quarter), from the
    nodes of the placement before, up to REFINEMENTS times, and kept at its best; it stops when a
    placement lowers that error by less than a tenth, as when the failing state lies between two
    heat-loss levels or pressures, when the states miss only where C does not label them, which no
    grid fixes (OffTable.cause), and with every axis fixed by table.grids it is not placed again. A
    placement again measures every field's error between columns at fixed LAMBDA (fpv.place without
    fronts), since the states it missed lie there.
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
    controlled = None
    if config.species == "all":
        species, controlled = list(gas.species_names), list(weights)
    else:
        species = list(config.species)
        unknown = [s for s in species if s not in gas.species_names]
        if unknown:
            raise ConfigError(f"table.species {unknown} are not in {config.mechanism}")
    prov = provenance(config)
    sources = [replace(config.source, pressure=p) for p in config.pressures or (config.source.pressure,)]
    clock = Clock()
    solved = [s.solve(gas, config.mechanism, prov.mechanism_sha256, store and Path(store)) for s in sources]
    states = solved[0] if len(solved) == 1 else at_pressures(solved)
    progress.phase("states", clock(), states=states)
    clock = Clock()
    Z_st = states.streams.Z_st if states.streams is not None else 0.5
    grids = {a: grid(a, g, Z_st) for a, g in config.grids.items()}
    columnwise = config.model in COLUMNWISE
    if columnwise:
        checked = [
            (e, None)
            for src, s in zip(sources, solved, strict=True)
            for e in (src.off_table(gas, s), fpi.mixing_checks(gas, s))
        ]
    else:
        checked = [(_unseen(src, s, gas), s) for src, s in zip(sources, solved, strict=True)]
    if len(sources) > 1 and not columnwise:
        lnP = np.log([s.pressure for s in sources])
        k = int(np.argmax(np.diff(lnP)))
        between = replace(config.source, pressure=float(np.exp(0.5 * (lnP[k] + lnP[k + 1]))))
        middle = between.solve(gas, config.mechanism, prov.mechanism_sha256, store and Path(store))
        checked.append((_unseen(between, middle, gas), middle))
    progress.phase("off-table states", clock())
    clock = Clock()
    tolerance = config.tolerance
    limit = memory_limit(config) * 2**30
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
            controlled=controlled,
            start=start,
            memory_limit=limit,
            monotone=config.monotone_progress,
            fronts=start is None,
        )
        start = {a: table.axes[a].nodes for a in fpv.AXES}
        check = _worst(
            [
                off_table_columns(e, gas, table) if columnwise else off_table(e, gas, table, s)
                for e, s in checked
            ]
        )
        stalled = best is not None and check.labeled > 0.9 * best[2].labeled
        if best is None or check.labeled < best[2].labeled:
            best = (table, report, check)
        if check.passed or check.labeled <= OFF_TABLE_TOLERANCE or stalled or len(grids) == 3:
            break
        tolerance *= max(0.25, 0.8 * OFF_TABLE_TOLERANCE / check.labeled)
        progress.report(
            "note",
            "off-table error %.2f%% at %s: placing the grid again at the tolerance %.2g%%",
            100 * check.error,
            ", ".join(f"{k} = {v:.4g}" for k, v in check.labels.items()),
            100 * tolerance,
        )
    progress.phase("grid and table", clock())
    assert best is not None
    table, report, check = best
    if not check.within:
        cause = _column_cause(check, states) if columnwise else _cause(check, sources, config)
        check = replace(check, cause=cause)
    return Result(table, states, report, check, tuple(e for e, _ in checked))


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


def _column_cause(check: OffTable, states: StateSet) -> str:
    """What to change when refining the grid does not pass a column-wise check: the flames' spacing
    in phi when the failing state is a flame between two solved ones, the levels' when it is a
    solved flame between two levels of progress, or the grid."""
    if check.labeled <= OFF_TABLE_TOLERANCE:
        return FPI_FOLD
    phi, level = check.labels.get("phi"), check.labels.get("progress")
    if check.labels.get("branch", fpi.FLAME) != fpi.FLAME or phi is None:
        return "refine its grid"
    if not np.any(states.columns.get("phi", np.zeros(0)) == phi):
        return "the flames are too far apart in phi: a smaller source.phi_factor"
    if level is not None and not np.any(states.labels.get("progress", np.zeros(0)) == level):
        return "the levels of progress are too far apart: a larger source.levels"
    return "refine its grid"


def off_table_columns(extra: StateSet, gas: ct.Solution, table: Table) -> OffTable:
    """The OffTable of column-wise states extra, each node one flame or mixing column at its own Z,
    every state compared at its own Z and C with the table's lookup at S_Z = 0, relative to the
    column's peak temperature. In each column, in the order of progress: the largest difference in
    temperature from the column where its C is the state's (ambiguity), and the change of C the
    table's adjustment makes (remap.plan), relative to the column's range of C (adjustment). Where
    either exceeds OFF_TABLE_TOLERANCE or MOVED, C does not label the state; labeled is the largest
    error elsewhere, bound half the largest ambiguity, and excess how much the largest error where C
    does not label it exceeds twice that. The labels: the state's, and its column's Z, phi and
    branch (fpi.FLAME or fpi.MIXING)."""
    C = extra.progress(gas, table.progress_variable)
    T = extra.T
    looked_up = table.lookup("T0", np.broadcast_to(extra.nodes, C.shape), np.zeros_like(C), C)
    peak = T.max(axis=0)
    error = np.abs(looked_up - T) / peak
    ambiguity, shift = np.zeros_like(error), np.zeros_like(error)
    rows = np.argsort(extra.labels["progress"], kind="stable") if "progress" in extra.labels else None
    for j in range(len(extra.nodes)):
        idx = np.arange(len(extra)) if rows is None else rows
        c, t = C[idx, j], T[idx, j]
        a, b = c[:-1, None] - c[None, :], c[1:, None] - c[None, :]
        crosses = (a * b <= 0.0) & (a != b)
        w = np.where(crosses, a / np.where(a != b, a - b, 1.0), 0.0)
        T_root = t[:-1, None] + w * (t[1:, None] - t[:-1, None])
        ambiguity[idx, j] = np.where(crosses, np.abs(T_root - t[None, :]), 0.0).max(axis=0) / peak[j]
        span = float(np.max(c) - np.min(c))
        if span > 0.0 and table.progress_adjustment > 0.0:
            k, fit, _ = plan(c, t)
            shift[idx[k], j] = np.abs(fit - c[k]) / span
    fold = (ambiguity > OFF_TABLE_TOLERANCE) | (shift > MOVED)
    measured = np.where(fold, -1.0, error)
    labeled = float(np.max(measured, initial=0.0))
    decisive = measured if labeled > OFF_TABLE_TOLERANCE else error
    i, j = (int(n) for n in np.unravel_index(int(np.argmax(decisive)), error.shape))
    labels = {k: float(v[i]) for k, v in extra.labels.items()}
    labels["Z"] = float(extra.nodes[j])
    labels.update({k: float(extra.columns[k][j]) for k in ("phi", "branch") if k in extra.columns})
    bound = 0.5 * float(np.max(ambiguity))
    return OffTable(
        labels,
        float(np.max(error)),
        labeled,
        float(ambiguity[i, j]),
        float(shift[i, j]),
        max(0.0, float(np.max(error[fold], initial=0.0)) - 2.0 * bound),
        bound,
    )


@dataclass(frozen=True)
class Errors:
    """At every node of every state (n, n_points), relative to the state's peak temperature: the
    error of the table's T0 at the state's own Z and C, S_Z = 0, its pressure on a P axis and its
    enthalpy on an H_NORM axis (error); and with the table's states, else zeros: the ambiguity of C
    there (_ties), the change of the state's C the adjustment makes, relative to the range of C there
    (shift), the tie (_ties) and the error from the nearest temperature between the state's and those
    it ties with (near)."""

    error: NDArray[np.float64]
    ambiguity: NDArray[np.float64]
    shift: NDArray[np.float64]
    tie: NDArray[np.float64]
    near: NDArray[np.float64]


def off_table_errors(
    extra: StateSet, gas: ct.Solution, table: Table, states: StateSet | None = None
) -> Errors:
    """The Errors of the states extra against the table, with the states of their S-curve: the
    table's, or at a pressure between the table's, those the source solves there."""
    C = extra.progress(gas, table.progress_variable)
    T0 = table.fields["T0"]
    table = replace(table, fields={**table.fields, "T0": Field(T0.values, T0.axes, T0.units)})
    P = extra.pressure if "P" in table.axes else None
    H = fpv.enthalpy(gas, extra) if "H_NORM" in table.axes else None
    error, ambiguity, shift, tie, near = (np.zeros(extra.T.shape) for _ in range(5))
    zeros = np.zeros_like(extra.nodes)
    for i in range(len(extra)):
        h = None if H is None else H[i]
        looked_up = table.lookup("T0", extra.nodes, zeros, C[i], P, h)
        peak = np.max(extra.T[i])
        error[i] = np.abs(looked_up - extra.T[i]) / peak
        near[i] = error[i]
        group = None if states is None else _group(extra, i, states)
        if group is not None:
            ambiguity[i], tie[i], below, above = _ties(extra, i, C[i], group, gas, table, P, h)
            near[i] = np.maximum(np.maximum(below - looked_up, looked_up - above), 0.0) / peak
            shift[i] = _shifts(extra, i, C[i], group, gas, table)
    return Errors(error, ambiguity, shift, tie, near)


def off_table(extra: StateSet, gas: ct.Solution, table: Table, states: StateSet | None = None) -> OffTable:
    """The states' largest error by off_table_errors and, with the table's states, the rest of
    OffTable; the labels (and P on a P axis), ambiguity and adjustment are those of the state that
    decides the check: the worst where C labels it, or ties, when that misses OFF_TABLE_TOLERANCE,
    which a grid or closer levels can fix, else the worst."""
    e = off_table_errors(extra, gas, table, states)
    error, ambiguity, shift = e.error, e.ambiguity, e.shift
    fold = (ambiguity > OFF_TABLE_TOLERANCE) | (shift > MOVED)
    tied = ~fold & (e.tie > OFF_TABLE_TOLERANCE)
    measured = np.where(fold, -1.0, np.where(tied, e.near, error))
    labeled = float(np.max(measured, initial=0.0))
    decisive = measured if labeled > OFF_TABLE_TOLERANCE else error
    i, j = np.unravel_index(int(np.argmax(decisive)), error.shape)
    labels = {k: float(v[i]) for k, v in extra.labels.items()}
    if "P" in table.axes:
        labels["P"] = extra.pressure
    bound = 0.5 * float(np.max(ambiguity))
    excess = max(0.0, float(np.max(error[fold], initial=0.0)) - 2.0 * bound)
    return OffTable(
        labels,
        float(np.max(error)),
        labeled,
        float(ambiguity[i, j]),
        float(shift[i, j]),
        excess,
        bound,
        float(np.max(e.near[tied], initial=0.0)),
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


def _ties(
    extra: StateSet,
    i: int,
    C: NDArray[np.float64],
    group: StateSet,
    gas: ct.Solution,
    table: Table,
    P: float | None,
    H: NDArray[np.float64] | None,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """At each Z, with the S-curve piecewise linear between group's states and state i in S-curve
    order: the largest difference in temperature between state i and the S-curve where its C is the
    state's (ambiguity: zero where C labels it), and where the S-curve passes again through the cell
    of the table's grid that holds the state (tie), relative to its peak temperature; and the least
    and largest temperature of the state and those passes (K).

    The lookup is linear across the cell, in Z between two table columns and in C between two LAMBDA
    nodes, so in neither column can it follow two passes of the S-curve through the cell: such states
    are near-ties of C at the table's resolution, and an exact tie, where a pass reaches the state's
    own C, is the limit of a cell of no width. In each column whose weight is not zero, the S-curve
    (piecewise linear in Z between the source's nodes, as the table holds it) passes through the
    cell's LAMBDA interval, C_MIN + LAMBDA (C_MAX - C_MIN) there, in runs; the run through state i
    there is its own, the others tie with it."""
    both, k = _with(group, extra, i)
    c, T = both.progress(gas, table.progress_variable), both.T
    a, b = c[:-1] - C, c[1:] - C
    crosses = (a * b <= 0.0) & (a != b)
    w = np.where(crosses, a / np.where(a != b, a - b, 1.0), 0.0)
    T_root = T[:-1] + w * (T[1:] - T[:-1])
    peak = np.max(extra.T[i])
    ambiguity = np.where(crosses, np.abs(T_root - extra.T[i]), 0.0).max(axis=0) / peak

    Z, Z_table, lam = extra.nodes, table.axes["Z"].nodes, table.axes["LAMBDA"].nodes
    zeros = np.zeros_like(Z)
    C_MIN, C_MAX = table.bounds(Z, zeros, P, H)
    at = np.clip((C - C_MIN) / np.where(C_MAX > C_MIN, C_MAX - C_MIN, 1.0), 0.0, 1.0)
    m = np.clip(np.searchsorted(lam, at, side="right") - 1, 0, len(lam) - 2)
    left = np.clip(np.searchsorted(Z_table, Z, side="right") - 1, 0, len(Z_table) - 2)
    weight = (Z - Z_table[left]) / (Z_table[left + 1] - Z_table[left])
    tie = np.zeros_like(ambiguity)
    below, above = np.array(extra.T[i], dtype=float), np.array(extra.T[i], dtype=float)
    for column, used in ((Z_table[left], weight < 1.0), (Z_table[left + 1], weight > 0.0)):
        cz = np.array([np.interp(column, Z, row) for row in c])
        Tz = np.array([np.interp(column, Z, row) for row in T])
        lo, hi = table.bounds(column, zeros, P, None if H is None else np.interp(column, Z, H))
        lo, hi = lo + lam[m] * (hi - lo), lo + lam[m + 1] * (hi - lo)
        t, low, high = other_passes(cz, Tz, k, np.minimum(lo, cz[k]), np.maximum(hi, cz[k]))
        tie = np.maximum(tie, np.where(used, t, 0.0) / peak)
        below = np.minimum(below, np.where(used, low, np.inf))
        above = np.maximum(above, np.where(used, high, -np.inf))
    return np.asarray(ambiguity), tie, below, above


def other_passes(
    c: NDArray[np.float64], T: NDArray[np.float64], k: int, lo: NDArray[np.float64], hi: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """For the curve (c, T) (n, n_columns), piecewise linear, and its point k inside lo to hi in c in
    each column: the largest difference in T from point k where the curve passes through lo to hi
    again, apart from the pass through k, and the least and largest T of point k and those passes."""
    index = np.arange(len(c))[:, None]
    outside = (c < lo) | (c > hi)
    first = np.where(outside & (index < k), index, -1).max(axis=0) + 1
    last = np.where(outside & (index > k), index, len(c)).min(axis=0) - 1
    segment = index[:-1]
    c0, c1, T0, T1 = c[:-1], c[1:], T[:-1], T[1:]
    other = (segment < first - 1) | (segment > last)
    other &= (np.maximum(c0, c1) >= lo) & (np.minimum(c0, c1) <= hi)
    flat = c1 == c0
    dc = np.where(flat, 1.0, c1 - c0)
    t_lo, t_hi = np.where(flat, 0.0, (lo - c0) / dc), np.where(flat, 1.0, (hi - c0) / dc)
    tie = np.zeros(c.shape[1:])
    below, above = np.array(T[k], dtype=float), np.array(T[k], dtype=float)
    for t in (np.minimum(t_lo, t_hi), np.maximum(t_lo, t_hi)):
        Te = T0 + np.clip(t, 0.0, 1.0) * (T1 - T0)
        tie = np.maximum(tie, np.where(other, np.abs(Te - T[k]), 0.0).max(axis=0))
        below = np.minimum(below, np.where(other, Te, np.inf).min(axis=0))
        above = np.maximum(above, np.where(other, Te, -np.inf).max(axis=0))
    return tie, below, above


def _shifts(
    extra: StateSet, i: int, C: NDArray[np.float64], group: StateSet, gas: ct.Solution, table: Table
) -> NDArray[np.float64]:
    """At each node, the change of state i's C that the adjustment of C along the S-curve (remap.plan)
    makes among group's states, relative to the range of C there; zeros for a table built without it."""
    out = np.zeros(len(extra.nodes))
    if table.progress_adjustment == 0.0:
        return out
    both, k = _with(group, extra, i)
    c = both.progress(gas, table.progress_variable)
    for j in range(len(extra.nodes)):
        span = float(np.max(c[:, j]) - np.min(c[:, j]))
        if span > 0:
            order, fit, _ = plan(c[:, j], both.T[:, j])
            out[j] = abs(fit[int(np.flatnonzero(order == k)[0])] - C[j]) / span
    return out


def extinction(states: StateSet) -> tuple[float, float]:
    """chi_st (1/s) and peak temperature (K) at the extinction turning point of flamelets labeled by
    chi_st and branch, in the order of the S-curve, at one pressure."""
    lam, T = fold(np.log(states.labels["chi_st"]), states.labels["branch"], states.T.max(axis=1))
    return float(np.exp(lam)), T


def run(config: Config, output: str | Path | None = None, store: bool = True) -> tuple[Result, list[str]]:
    """Build, write and check: the result and the check's problems (empty for a valid table).

    The flamelets go to the store config.store names (store_path) unless store is False. Writing and
    checking are reported as phases (chemtab.progress), as build's are.
    """
    result = build(config, store_path(config, output) if store else None)
    path = Path(output or config.output)
    clock = Clock()
    mallard.write(result.table, path, config.precision)
    progress.phase("write", clock())
    clock = Clock()
    problems = mallard.check(path)
    progress.phase("format check", clock())
    return result, problems


def peak_memory() -> int | None:
    """The peak resident memory of this process so far (bytes), where the platform reports it."""
    try:
        import resource
    except ImportError:
        return None
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(peak if sys.platform == "darwin" else 1024 * peak)
