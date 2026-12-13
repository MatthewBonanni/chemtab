"""The fpv model: flamelets in Z (a StateSet) -> a table on (Z, SZ, LAMBDA) in Mallard's format.

Every flamelet of the S-curve, closed by the mixing solution, is kept, in the order of the S-curve
(s_curve_order). Every field of every flamelet is integrated over a beta PDF in Z at each node Z and
normalized variance SZ of the table, and each (Z, SZ) column is remapped to LAMBDA between the
column's least and largest mean C, adjusted to increase along the S-curve where it folds back
(remap.plan).
Flamelets at several pressures (labeled P) give a leading axis P, logarithmic, on whose nodes the
tables share the other axes' nodes.
The report gives each field's interpolation error: the table's multilinear lookup against the
manifold at the midpoints between its nodes and at the flamelets along LAMBDA.
Only the ordering (Ordering: S_CURVE here) knows that the states are an S-curve; the fpi model
(chemtab.fpi) runs the same pipeline with the progress through premixed flames.
"""

from __future__ import annotations

import logging
from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import dataclass, field, replace
from functools import partial
from typing import Any

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.grids import Grid, split
from chemtab.manifold import UNITS, state_fields
from chemtab.pdf import beta_matrix
from chemtab.progress import report
from chemtab.remap import Columns, Window, columns, none_moved, plan
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED, UNSTABLE
from chemtab.states import StateSet
from chemtab.system import memory_budget
from chemtab.table import Axis, Field, Provenance, Stream, Table

LOG = logging.getLogger(__name__)

Array = NDArray[np.float64]


@dataclass(frozen=True)
class Report:
    """What the build did: the states in the ordering's order with their C_st = C(Z_st) and the
    source's labels (chi_st and branch for chemtab's flamelets, MIXING for the mixing solution), the
    largest change of C the adjustment made per (Z, SZ) column, and the table's interpolation error
    per field (interpolation_error) and the fields that controlled the grid's placement (controlled).
    On a P axis, the flamelets of each pressure in turn, labeled P,
    and the adjustment per (P, Z, SZ); with heat-loss levels, those of each level in turn, labeled
    heat_loss, and the adjustment per (Z, SZ, H_NORM). columns: the column labels of the manifold's
    nodes in Z, with Z itself, when its states have any (fpi: branch, FLAME or MIXING, per node)."""

    C_st: Array
    labels: dict[str, Array]
    adjustment: Array
    interpolation_error: dict[str, float]
    controlled: tuple[str, ...]
    columns: dict[str, Array] = field(default_factory=dict)


@dataclass(frozen=True)
class Evaluation:
    """A manifold at a table's nodes (Z, SZ, LAMBDA): the beta-PDF weights of every (Z, SZ) on the
    source's Z grid (n_Z, n_SZ, n_source) and the remap of every column, which give the table's values
    of one field at a time."""

    weights: Array
    columns: Columns

    @property
    def C_MIN(self) -> Array:
        """The least C of each (Z, SZ) column."""
        return self.columns.C_MIN

    @property
    def C_MAX(self) -> Array:
        """The largest C of each (Z, SZ) column."""
        return self.columns.C_MAX

    @property
    def adjustment(self) -> Array:
        """The largest change of C the adjustment makes in each (Z, SZ) column."""
        return self.columns.adjustment

    def mean(self, values: Array, rows: slice = slice(None)) -> Array:
        """Beta-PDF means of values (n_flamelets, n_source): (n_flamelets, n_Z, n_SZ), or only the
        rows of Z."""
        return _means(self.weights[rows], values)

    def __call__(self, values: Array, rows: slice = slice(None)) -> Array:
        """The table's values of a field (n_flamelets, n_source): (n_Z, n_SZ, n_LAMBDA), or only the
        rows of Z."""
        return self.columns(self.mean(values, rows), rows)


@dataclass(frozen=True)
class Manifold:
    """What the table tabulates: every field of every flamelet, in S-curve order, and their progress
    variable C, on the source's Z grid. evaluate() gives the table's values at any nodes."""

    Z: Array
    fields: dict[str, Array]
    C: Array
    monotone: bool = True
    _weights: dict[float, dict[float, Array]] = field(default_factory=dict, compare=False, repr=False)
    _plans: dict[tuple[float, float], Any] = field(default_factory=dict, compare=False, repr=False)

    def evaluate(self, Z: Array, SZ: Array, LAMBDA: Array, positions: bool = False) -> Evaluation:
        """The manifold at the nodes (Z, SZ, LAMBDA): beta-PDF means, then the remap."""
        W = np.stack([self._beta(Z, float(s)) for s in SZ], axis=1)
        T = _means(W, self.fields["T0"]) if "T0" in self.fields else None
        keys = [(float(z), float(s)) for z in Z for s in SZ]
        C = _means(W, self.C)
        return Evaluation(W, columns(C, LAMBDA, self.monotone, T, positions, (self._plans, keys)))

    def _beta(self, Z: Array, sz: float) -> Array:
        """beta_matrix(self.Z, Z, sz), each row computed once for the manifold: the placement measures
        mostly the same nodes from one grid to the next."""
        known = self._weights.setdefault(sz, {})
        keys = [float(z) for z in Z]
        new = sorted({z for z in keys if z not in known})
        if new:
            known.update(zip(new, beta_matrix(self.Z, np.array(new), sz), strict=True))
        return np.array([known[z] for z in keys]).reshape(len(keys), len(self.Z))


def _means(W: Array, values: Array) -> Array:
    """Means of values (n_flamelets, n_source) with the weights W (n_Z, n_SZ, n_source)."""
    v = np.asarray(values, dtype=float)
    return np.asarray((v @ W.reshape(-1, W.shape[-1]).T).reshape(len(v), *W.shape[:2]))


def integrate(
    fields: Mapping[str, Array], Z: Array, SZ: Array, means: Array | None = None
) -> dict[str, Array]:
    """Beta-PDF means of fields (n_flamelets, n_Z), piecewise linear on Z, at each mean (Z's nodes by
    default) and each SZ.

    Returns arrays (n_flamelets, n_means, n_SZ).
    """
    means = Z if means is None else means
    W = np.stack([beta_matrix(Z, means, float(s)) for s in SZ], axis=1).reshape(-1, len(Z))
    names = list(fields)
    stacked = np.stack([np.asarray(fields[n], dtype=float) for n in names])
    n_fl = stacked.shape[1]
    out = (stacked.reshape(-1, len(Z)) @ W.T).reshape(len(names), n_fl, len(means), len(SZ))
    return {n: out[k] for k, n in enumerate(names)}


def midpoints(x: Array) -> Array:
    """The nodes with the midpoint of every interval inserted: 2 n - 1 points."""
    out = np.empty(2 * len(x) - 1)
    out[::2] = x
    out[1::2] = 0.5 * (x[1:] + x[:-1])
    return out


AXES = ("Z", "SZ", "LAMBDA")
EXPONENTS = ("T_A", "A_GAMMA", "A_MU", "A_KAPPA_CP")
ROUND_OFF = 1e-12


def controlled_fields(manifolds: Sequence[Manifold], species: Collection[str]) -> list[str]:
    """The fields that control the grid's placement: the bounds C_MIN and C_MAX, every field but the
    exponents and the mass fractions, and the mass fractions of species, but those whose range over
    the manifolds is below ROUND_OFF: a species the streams lack, which the solver leaves at
    round-off, has no range the tolerance can be relative to."""
    fields = manifolds[0].fields
    out = ["C_MIN", "C_MAX"] + [n for n in fields if n not in EXPONENTS and not n.startswith("Y_")]
    for s in species:
        if max(float(np.ptp(m.fields[f"Y_{s}"])) for m in manifolds) >= ROUND_OFF:
            out.append(f"Y_{s}")
    return out


@dataclass(frozen=True)
class Errors:
    """A table's interpolation error: per field, the largest relative to the field's range (fields);
    per axis, in each of its intervals, the largest over the controlled fields of the error between
    nodes along that axis alone (intervals)."""

    fields: dict[str, float]
    intervals: dict[str, Array]

    def largest(self, controlled: Collection[str]) -> float:
        """The largest error of the controlled fields."""
        return max(e for name, e in self.fields.items() if name in controlled)


def interpolation_error(
    manifold: Manifold,
    axes: Mapping[str, Array],
    table: Evaluation,
    controlled: Collection[str] = (),
    block: int = 8,
    width: float = 0.0,
) -> Errors:
    """The error of the table on axes (Z, SZ, LAMBDA), multilinear, against the manifold at the
    midpoints of its intervals and, along LAMBDA, at the flamelets (_flamelet_points), relative to each
    field's range on the table's nodes, the bounds' to the range of C. Only where C labels the
    manifold: a midpoint between flamelets the adjustment of C moved (remap.Columns.labeled) holds no
    single state of the S-curve at its C, and the off-table check measures what that costs.

    table is the manifold evaluated at the nodes. The bounds C_MIN and C_MAX are interpolated on
    (Z, SZ), every other field on all three axes. The table and the manifold are evaluated one field
    and at most `block` Z intervals at a time (_block: fewer on a short Z axis, where the midpoints of
    SZ and LAMBDA would make one block larger than the table), so that memory does not grow with the
    number of fields. A field constant on the table has error 0.

    Between columns, at the midpoints in Z or SZ, where the manifold changes by more than width
    times its range within width of the point in LAMBDA, the error is the distance to the manifold's
    values within that width: a front that moves in LAMBDA from column to column, such as the
    oxidation of CO near a fold of C on the unstable branch, is blended by the multilinear lookup
    between two columns into one at a LAMBDA in between, and no grid of shared LAMBDA nodes follows
    a front that steepens without bound toward a fold. Elsewhere, and along LAMBDA within a column,
    the error is the difference. The shift is no larger than the difference, so it is computed only
    where the difference exceeds a third of width (relative to the field's range on the nodes
    measured so far) or could be the field's largest error: elsewhere the difference stands in an
    interval's error, which leaves every interval on the same side of a third of the tolerance, and
    every field's largest error is exact. place() passes its tolerance as width; 0 measures the
    difference everywhere.
    """
    Z, SZ, LAMBDA = (np.asarray(axes[a]) for a in AXES)
    names = ["C_MIN", "C_MAX", *manifold.fields]
    worst = dict.fromkeys(names, 0.0)
    low = dict.fromkeys(names, np.inf)
    high = dict.fromkeys(names, -np.inf)
    along = {n: {a: np.zeros(len(axes[a]) - 1) for a in AXES} for n in names if n in controlled}
    SZ_fine, LAMBDA_fine = midpoints(SZ), midpoints(LAMBDA)
    across: NDArray[np.bool_] | None = None

    def compare(
        name: str, coarse: Array, v: Array, i0: int, i1: int, labeled: Any = True, band: Any = None
    ) -> None:
        low[name], high[name] = min(low[name], float(np.min(coarse))), max(high[name], float(np.max(coarse)))
        interpolated = coarse
        for axis in range(v.ndim):
            interpolated = _refine(interpolated, axis)
        error = np.abs(interpolated - v)
        if band is not None:
            window, mean, steep = band
            assert across is not None
            shifted = across & (error > width / 3.0 * (high[name] - low[name]))
            _shift(error, interpolated, window, mean, steep, np.flatnonzero(shifted))
            exact = labeled & (shifted | ~across)
            level = max(worst[name], float(np.max(error, where=exact, initial=0.0)))
            _shift(
                error, interpolated, window, mean, steep, np.flatnonzero(labeled & ~exact & (error > level))
            )
        error = np.where(labeled, error, 0.0)
        worst[name] = max(worst[name], float(np.max(error)))
        if name not in along:
            return
        for axis in range(v.ndim):
            between = error[
                tuple(slice(1, None, 2) if k == axis else slice(None, None, 2) for k in range(v.ndim))
            ]
            per = np.moveaxis(between, axis, 0).reshape(between.shape[axis], -1).max(axis=1)
            target = along[name][AXES[axis]]
            if axis == 0:
                target[i0:i1] = np.maximum(target[i0:i1], per)
            else:
                np.maximum(target, per, out=target)

    block = _block(len(Z), block)
    for i0 in range(0, len(Z) - 1, block):
        i1 = min(i0 + block, len(Z) - 1)
        rows = slice(i0, i1 + 1)
        fine = manifold.evaluate(midpoints(Z[rows]), SZ_fine, LAMBDA_fine, positions=width > 0.0)
        window = fine.columns.window(LAMBDA_fine, width) if width > 0.0 else None
        if across is None or across.shape[0] != 2 * (i1 - i0) + 1:
            across = np.zeros((2 * (i1 - i0) + 1, len(SZ_fine), len(LAMBDA_fine)), dtype=bool)
            across[1::2] = across[:, 1::2] = True
        compare("C_MIN", table.C_MIN[rows], fine.C_MIN, i0, i1)
        compare("C_MAX", table.C_MAX[rows], fine.C_MAX, i0, i1)
        mean_C = table.mean(manifold.C, rows)
        mean_T = table.mean(manifold.fields["T0"], rows) if "T0" in manifold.fields else None
        points = _flamelet_points(mean_C, mean_T, LAMBDA, table.columns, rows, manifold.monotone)
        lo = fine.columns.lo
        labeled = none_moved(fine.columns.moved, lo, lo + 1) & _clean(table.columns, rows)
        for name, values in manifold.fields.items():
            mean = table.mean(values, rows)
            coarse = table.columns(mean, rows)
            mean_fine = fine.mean(values)
            band = None
            if window is not None:
                band = (window, mean_fine, width * float(np.ptp(values)))
            compare(name, coarse, fine.columns(mean_fine), i0, i1, labeled, band)
            largest, per = points.error(coarse, mean)
            worst[name] = max(worst[name], largest)
            if name in along:
                np.maximum(along[name]["LAMBDA"], per, out=along[name]["LAMBDA"])
    scale = {n: high[n] - low[n] for n in names}
    scale["C_MIN"] = scale["C_MAX"] = float(np.max(table.C_MAX) - np.min(table.C_MIN))
    intervals: dict[str, Array] = {a: np.zeros(len(axes[a]) - 1) for a in AXES}
    for n, per_axis in along.items():
        if scale[n] > 0:
            for a in AXES:
                np.maximum(intervals[a], per_axis[a] / scale[n], out=intervals[a])
    return Errors({n: worst[n] / scale[n] if scale[n] > 0 else 0.0 for n in names}, intervals)


@dataclass(frozen=True)
class _FlameletPoints:
    """The flamelets C labels in each (Z, SZ) column with a range of C, as flat arrays: the column,
    the flamelet, and the LAMBDA interval k and the weight t of its upper node at the flamelet's
    LAMBDA."""

    column: NDArray[np.intp]
    flamelet: NDArray[np.intp]
    k: NDArray[np.intp]
    t: Array
    n_intervals: int

    def error(self, tabulated: Array, mean: Array) -> tuple[float, Array]:
        """The largest error of the table's values (n_Z, n_SZ, n_LAMBDA) against the field's means
        (n_flamelets, n_Z, n_SZ) at the flamelets, and per LAMBDA interval."""
        per = np.zeros(self.n_intervals)
        if len(self.t) == 0:
            return 0.0, per
        tab = tabulated.reshape(-1, self.n_intervals + 1)
        looked_up = tab[self.column, self.k] * (1.0 - self.t) + tab[self.column, self.k + 1] * self.t
        error = np.abs(looked_up - mean.reshape(len(mean), -1)[self.flamelet, self.column])
        np.maximum.at(per, self.k, error)
        return float(error.max()), per


def _flamelet_points(
    C: Array, T: Array | None, LAMBDA: Array, table: Columns, rows: slice, monotone: bool = True
) -> _FlameletPoints:
    """The flamelets C labels in the columns of the mean C (n_flamelets, n_Z, n_SZ), with the mean T
    (remap.plan), those the adjustment neither moved nor reordered, at their C on the LAMBDA nodes.
    The manifold is piecewise linear in C between them and the table piecewise linear between its
    LAMBDA nodes, so the largest error along LAMBDA is at one of them, however narrow the C range of
    neighboring flamelets, which midpoints can miss. Only in the LAMBDA intervals of the table's
    columns (rows of table) whose flamelets C labels (_clean)."""
    n_fl = C.shape[0]
    flat = C.reshape(n_fl, -1)
    flat_T = None if T is None else T.reshape(n_fl, -1)
    lo = table.lo[rows].reshape(flat.shape[1], -1)
    lo_rows = table.lo[rows]
    clean = none_moved(table.moved[rows], lo_rows[..., :-1], lo_rows[..., 1:] + 1).reshape(len(lo), -1)
    column, flamelet, k_all, t_all = [], [], [], []
    for j in range(flat.shape[1]):
        if monotone:
            order, ck, unlabeled = plan(flat[:, j], None if flat_T is None else flat_T[:, j])
            lo_c, hi_c = ck[0], ck[-1]
            here, values = order[~unlabeled], ck[~unlabeled]
        else:
            values = flat[:, j]
            lo_c, hi_c = float(np.min(values)), float(np.max(values))
            here = np.arange(n_fl)
        if hi_c <= lo_c:
            continue
        lam = (values - lo_c) / (hi_c - lo_c)
        k = np.clip(np.searchsorted(LAMBDA, lam, side="right") - 1, 0, len(LAMBDA) - 2)
        here, lam, k = here[clean[j, k]], lam[clean[j, k]], k[clean[j, k]]
        column.append(np.full(len(here), j))
        flamelet.append(here)
        k_all.append(k)
        t_all.append((lam - LAMBDA[k]) / (LAMBDA[k + 1] - LAMBDA[k]))
    if not column:
        empty = np.zeros(0, dtype=np.intp)
        return _FlameletPoints(empty, empty, empty, np.zeros(0), len(LAMBDA) - 1)
    return _FlameletPoints(
        np.concatenate(column),
        np.concatenate(flamelet),
        np.concatenate(k_all),
        np.concatenate(t_all),
        len(LAMBDA) - 1,
    )


def measure(
    manifolds: Sequence[Manifold], axes: Mapping[str, Array], controlled: Collection[str], width: float = 0.0
) -> tuple[list[Evaluation], Errors]:
    """Each manifold evaluated on axes, and the table's interpolation error: the largest over them."""
    tables = [m.evaluate(axes["Z"], axes["SZ"], axes["LAMBDA"]) for m in manifolds]
    pairs = zip(manifolds, tables, strict=True)
    each = [interpolation_error(m, axes, t, controlled, width=width) for m, t in pairs]
    errors = Errors(
        {n: max(e.fields[n] for e in each) for n in each[0].fields},
        {a: np.asarray(np.max([e.intervals[a] for e in each], axis=0), dtype=float) for a in AXES},
    )
    return tables, errors


@dataclass(frozen=True)
class Placed:
    """Error-controlled axes: the nodes, each manifold evaluated on them, their error and the
    iterations."""

    axes: dict[str, Array]
    tables: list[Evaluation]
    errors: Errors
    iterations: int


STALL = 4


def _block(n_Z: int, block: int) -> int:
    """The Z intervals interpolation_error evaluates at a time: at most block, and few enough that
    the block's midpoint grid, (2 block + 1) Z rows of about 4 n_SZ n_LAMBDA nodes, is no larger than
    the table's n_Z rows."""
    return max(1, min(block, (n_Z // 4 - 1) // 2))


def memory(manifolds: Sequence[Manifold], axes: Mapping[str, Array], block: int = 8) -> int:
    """An estimate of the build's peak memory on axes (bytes): each manifold's evaluation (its beta-PDF
    weights and remap, with the indices every field follows), held by the table and by the best table
    before it, the beta-PDF weights and remap plans the manifold keeps for every (Z, SZ) it was
    evaluated at (about one and a half times the midpoint grid's), and, for one manifold at a time,
    the larger of four copies of one field, while it is written or looked up, and one block of
    interpolation_error's midpoint grid with its remap, three copies of one field, and the band of
    its fronts (about 120 bytes a node). It does not grow with the number of fields."""
    n_Z, n_SZ, n_LAMBDA = (len(axes[a]) for a in AXES)
    nodes = n_Z * n_SZ * n_LAMBDA
    fine = (2 * _block(n_Z, block) + 1) * (2 * n_SZ - 1) * (2 * n_LAMBDA - 1)
    transient = max(4 * 8 * nodes, fine * (2 * 4 + 8 + 8 + 3 * 8 + 120))
    columns = 3 * (2 * n_Z - 1) * (2 * n_SZ - 1) // 2
    kept = sum(columns * (len(m.Z) * 8 + len(m.C) * 9 + 300) for m in manifolds)
    held = sum(2 * (nodes * (2 * 4 + 8 + 8) + n_Z * n_SZ * len(m.Z) * 8) for m in manifolds)
    return held + kept + transient


def _over(manifolds: Sequence[Manifold], axes: Mapping[str, Array], limit: float) -> str | None:
    """Why the grid axes needs more memory than limit, or None."""
    need = memory(manifolds, axes)
    if need <= limit:
        return None
    sizes = " x ".join(str(len(axes[a])) for a in AXES)
    return f"{sizes} nodes need about {need / 2**30:.3g} GiB, above the memory limit {limit / 2**30:.3g} GiB"


def place(
    manifolds: Sequence[Manifold],
    Z_st: float,
    tolerance: float,
    controlled: Collection[str],
    fixed: Mapping[str, Array] | None = None,
    max_iterations: int = 30,
    start: Mapping[str, Array] | None = None,
    memory_limit: float | None = None,
    fronts: bool = True,
) -> Placed:
    """Nodes for every axis not in fixed such that every controlled field's interpolation error is at
    most tolerance in every manifold (one per pressure, on the same Z nodes).

    Starts from Z piecewise uniform with half its intervals below 2 Z_st (at the nearest source
    nodes), SZ as (k / 8)^3 and LAMBDA uniform, or from the nodes start gives (a previous placement,
    its Z among the source's nodes). Each iteration measures, in each interval of each
    axis, the error between nodes along that axis alone, and splits each interval whose error exceeds
    a third of the tolerance into ceil(sqrt(error / (tolerance / 3))) equal ones, as the error of
    linear interpolation goes as the square of the spacing. New Z nodes are the source's nodes
    nearest to the split points, as the manifold is linear between them at S_Z = 0; in an interval
    with no source node inside, the split points themselves, where the beta PDF of S_Z > 0 reaches
    past the interval's ends.

    Stops when the largest error is within tolerance, or when every placed axis is done, its own
    error within a third of the tolerance; then the rest of the error is the fixed axes'. Also stops
    when STALL iterations have not lowered the largest error by a tenth, or at once when an iteration
    leaves it unchanged. A grid whose memory estimate (memory()) exceeds memory_limit (bytes; by
    default system.memory_budget(), half the available memory) is not measured: the placement stops
    at the grid before it, or raises at the first.
    """
    limit = memory_budget() if memory_limit is None else memory_limit
    fixed = dict(fixed or {})
    free = [a for a in AXES if a not in fixed]
    source_Z = manifolds[0].Z
    initial = {
        "Z": Grid("piecewise", 17, {"break": min(2.0 * Z_st, 0.5), "fraction": 0.5}).nodes(),
        "SZ": Grid("power", 9, {"exponent": 3.0}).nodes(),
        "LAMBDA": Grid("uniform", 17).nodes(),
    }
    if "Z" not in fixed:
        initial["Z"] = source_Z[np.unique(np.abs(initial["Z"][:, None] - source_Z[None, :]).argmin(axis=1))]
    initial.update(start or {})
    axes = {a: np.asarray(fixed.get(a, initial[a]), dtype=float) for a in AXES}
    over = _over(manifolds, axes, limit)
    if over is not None:
        raise ValueError(f"the table's first grid, {over}")
    history: list[float] = []
    for iteration in range(1, max_iterations + 1):
        tables, errors = measure(manifolds, axes, controlled, tolerance if fronts else 0.0)
        worst = max(controlled, key=lambda n: errors.fields[n])
        sizes = ", ".join(f"{a} {len(axes[a])}" for a in AXES)
        report(
            "grid",
            "grid %d: %s nodes, largest error %.2g (%s)",
            iteration,
            sizes,
            errors.fields[worst],
            worst,
            iteration=iteration,
            nodes={a: len(axes[a]) for a in AXES},
            memory=memory(manifolds, axes),
            error=errors.fields[worst],
            field=worst,
        )
        todo = [a for a in free if np.max(errors.intervals[a]) > tolerance / 3.0]
        largest = errors.largest(controlled)
        met = largest <= tolerance
        history.append(largest)
        unchanged = len(history) > 1 and abs(largest - history[-2]) <= 1e-3 * largest
        stalled = unchanged or len(history) > STALL and largest > 0.9 * history[-1 - STALL]
        if met or not todo or stalled:
            if not met and stalled:
                LOG.warning(
                    "the grid's error stalls at %.2g%%, above the tolerance %.2g%%",
                    100 * largest,
                    100 * tolerance,
                )
            return Placed(axes, tables, errors, iteration)
        refined = dict(axes)
        for a in todo:
            ratio = errors.intervals[a] / (tolerance / 3.0)
            parts = np.where(ratio > 1.0, np.ceil(np.sqrt(ratio)), 1.0).astype(np.int64)
            refined[a] = _split_on(axes["Z"], parts, source_Z) if a == "Z" else split(axes[a], parts)
        over = _over(manifolds, refined, limit)
        if over is not None:
            LOG.warning(
                "the grid stops: the next one, %s; the error stays at %.2g%%, above the tolerance %.2g%%, "
                "%s; for a finer grid, raise table.memory_limit (GiB) where the machine has the memory, "
                "or loosen table.tolerance",
                over,
                100 * largest,
                100 * tolerance,
                _where(axes, errors),
            )
            return Placed(axes, tables, errors, iteration)
        axes = refined
    raise ValueError(
        f"the interpolation error is {errors.largest(controlled):.3g} after {max_iterations} iterations, "
        f"above the tolerance {tolerance:g}"
    )


def _where(axes: Mapping[str, Array], errors: Errors) -> str:
    """The interval of each axis where its error along that axis alone is largest."""
    parts = []
    for a in AXES:
        k = int(np.argmax(errors.intervals[a]))
        parts.append(f"{a} {axes[a][k]:.3g} to {axes[a][k + 1]:.3g} ({errors.intervals[a][k]:.2g})")
    return "largest in " + ", ".join(parts)


def _split_on(x: Array, parts: NDArray[np.int64], source: Array) -> Array:
    """split(x, parts), each new node moved to the nearest source node inside its interval; an
    interval to split with source nodes inside gains at least one, one without keeps the split
    points."""
    out = [x[:1]]
    for i, k in enumerate(parts):
        inside = source[(source > x[i]) & (source < x[i + 1])]
        targets = np.linspace(x[i], x[i + 1], int(k) + 1)[1:-1]
        if len(inside):
            out.append(np.unique(inside[np.abs(targets[:, None] - inside[None, :]).argmin(axis=1)]))
        else:
            out.append(targets)
        out.append(x[i + 1 : i + 2])
    return np.concatenate(out)


def _clean(table: Columns, rows: slice) -> NDArray[np.bool_]:
    """On the midpoint grid of the table's rows, whether the node lies in cells whose corners'
    flamelets, and every flamelet between them in S-curve order, the adjustment moved none of: where
    the table interpolates between states C labels. A cell whose corners lie on either side of a fold
    of C interpolates between different parts of the S-curve, which no grid resolves. A column of
    one C, where every flamelet is one state (at Z = 0 and 1), holds no flamelet of the range."""
    lo = table.lo[rows]
    single = (table.C_MAX[rows] <= table.C_MIN[rows])[..., None]
    a, b = np.where(single, np.iinfo(lo.dtype).max, lo), np.where(single, -1, lo)
    for axis in range(3):
        a = np.minimum(np.take(a, range(a.shape[axis] - 1), axis), np.take(a, range(1, a.shape[axis]), axis))
        b = np.maximum(np.take(b, range(b.shape[axis] - 1), axis), np.take(b, range(1, b.shape[axis]), axis))
    b = b + 1
    empty = a > b
    a, b = np.where(empty, 0, a), np.where(empty, 0, b)
    moved = table.moved[rows]
    clean = np.ones(a.shape, dtype=bool)
    for dz in (0, 1):
        for ds in (0, 1):
            clean &= none_moved(moved[dz : dz + a.shape[0], ds : ds + a.shape[1]], a, b)
    clean |= empty
    for axis in range(3):
        n = clean.shape[axis]
        out = np.ones((*clean.shape[:axis], 2 * n + 1, *clean.shape[axis + 1 :]), dtype=bool)
        out = np.moveaxis(out, axis, 0)
        cells = np.moveaxis(clean, axis, 0)
        out[1::2] = cells
        out[2:-1:2] = cells[1:] & cells[:-1]
        out[0], out[-1] = cells[0], cells[-1]
        clean = np.moveaxis(out, 0, axis)
    return clean


def _shift(
    error: Array, interpolated: Array, window: Window, mean: Array, steep: float, points: NDArray[Any]
) -> None:
    """At the points (flat indices) where the manifold's values mean change by more than steep within
    the window, the error becomes the distance from the interpolated value to their band."""
    least, most = window.band(mean, points)
    relieved = most - least > steep
    points, least, most = points[relieved], least[relieved], most[relieved]
    looked_up = interpolated[np.unravel_index(points, interpolated.shape)]
    error.reshape(-1)[points] = np.maximum(np.maximum(least - looked_up, looked_up - most), 0.0)


def _refine(v: Array, axis: int) -> Array:
    v = np.moveaxis(v, axis, 0)
    out = np.empty((2 * v.shape[0] - 1, *v.shape[1:]))
    out[::2] = v
    out[1::2] = 0.5 * (v[1:] + v[:-1])
    return np.moveaxis(out, 0, axis)


MIXING = -1


def with_mixing(gas: ct.Solution, states: StateSet) -> StateSet:
    """The states and the mixing solution, the streams mixed without reacting (Y and h linear in Z),
    labeled branch MIXING and chi_st 0, which closes the table at the least C."""
    if states.coordinate != "Z" or states.streams is None:
        raise ValueError("the fpv model needs flamelets in Z with their streams")
    st, Z = states.streams.states, states.nodes
    Y = (1.0 - Z)[:, None] * st.Y_oxidizer + Z[:, None] * st.Y_fuel
    h = (1.0 - Z) * st.h_oxidizer + Z * st.h_fuel
    T = np.empty(len(Z))
    for j in range(len(Z)):
        gas.HPY = h[j], states.pressure, Y[j]
        T[j] = gas.T
    labels = {"chi_st": 0.0, "branch": MIXING}
    return replace(
        states,
        T=np.vstack([states.T, T[None]]),
        Y=np.concatenate([states.Y, Y[None]]),
        labels={k: np.append(v, labels.get(k, 0)).astype(v.dtype) for k, v in states.labels.items()},
    )


def _arrange(n_P: int, n_H: int, heated: bool, lead: bool, v: NDArray[Any]) -> NDArray[Any]:
    """Each group's values on (Z, SZ[, LAMBDA]), stacked, as the table's: (P,) Z, SZ, (H_NORM,) ...,
    with H_NORM from the deepest level up."""
    v = v.reshape(n_P, n_H, *v.shape[1:])[:, ::-1]
    v = np.moveaxis(v, 1, 3) if heated else v[:, 0]
    return v if lead else v[0]


@dataclass(frozen=True)
class Tabulated:
    """A field of an fpv table, computed each time it is read (table.Lazy) from each group's manifold
    and its evaluation on the table's nodes: a table holds the flamelets, not its fields."""

    name: str
    manifolds: tuple[Manifold, ...]
    tables: tuple[Evaluation, ...]
    arrange: Callable[[NDArray[Any]], NDArray[Any]]
    shape: tuple[int, ...]

    def __call__(self) -> Array:
        values = np.stack([t(m.fields[self.name]) for m, t in zip(self.manifolds, self.tables, strict=True)])
        return np.asarray(self.arrange(values))


def _stream(gas: ct.Solution, Y: Array, T: float) -> Stream:
    return Stream(T, {gas.species_names[k]: float(y) for k, y in enumerate(Y) if y > 0.0})


def coverage(states: StateSet, adiabatic: bool = True) -> list[str]:
    """What the fpv model misses in states labeled by chi_st and branch: a burning branch of at least
    2 flamelets, and, when adiabatic, an unstable one and an extinguished one from the lower end of
    the burning branch, or from the ignition turning point where the unstable branch ends above it,
    to past its upper end (with a heat loss neither need exist, nor past the cusp, where the S-curve
    is monotonic and every flamelet burns)."""
    chi, branch = states.labels["chi_st"], states.labels["branch"]
    missing = []
    burning, unstable, lower = (chi[branch == b] for b in (BURNING, UNSTABLE, EXTINGUISHED))
    if len(burning) < 2:
        missing.append(f"{len(burning)} burning flamelets, not at least 2")
    if not adiabatic or (len(unstable) == 0 and len(lower) == 0):
        return missing
    if len(unstable) == 0:
        missing.append("no unstable flamelet")
        return missing
    start = max(burning.min(), unstable.min()) if len(burning) else unstable.min()
    short = len(lower) == 0 or lower.min() > start * 1.01 or lower.max() < burning.max()
    if len(burning) and short:
        span = f"{lower.min():.4g} to {lower.max():.4g}" if len(lower) else "none"
        missing.append(
            f"the extinguished branch spans chi_st {span} 1/s, not {start:.4g} to {burning.max():.4g} 1/s"
        )
    return missing


def ignition(states: StateSet) -> float | None:
    """chi_st (1/s) of the ignition turning point of an adiabatic S-curve when it lies above the
    burning branch's lower end, where the extinguished branch then starts; None otherwise."""
    chi, branch = states.labels["chi_st"], states.labels["branch"]
    burning, lower = chi[branch == BURNING], chi[branch == EXTINGUISHED]
    if len(lower) == 0 or len(burning) == 0 or lower.min() <= burning.min() * (1 + 1e-9):
        return None
    return float(lower.min())


def enthalpy(gas: ct.Solution, states: StateSet) -> Array:
    """The specific enthalpy (J/kg) of every state at every node: (n, n_points)."""
    h = np.empty(states.T.shape)
    for i in range(len(states)):
        for j in range(len(states.nodes)):
            gas.TPY = states.T[i, j], states.pressure, states.Y[i, j]
            h[i, j] = gas.enthalpy_mass
    return h


def s_curve_order(states: StateSet) -> NDArray[np.intp]:
    """The indices of flamelets labeled by chi_st and branch in the order of the S-curve, along which
    C rises: the mixing solution, the extinguished branch as chi_st falls, the unstable branch as it
    rises, and the burning branch as it falls. Each branch keeps the order its states come in, a
    continuation's, turned where needed, so that a branch which folds back in chi_st, such as the
    unstable branch of methane at low pressure, is not interleaved."""
    chi, branch = states.labels["chi_st"], states.labels["branch"]
    out = []
    for b, rising in ((MIXING, True), (EXTINGUISHED, False), (UNSTABLE, True), (BURNING, False)):
        idx = np.flatnonzero(branch == b)
        if len(idx) > 1 and (chi[idx[-1]] > chi[idx[0]]) != rising:
            idx = idx[::-1]
        out.append(idx)
    return np.concatenate(out).astype(np.intp)


def _no_model_data(states: StateSet) -> dict[str, Any]:
    """No model data: the default of Ordering.model_data."""
    return {}


@dataclass(frozen=True)
class Ordering:
    """What makes a model's states one manifold, the only part of the pipeline that differs between
    models: the model's tag; coverage(states, adiabatic), what the model misses in them (empty when
    nothing); close(gas, states), the states with those that close the manifold where the source has
    none (the mixing solution of fpv, the mixing columns of fpi); order(states), the order along
    which C rises in every column (the S-curve's, a flame's progress); fields, the column labels
    tabulated as optional fields on (Z, SZ), beta-averaged, each with its field's name and units;
    and model_data(states), the table's model data the model adds."""

    model: str
    coverage: Callable[[StateSet, bool], list[str]]
    close: Callable[[ct.Solution, StateSet], StateSet]
    order: Callable[[StateSet], NDArray[np.intp]]
    fields: Mapping[str, tuple[str, str]] = field(default_factory=dict)
    model_data: Callable[[StateSet], dict[str, Any]] = _no_model_data


S_CURVE = Ordering("fpv", coverage, with_mixing, s_curve_order)
"""The fpv model's ordering: flamelets of an S-curve, closed by the mixing solution."""


def enthalpy_bounds(profiles: Array, nodes: Array, Z: Array, SZ: Array) -> tuple[Array, Array, Array]:
    """The heat-loss levels' enthalpy profiles (n_P, n_H, n_nodes), adiabatic first, as the table's
    H_MAX and H_MIN on (n_P, Z, SZ), and each level's (H - H_MIN) / (H_MAX - H_MIN), deepest first
    (n_P, n_H, Z, SZ). H_MIN is H_MAX less the mean of the deepest
    level's defect h_ad - h, a mean of nonnegative values with nonnegative weights: never negative,
    however the sums are rounded, so H_MIN <= H_MAX at every node, where the levels coincide too
    (at Z = 0 and 1, and S_Z = 1), whose means computed apart could round either way."""
    H_MAX = integrate({"H": profiles[:, 0]}, nodes, SZ, Z)["H"]
    n_P, n_H = profiles.shape[:2]
    defect = (profiles[:, :1] - profiles).reshape(n_P * n_H, -1)
    D = integrate({"D": defect}, nodes, SZ, Z)["D"].reshape(n_P, n_H, len(Z), len(SZ))
    span = D[:, -1]
    resolved = span > 1e-9 * np.abs(H_MAX).max()
    norm = (span[:, None] - D[:, ::-1]) / np.where(resolved, span, 1.0)[:, None]
    return H_MAX, H_MAX - span, norm


def _level_enthalpy(gas: ct.Solution, states: StateSet) -> Array:
    """The enthalpy profile h(Z) all of a heat-loss level's states share."""
    h = enthalpy(gas, states)
    spread = float(np.max(np.abs(h - h[0])))
    if spread > 1e-6 * float(np.max(np.abs(h[0])) + 1.0):
        raise ValueError(f"the states of one heat-loss level differ in enthalpy by {spread:.3g} J/kg")
    return np.asarray(h[0])


def build(
    gas: ct.Solution,
    states: StateSet,
    progress_weights: Mapping[str, float],
    species: Sequence[str],
    provenance: Provenance,
    *,
    grids: Mapping[str, Grid] | None = None,
    tolerance: float = 1e-2,
    controlled: Collection[str] | None = None,
    start: Mapping[str, Array] | None = None,
    memory_limit: float | None = None,
    monotone: bool = True,
    ordering: Ordering = S_CURVE,
    fronts: bool = True,
) -> tuple[Table, Report]:
    """The fpv / saghafian2015 table of flamelets in Z, or the model of another ordering (fpi); the
    progress variable's species join the species block. States labeled by heat_loss give the fpv-h
    table, with the axis H_NORM between SZ and LAMBDA: each level's enthalpy H normalized by the
    adiabatic one's (H_MAX) and the deepest one's (H_MIN), its states only those that hold its
    enthalpy.

    Each axis in grids takes its nodes from it; the others are placed by place() so that the
    interpolation error of every controlled field (controlled_fields: the mass fractions of the
    species in controlled, by default every species of the table, and every other field but the
    exponents T_A and A_*) is at most tolerance, starting from start's nodes when given (a previous
    placement), on grids within memory_limit (bytes; place()). The fields on LAMBDA are computed when read
    (Tabulated), so the table holds the flamelets rather than its fields. With monotone (the
    default), each column's C is adjusted to rise along the S-curve (remap.plan); without it,
    each column orders every flamelet by C as it is (remap.columns).
    """
    model = ordering.model
    heated = "heat_loss" in states.labels
    pressures = states.pressures()
    groups = [(p, f, g) for p, at_p in pressures for f, g in at_p.split("heat_loss")]
    for p, f, group in groups:
        missing = ordering.coverage(group, not heated or f == 0.0)
        if missing:
            at = ", ".join(
                ([f"{p:g} Pa"] if len(pressures) > 1 else []) + ([f"heat loss {f:g}"] if heated else [])
            )
            raise ValueError(
                f"the {model} model needs more states{' at ' + at if at else ''}: " + "; ".join(missing)
            )
    if heated and not any(f == 0.0 for _, f, _ in groups):
        raise ValueError("the fpv-h model needs the adiabatic level, heat loss 0")
    block = list(species) + [s for s in progress_weights if s not in species]
    streams = states.streams
    if streams is None:
        raise ValueError(f"the {model} model needs states in Z with their streams")
    Z_st = streams.Z_st
    manifolds, C_st, labels, profiles, closed = [], [], [], [], []
    for p, f, group in groups:
        if heated:
            profiles.append(_level_enthalpy(gas, group))
        if not heated or f == 0.0:
            group = ordering.close(gas, group)
        group = group.select(ordering.order(group))
        closed.append(group)
        C = group.progress(gas, progress_weights)
        flat = state_fields(gas, group.T, group.Y, p, progress_weights, block)
        manifolds.append(Manifold(group.nodes, flat, C, monotone))
        C_st.append(np.array([np.interp(Z_st, group.nodes, c) for c in C]))
        lab = dict(group.labels)
        if len(pressures) > 1:
            lab["P"] = np.full(len(group), p)
        if heated:
            lab["heat_loss"] = np.full(len(group), f)
        labels.append(lab)
    grids = dict(grids or {})
    controlling = controlled_fields(manifolds, block if controlled is None else controlled)
    fixed = {a: g.nodes() for a, g in grids.items()}
    if len(fixed) == len(AXES):
        over = _over(manifolds, fixed, memory_budget() if memory_limit is None else memory_limit)
        if over is not None:
            raise ValueError(f"the table's grid, {over}: coarser table.grids or a larger table.memory_limit")
        placed = Placed(fixed, *measure(manifolds, fixed, controlling, tolerance if fronts else 0.0), 0)
    else:
        placed = place(
            manifolds,
            Z_st,
            tolerance,
            controlling,
            fixed,
            start=start,
            memory_limit=memory_limit,
            fronts=fronts,
        )
    Z, SZ, LAMBDA = (placed.axes[a] for a in AXES)
    lead: tuple[str, ...] = ("P",) if len(pressures) > 1 else ()
    n_P, n_H = len(pressures), len(groups) // len(pressures)

    arrange = partial(_arrange, n_P, n_H, heated, bool(lead))

    def stacked(values: Callable[[Evaluation], NDArray[Any]]) -> NDArray[Any]:
        return arrange(np.stack([values(t) for t in placed.tables]))

    def grid(a: str) -> dict[str, Any]:
        if a in grids:
            return {"grid": grids[a].kind, "grid_parameters": dict(grids[a].parameters)}
        return {"grid": "error-controlled", "grid_parameters": {"tolerance": tolerance}}

    middle: tuple[str, ...] = ("H_NORM",) if heated else ()
    fields = {
        "C_MIN": Field(stacked(lambda t: t.C_MIN), (*lead, "Z", "SZ", *middle), "1"),
        "C_MAX": Field(stacked(lambda t: t.C_MAX), (*lead, "Z", "SZ", *middle), "1"),
    }
    axes = {"P": Axis(np.array([p for p, _ in pressures]), "Pa", "P", "log")} if lead else {}
    axes["Z"] = Axis(Z, "1", "Z", "identity", **grid("Z"))
    axes["SZ"] = Axis(SZ, "1", "ZVAR", "normalized-variance", of="Z", **grid("SZ"))
    if heated:
        H_MAX, H_MIN, norm = enthalpy_bounds(np.array(profiles).reshape(n_P, n_H, -1), states.nodes, Z, SZ)
        resolved = H_MAX - H_MIN > 1e-9 * np.abs(H_MAX).max()
        nodes = np.array([np.median(norm[:, k][:, resolved[0]]) for k in range(n_H)])
        deviation = max(float(np.max(np.abs(norm[:, k][:, resolved[0]] - nodes[k]))) for k in range(n_H))
        if deviation > 1e-6:
            raise ValueError(
                f"the heat-loss levels' normalized enthalpy varies by {deviation:.3g} over (Z, SZ)"
            )
        nodes[0], nodes[-1] = 0.0, 1.0
        axes["H_NORM"] = Axis(nodes, "1", "H", "bounds")
        fields["H_MIN"] = Field(H_MIN if lead else H_MIN[0], (*lead, "Z", "SZ"), "J kg-1")
        fields["H_MAX"] = Field(H_MAX if lead else H_MAX[0], (*lead, "Z", "SZ"), "J kg-1")
    for label, (name, units) in ordering.fields.items():
        means = [integrate({name: g.columns[label][None]}, g.nodes, SZ, Z)[name][0] for g in closed]
        fields[name] = Field(arrange(np.stack(means)), (*lead, "Z", "SZ", *middle), units)
    axes["LAMBDA"] = Axis(LAMBDA, "1", "C", "bounds", **grid("LAMBDA"))
    on = (*lead, "Z", "SZ", *middle, "LAMBDA")
    shape = tuple(len(axes[a].nodes) for a in on)
    for name in manifolds[0].fields:
        values = Tabulated(name, tuple(manifolds), tuple(placed.tables), arrange, shape)
        fields[name] = Field(values, on, UNITS.get(name, "1"))
    table = Table(
        model=f"{model}-h" if heated else model,
        thermodynamics="saghafian2015",
        axes=axes,
        fields=fields,
        species=block,
        pressure=None if lead else states.pressure,
        transport=states.transport,
        stoichiometric_mixture_fraction=Z_st,
        progress_variable=dict(progress_weights),
        streams={
            "fuel": _stream(gas, streams.states.Y_fuel, streams.fuel.T),
            "oxidizer": _stream(gas, streams.states.Y_oxidizer, streams.oxidizer.T),
        },
        provenance=provenance,
        pdf={"Z": "beta", "SZ": "none", **({"H_NORM": "delta"} if heated else {}), "LAMBDA": "delta"},
        progress_adjustment=max(float(np.max(t.adjustment)) for t in placed.tables),
        model_data=ordering.model_data(states),
    )
    report = Report(
        np.concatenate(C_st),
        {k: np.concatenate([lab[k] for lab in labels]) for k in labels[0]},
        stacked(lambda t: t.adjustment),
        placed.errors.fields,
        tuple(controlling),
        {k: np.concatenate([g.columns[k] for g in closed]) for k in closed[0].columns}
        | ({"Z": np.concatenate([g.nodes for g in closed])} if closed[0].columns else {}),
    )
    return table, report
