"""Flamelets in S-curve order -> the normalized progress axis LAMBDA, column by column.

At each (Z, SZ) the flamelets, in the order of the S-curve, must have increasing mean C for C to be a
coordinate. Where C folds back, only the values another flamelet of the column shares are changed
(adjusted): to the mean of C's upper and lower monotone envelopes along the S-curve, with a small rise
in proportion to C's own change, within C's own bounds. A run of shared values at either end of the
column whose sides agree in temperature, within TOLERANCE of it, is instead ordered by its true C
(agreeing), which moves no C, so that the column keeps the S-curve's least and largest C.
Every flamelet is kept. The adjusted C between C_MIN and C_MAX become
LAMBDA = (C - C_MIN) / (C_MAX - C_MIN), and every field is interpolated linearly in the adjusted C, so
that sum_k w_k Y_k at a node differs from C_MIN + LAMBDA (C_MAX - C_MIN) by at most the adjustment.
"""

from __future__ import annotations

from collections.abc import Hashable, Mapping, MutableMapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]

SLOPE = 0.1
LABELED = 1e-9
TOLERANCE = 0.005


def moved(c: Array, fit: Array) -> NDArray[np.bool_]:
    """Which of c the adjustment fit moved, by more than LABELED of c's range: those C does not label."""
    return np.asarray(np.abs(fit - c) > LABELED * float(np.max(c) - np.min(c)))


def none_moved(moved: NDArray[Any], a: NDArray[Any], b: NDArray[Any]) -> NDArray[np.bool_]:
    """Whether none of the flamelets a to b (*column_shape, m) of each column was moved, from the
    number moved before each flamelet of the column (*column_shape, n_flamelets + 1)."""
    n = moved.shape[-1] - 1
    flat = moved.reshape(-1, n + 1)
    a2, b2 = a.reshape(len(flat), -1), np.minimum(b, n - 1).reshape(len(flat), -1)
    count = np.take_along_axis(flat, b2 + 1, axis=1) - np.take_along_axis(flat, a2, axis=1)
    return np.asarray(count.reshape(a.shape) == 0)


def adjusted(c: Array, slope: float | None = None) -> Array:
    """c (n,) made to rise, changing only the values another flamelet shares: those with a larger value
    before them or a smaller one after (the folded states and their partners). Each such value becomes
    (1 - slope) times the mean of the upper envelope max_{j<=k} c_j and the lower envelope
    min_{j>=k} c_j, both nondecreasing and equal to c elsewhere, plus slope (SLOPE by default) times
    the value rising linearly in |dc| between the unchanged neighbors of its run, which makes every
    step rise where c changes. Continuous in c, within c's least and largest values."""
    c = np.asarray(c, dtype=float)
    if len(c) < 2 or float(np.max(c)) <= float(np.min(c)):
        return np.array(c)
    upper = np.maximum.accumulate(c)
    lower = np.minimum.accumulate(c[::-1])[::-1]
    out = 0.5 * (upper + lower)
    shared = (upper > c) | (lower < c)
    if not shared.any():
        return np.array(c)
    eps = SLOPE if slope is None else slope
    edges = np.flatnonzero(np.diff(np.concatenate([[0], shared.astype(np.int8), [0]])))
    for a, b in zip(edges[::2], edges[1::2], strict=True):
        left = c[a - 1] if a > 0 else lower[a]
        right = c[b] if b < len(c) else upper[b - 1]
        steps = np.abs(np.diff(c[max(a - 1, 0) : min(b + 1, len(c))]))
        if a == 0:
            steps = np.concatenate([[0.0], steps])
        walk = np.cumsum(steps)[: b - a] if b < len(c) else np.cumsum(steps)[-(b - a) :]
        total = float(np.sum(steps))
        line = left + (right - left) * (walk / total if total > 0 else np.linspace(0, 1, b - a + 2)[1:-1])
        out[a:b] = (1.0 - eps) * out[a:b] + eps * line
    return np.asarray(out)


def _runs(c: Array) -> list[tuple[int, int]]:
    """The runs [a, b) of the values of c (n,) another value shares: those with a larger value before
    them or a smaller one after."""
    upper = np.maximum.accumulate(c)
    lower = np.minimum.accumulate(c[::-1])[::-1]
    shared = (upper > c) | (lower < c)
    edges = np.flatnonzero(np.diff(np.concatenate([[0], shared.astype(np.int8), [0]])))
    return list(zip(edges[::2].tolist(), edges[1::2].tolist(), strict=True))


def agree(c: Array, T: Array, tolerance: float) -> bool:
    """Whether the curve (c, T), piecewise linear, is single-valued in c to within a fraction tolerance
    of T: at each of its points, every segment of it that reaches the point's c does so within
    tolerance times the point's T."""
    if float(np.max(T) - np.min(T)) <= tolerance * float(np.min(T)):
        return True
    a, b = c[:-1, None] - c[None, :], c[1:, None] - c[None, :]
    crosses = (a * b <= 0.0) & (a != b)
    w = np.where(crosses, a / np.where(a != b, a - b, 1.0), 0.0)
    T_root = T[:-1, None] + w * (T[1:, None] - T[:-1, None])
    return bool(np.all(np.where(crosses, np.abs(T_root - T[None, :]), 0.0) <= tolerance * T[None, :]))


def agreeing(c: Array, T: Array | None) -> tuple[NDArray[np.intp], NDArray[np.bool_]]:
    """The order of the flamelets c (n,) along which a column is remapped, and which places of it lie
    in a reordered run: the S-curve's order, with a run of shared values at either end of the column
    whose sides agree in T (agree, within TOLERANCE times T, with the run's unshared neighbor) ordered
    by its true C, so that adjusted moves none of it. Averaged, such a run would move the column's
    least or largest C off the S-curve's, and the states beyond it would be looked up at the bound, at
    another state's T; within the column, the adjustment keeps C's bounds, and the other fields need
    not agree where T does. Without T, the S-curve's order."""
    c = np.asarray(c, dtype=float)
    order, reordered = np.arange(len(c)), np.zeros(len(c), dtype=bool)
    if T is None or len(c) < 2:
        return order, reordered
    for a, b in _runs(c):
        lo, hi = max(a - 1, 0), min(b + 1, len(c))
        if (a == 0 or b == len(c)) and agree(c[lo:hi], T[lo:hi], TOLERANCE):
            order[a:b] = a + np.argsort(c[a:b], kind="stable")
            reordered[a:b] = True
    return order, reordered


def plan(c: Array, T: Array | None = None) -> tuple[NDArray[np.intp], Array, NDArray[np.bool_]]:
    """A column c (n,) made to rise: the order of its flamelets (agreeing, with the column's T), the
    adjusted C in that order, and which places of it C does not label: those adjusted moved, and those
    reordered, where T agrees across the fold but the other fields need not."""
    order, reordered = agreeing(c, T)
    ordered = np.asarray(c, dtype=float)[order]
    fit = adjusted(ordered)
    return order, fit, moved(ordered, fit) | reordered


@dataclass(frozen=True)
class Remapped:
    """Bounds and remapped fields per column, and the largest change of C each column's adjustment
    made."""

    C_MIN: Array
    C_MAX: Array
    fields: dict[str, Array]
    adjustment: Array


@dataclass(frozen=True)
class Columns:
    """The remap of every column, which any field then follows: the bounds, the largest change of C
    the adjustment made, and at each LAMBDA node the flamelet lo whose adjusted C it lies between with
    the next, with the weight t of the next (*column_shape, n_lambda); and the number of flamelets
    before each (and of all) that the adjustment moved or reordered, those C does not label
    (*column_shape, n_flamelets + 1), counted in each column's order (*column_shape, n_flamelets),
    in which lo counts too: the S-curve's with runs reordered (plan), or without the adjustment
    (columns(monotone=False)) the order by C; None when every column keeps the S-curve's. With
    positions, the LAMBDA of every flamelet in its column's order (at; *column_shape, n_flamelets)."""

    C_MIN: Array
    C_MAX: Array
    adjustment: Array
    lo: NDArray[np.signedinteger[Any]]
    t: Array
    moved: NDArray[np.signedinteger[Any]]
    order: NDArray[np.signedinteger[Any]] | None = None
    at: Array | None = None
    _gather: dict[tuple[Any, ...], tuple[NDArray[np.int32], NDArray[np.int32]]] = field(
        default_factory=dict, compare=False, repr=False
    )

    def __call__(self, values: Array, rows: slice = slice(None)) -> Array:
        """A field (n_flamelets, *column_shape) remapped: (*column_shape, n_lambda). With rows, the
        columns of those indices of the first column axis, values holding only them."""
        v = np.asarray(values, dtype=float).reshape(-1)
        lo, hi = self._indices(len(values), rows)
        t = self.t[rows]
        out = v[lo] * (1.0 - t) + v[hi] * t
        return np.asarray(out)

    def _indices(self, n_fl: int, rows: slice) -> tuple[NDArray[np.int32], NDArray[np.int32]]:
        """The flat indices into values (n_flamelets, n_columns) of the two flamelets each node of
        the rows interpolates between, kept for the last rows asked for: every field follows them."""
        key = (n_fl, rows.start, rows.stop, rows.step)
        if key not in self._gather:
            lo = self.lo[rows]
            shape, n_lam = lo.shape, lo.shape[-1]
            lo = lo.reshape(-1, n_lam).astype(np.int32)
            n_col = len(lo)
            col = np.arange(n_col, dtype=np.int32)[:, None]
            hi = np.minimum(lo + 1, n_fl - 1)
            if self.order is not None:
                order = self.order[rows].reshape(-1, n_fl).astype(np.int32)
                lo, hi = np.take_along_axis(order, lo, axis=1), np.take_along_axis(order, hi, axis=1)
            assert n_fl * n_col < np.iinfo(np.int32).max
            self._gather.clear()
            self._gather[key] = ((lo * n_col + col).reshape(shape), (hi * n_col + col).reshape(shape))
        return self._gather[key]

    def window(self, lam: Array, width: float) -> Window:
        """Where the flamelets lie within width of each LAMBDA node lam of every column (at needed:
        columns(positions=True)), for Window.band."""
        assert self.at is not None
        n = self.at.shape[-1]
        at = self.at.reshape(-1, n)
        n_col = len(at)
        key = (at + 2.0 * np.arange(n_col)[:, None]).ravel()
        order = (
            None
            if self.order is None
            else (self.order.reshape(n_col, n) + n * np.arange(n_col)[:, None]).ravel()
        )
        return Window(key, n, order, np.asarray(lam, dtype=float), width)


@dataclass(frozen=True)
class Window:
    """The flamelets of every column, in its order and flattened, at their LAMBDA plus twice the
    column's index (key), for the least and largest of a field within width of LAMBDA nodes lam."""

    key: Array
    n: int
    order: NDArray[np.signedinteger[Any]] | None
    lam: Array
    width: float

    def band(self, values: Array, points: NDArray[np.integer[Any]]) -> tuple[Array, Array]:
        """The least and largest of a field (n_flamelets, *column_shape), piecewise linear between
        the flamelets, within the width of the nodes points, flat indices into (*column_shape,
        n_lambda)."""
        key, n = self.key, self.n
        v = np.asarray(values, dtype=float).reshape(len(values), -1).T.ravel()
        if self.order is not None:
            v = v[self.order]
        col, node = np.divmod(np.asarray(points), len(self.lam))
        shift, first = 2.0 * col, n * col

        def end(x: Array) -> Array:
            i = np.clip(np.searchsorted(key, x, side="right") - 1, first, first + n - 2)
            step = key[i + 1] - key[i]
            t = np.clip((x - key[i]) / np.where(step > 0.0, step, 1.0), 0.0, 1.0)
            return np.asarray(v[i] * (1.0 - t) + v[i + 1] * t)

        low = np.clip(self.lam[node] - self.width, 0.0, 1.0) + shift
        high = np.clip(self.lam[node] + self.width, 0.0, 1.0) + shift
        lo, hi = end(low), end(high)
        lo, hi = np.minimum(lo, hi), np.maximum(lo, hi)
        a = np.searchsorted(key, low, side="left")
        b = np.searchsorted(key, high, side="right") - 1
        inside = np.flatnonzero(b >= a)
        a, b = a[inside], b[inside]
        level = np.floor(np.log2(b - a + 1)).astype(np.int64)
        least, most = v, v
        for k in range(int(np.max(level, initial=-1)) + 1):
            if k:
                h = 1 << (k - 1)
                least = np.minimum(least, np.concatenate([least[h:], least[-h:]]))
                most = np.maximum(most, np.concatenate([most[h:], most[-h:]]))
            at = level == k
            here, i, j = inside[at], a[at], b[at] - ((1 << k) - 1)
            lo[here] = np.minimum(lo[here], np.minimum(least[i], least[j]))
            hi[here] = np.maximum(hi[here], np.maximum(most[i], most[j]))
        return lo, hi


def columns(
    C: Array,
    lam: Array,
    monotone: bool = True,
    T: Array | None = None,
    positions: bool = False,
    plans: tuple[MutableMapping[Any, Any], Sequence[Hashable]] | None = None,
) -> Columns:
    """The remap of the columns of C (n_flamelets, *column_shape), in S-curve order, onto lam: C
    adjusted to rise along the S-curve (plan, with the columns' temperatures T of the same shape, when
    given), or, not monotone, every column's flamelets ordered by C as it is, interleaving the parts of
    the S-curve where C folds back. With plans, a mapping and a key for each column that names its C
    and T, each column's plan is kept in the mapping and taken from it for the same key."""
    C = np.asarray(C, dtype=float)
    n_fl, cols = C.shape[0], C.shape[1:]
    flat_C = C.reshape(n_fl, -1)
    flat_T = None if T is None else np.asarray(T, dtype=float).reshape(n_fl, -1)
    n_col = flat_C.shape[1]
    index = np.int16 if n_fl <= np.iinfo(np.int16).max else np.int32
    lo = np.zeros((n_col, len(lam)), dtype=index)
    t = np.zeros((n_col, len(lam)))
    count = np.zeros((n_col, n_fl + 1), dtype=index)
    identity = np.arange(n_fl, dtype=index)
    order = None if monotone else np.tile(identity, (n_col, 1))
    C_min, C_max, adjustment = np.empty(n_col), np.empty(n_col), np.zeros(n_col)
    at = np.zeros((n_col, n_fl)) if positions else None
    for j in range(n_col):
        c = flat_C[:, j]
        if monotone:
            if plans is None:
                k, ck, unlabeled = plan(c, None if flat_T is None else flat_T[:, j])
            else:
                known, keys = plans
                if keys[j] not in known:
                    k, ck, unlabeled = plan(c, None if flat_T is None else flat_T[:, j])
                    kept = None if np.array_equal(k, identity) else k.astype(index)
                    known[keys[j]] = (kept, ck, unlabeled)
                kept, ck, unlabeled = known[keys[j]]
                k = np.asarray(identity if kept is None else kept)
            if order is None and np.any(k != identity):
                order = np.tile(identity, (n_col, 1))
            if order is not None:
                order[j] = k
        else:
            assert order is not None
            k = np.argsort(c, kind="stable")
            order[j] = k
            ck = c[k]
        C_min[j], C_max[j] = ck[0], ck[-1]
        if ck[-1] <= ck[0]:
            continue
        if at is not None:
            at[j] = (ck - ck[0]) / (ck[-1] - ck[0])
        if monotone:
            adjustment[j] = np.max(np.abs(ck - c[k]))
            count[j, 1:] = np.cumsum(unlabeled)
        target = ck[0] + lam * (ck[-1] - ck[0])
        target[-1] = ck[-1]
        i = np.clip(np.searchsorted(ck, target, side="right") - 1, 0, n_fl - 2)
        step = ck[i + 1] - ck[i]
        t[j] = np.clip((target - ck[i]) / np.where(step > 0.0, step, 1.0), 0.0, 1.0)
        lo[j] = i
    shape = (*cols, len(lam))
    return Columns(
        C_min.reshape(cols),
        C_max.reshape(cols),
        adjustment.reshape(cols),
        lo.reshape(shape),
        t.reshape(shape),
        count.reshape(*cols, n_fl + 1),
        None if order is None else order.reshape(*cols, n_fl),
        None if at is None else at.reshape(*cols, n_fl),
    )


def remap(C: Array, fields: Mapping[str, Array], lam: Array, monotone: bool = True) -> Remapped:
    """C (n_flamelets, *column_shape) in S-curve order and fields of the same shape -> fields
    (*column_shape, n_lambda), the bounds (*column_shape) and the largest adjustment of C per column."""
    plan = columns(C, lam, monotone)
    return Remapped(plan.C_MIN, plan.C_MAX, {n: plan(v) for n, v in fields.items()}, plan.adjustment)
