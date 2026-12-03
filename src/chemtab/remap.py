"""Flamelets in S-curve order -> the normalized progress axis LAMBDA, column by column.

At each (Z, SZ) the flamelets, in the order of the S-curve, must have increasing mean C for C to be a
coordinate. Where C folds back, the column's C is replaced by the nearest increasing sequence in the
least-squares sense (adjusted): the isotonic regression of C on the S-curve order, with a least rise in
proportion to C's own change and within C's own bounds, which leaves C as it is wherever it rises.
Every flamelet is kept. The adjusted C between C_MIN and C_MAX become
LAMBDA = (C - C_MIN) / (C_MAX - C_MIN), and every field is interpolated linearly in the adjusted C, so
that sum_k w_k Y_k at a node differs from C_MIN + LAMBDA (C_MAX - C_MIN) by at most the adjustment.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import isotonic_regression

Array = NDArray[np.float64]

SLOPE = 0.1
LABELED = 1e-9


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
    """The nondecreasing sequence nearest c (n,) in the least-squares sense that rises at each step by
    at least slope (SLOPE by default) times c's range times |c_{k+1} - c_k| / (c's total variation),
    within c's least and largest values: c itself where c rises, and a pool rising at that least rate
    across a fold. With D that least rise accumulated, it is D plus the isotonic regression of c - D,
    clipped to [min c, max c - D_{n-1}] (the regression with uniform bounds is the clipped one)."""
    c = np.asarray(c, dtype=float)
    lo, hi = float(np.min(c)), float(np.max(c))
    if hi <= lo:
        return np.array(c)
    variation = np.concatenate([[0.0], np.cumsum(np.abs(np.diff(c)))])
    D = (SLOPE if slope is None else slope) * (hi - lo) * variation / variation[-1]
    fit = isotonic_regression(c - D).x
    return np.asarray(np.clip(fit, lo, hi - D[-1]) + D)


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
    before each (and of all) that the adjustment moved, those C does not label
    (*column_shape, n_flamelets + 1). Without the adjustment (columns(monotone=False)), lo counts in
    each column's order by C, order (*column_shape, n_flamelets)."""

    C_MIN: Array
    C_MAX: Array
    adjustment: Array
    lo: NDArray[np.signedinteger[Any]]
    t: Array
    moved: NDArray[np.signedinteger[Any]]
    order: NDArray[np.signedinteger[Any]] | None = None

    def __call__(self, values: Array, rows: slice = slice(None)) -> Array:
        """A field (n_flamelets, *column_shape) remapped: (*column_shape, n_lambda). With rows, the
        columns of those indices of the first column axis, values holding only them."""
        lo, t = self.lo[rows], self.t[rows]
        n_lam = t.shape[-1]
        v = np.asarray(values, dtype=float).reshape(len(values), -1)
        col = np.arange(v.shape[1])[:, None]
        lo, t = lo.reshape(-1, n_lam), t.reshape(-1, n_lam)
        hi = np.minimum(lo + 1, len(v) - 1)
        if self.order is not None:
            order = self.order[rows].reshape(-1, len(v))
            lo, hi = np.take_along_axis(order, lo, axis=1), np.take_along_axis(order, hi, axis=1)
        out = v[lo, col] * (1.0 - t) + v[hi, col] * t
        return np.asarray(out.reshape(self.t[rows].shape))


def columns(C: Array, lam: Array, monotone: bool = True) -> Columns:
    """The remap of the columns of C (n_flamelets, *column_shape), in S-curve order, onto lam: C
    adjusted to rise along the S-curve, or, not monotone, every column's flamelets ordered by C as it
    is, interleaving the parts of the S-curve where C folds back."""
    C = np.asarray(C, dtype=float)
    n_fl, cols = C.shape[0], C.shape[1:]
    flat_C = C.reshape(n_fl, -1)
    n_col = flat_C.shape[1]
    index = np.int16 if n_fl <= np.iinfo(np.int16).max else np.int32
    lo = np.zeros((n_col, len(lam)), dtype=index)
    t = np.zeros((n_col, len(lam)))
    count = np.zeros((n_col, n_fl + 1), dtype=index)
    order = None if monotone else np.tile(np.arange(n_fl, dtype=index), (n_col, 1))
    C_min, C_max, adjustment = np.empty(n_col), np.empty(n_col), np.zeros(n_col)
    for j in range(n_col):
        c = flat_C[:, j]
        if order is None:
            ck = adjusted(c)
        else:
            order[j] = np.argsort(c, kind="stable")
            ck = c[order[j]]
        C_min[j], C_max[j] = ck[0], ck[-1]
        if ck[-1] <= ck[0]:
            continue
        if order is None:
            adjustment[j] = np.max(np.abs(ck - c))
            count[j, 1:] = np.cumsum(moved(c, ck))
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
    )


def remap(C: Array, fields: Mapping[str, Array], lam: Array, monotone: bool = True) -> Remapped:
    """C (n_flamelets, *column_shape) in S-curve order and fields of the same shape -> fields
    (*column_shape, n_lambda), the bounds (*column_shape) and the largest adjustment of C per column."""
    plan = columns(C, lam, monotone)
    return Remapped(plan.C_MIN, plan.C_MAX, {n: plan(v) for n, v in fields.items()}, plan.adjustment)
