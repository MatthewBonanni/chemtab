"""Flamelet label -> the normalized progress axis LAMBDA, column by column.

At each (Z, SZ) the flamelets, in the order of their label, must have increasing mean C for C to be a
coordinate. A flamelet whose C does not exceed every C before it is dropped from that column (the
repair, counted in the report). The kept C between C_MIN and C_MAX become LAMBDA = (C - C_MIN) /
(C_MAX - C_MIN), and every field is interpolated linearly in C, so that sum_k w_k Y_k at a node is
C_MIN + LAMBDA (C_MAX - C_MIN) to rounding.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]


@dataclass(frozen=True)
class Remapped:
    """Bounds and remapped fields per column, and the number of flamelets each column dropped."""

    C_MIN: Array
    C_MAX: Array
    fields: dict[str, Array]
    dropped: NDArray[np.int64]


@dataclass(frozen=True)
class Columns:
    """The remap of every column, which any field then follows: the bounds, the number of flamelets
    dropped, and at each LAMBDA node the kept flamelets lo and hi whose C it lies between, with the
    weight t of hi (*column_shape, n_lambda)."""

    C_MIN: Array
    C_MAX: Array
    dropped: NDArray[np.int64]
    lo: NDArray[np.signedinteger[Any]]
    hi: NDArray[np.signedinteger[Any]]
    t: Array

    def __call__(self, values: Array, rows: slice = slice(None)) -> Array:
        """A field (n_flamelets, *column_shape) remapped: (*column_shape, n_lambda). With rows, the
        columns of those indices of the first column axis, values holding only them."""
        lo, hi, t = self.lo[rows], self.hi[rows], self.t[rows]
        n_lam = t.shape[-1]
        v = np.asarray(values, dtype=float).reshape(len(values), -1)
        col = np.arange(v.shape[1])[:, None]
        lo, hi, t = lo.reshape(-1, n_lam), hi.reshape(-1, n_lam), t.reshape(-1, n_lam)
        out = v[lo, col] * (1.0 - t) + v[hi, col] * t
        return np.asarray(out.reshape(self.t[rows].shape))


def columns(C: Array, lam: Array) -> Columns:
    """The remap of the columns of C (n_flamelets, *column_shape), in label order, onto lam."""
    C = np.asarray(C, dtype=float)
    n_fl, cols = C.shape[0], C.shape[1:]
    flat_C = C.reshape(n_fl, -1)
    n_col = flat_C.shape[1]
    index = np.int16 if n_fl <= np.iinfo(np.int16).max else np.int32
    lo, hi = np.empty((n_col, len(lam)), dtype=index), np.empty((n_col, len(lam)), dtype=index)
    t = np.zeros((n_col, len(lam)))
    C_min, C_max = np.empty(n_col), np.empty(n_col)
    dropped = np.zeros(n_col, dtype=np.int64)
    for j in range(n_col):
        c = flat_C[:, j]
        keep = [0]
        for i in range(1, n_fl):
            if c[i] > c[keep[-1]]:
                keep.append(i)
        dropped[j] = n_fl - len(keep)
        ck = c[keep]
        C_min[j], C_max[j] = ck[0], ck[-1]
        if len(keep) == 1:
            lo[j] = hi[j] = keep[0]
            continue
        target = ck[0] + lam * (ck[-1] - ck[0])
        target[-1] = ck[-1]
        i = np.clip(np.searchsorted(ck, target, side="right") - 1, 0, len(ck) - 2)
        t[j] = (target - ck[i]) / (ck[i + 1] - ck[i])
        kept = np.asarray(keep)
        lo[j], hi[j] = kept[i], kept[i + 1]
    shape = (*cols, len(lam))
    return Columns(
        C_min.reshape(cols),
        C_max.reshape(cols),
        dropped.reshape(cols),
        lo.reshape(shape),
        hi.reshape(shape),
        t.reshape(shape),
    )


def remap(C: Array, fields: Mapping[str, Array], lam: Array) -> Remapped:
    """C (n_flamelets, *column_shape) in label order and fields of the same shape -> fields (*column_shape,
    n_lambda), the bounds (*column_shape) and the number of flamelets dropped per column."""
    plan = columns(C, lam)
    return Remapped(plan.C_MIN, plan.C_MAX, {n: plan(v) for n, v in fields.items()}, plan.dropped)
