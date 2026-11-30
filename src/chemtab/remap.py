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


def remap(C: Array, fields: Mapping[str, Array], lam: Array) -> Remapped:
    """C (n_flamelets, *column_shape) in label order and fields of the same shape -> fields (*column_shape,
    n_lambda), the bounds (*column_shape) and the number of flamelets dropped per column."""
    C = np.asarray(C, dtype=float)
    n_fl, cols = C.shape[0], C.shape[1:]
    flat_C = C.reshape(n_fl, -1)
    names = list(fields)
    stacked = np.stack([np.asarray(fields[n], dtype=float).reshape(n_fl, -1) for n in names])
    n_col = flat_C.shape[1]
    out = np.empty((len(names), n_col, len(lam)))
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
        values = stacked[:, keep, j]
        if len(keep) == 1:
            out[:, j, :] = values[:, :1]
            continue
        target = ck[0] + lam * (ck[-1] - ck[0])
        target[-1] = ck[-1]
        i = np.clip(np.searchsorted(ck, target, side="right") - 1, 0, len(ck) - 2)
        t = (target - ck[i]) / (ck[i + 1] - ck[i])
        out[:, j, :] = values[:, i] * (1.0 - t) + values[:, i + 1] * t
    shape = (*cols, len(lam))
    return Remapped(
        C_min.reshape(cols),
        C_max.reshape(cols),
        {n: out[k].reshape(shape) for k, n in enumerate(names)},
        dropped.reshape(cols),
    )
