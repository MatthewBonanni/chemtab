"""The nodes of a table axis: fixed kinds (uniform, power, piecewise, log), and splitting intervals.

A Grid names its kind, node count and parameters; nodes() places them on [lo, hi]. The kinds and their
parameters are what the table records as each axis' grid attributes.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray

Array = NDArray[np.float64]

PARAMETERS: dict[str, tuple[str, ...]] = {
    "uniform": (),
    "power": ("exponent",),
    "piecewise": ("break", "fraction"),
    "log": ("smallest",),
}


@dataclass(frozen=True)
class Grid:
    """n nodes of one kind with its parameters.

    uniform: equal spacing. power: lo + (hi - lo) (k / (n - 1))^exponent. piecewise: uniform on
    [lo, break] with `fraction` of the intervals and uniform on [break, hi] with the rest. log: lo,
    then n - 1 nodes in geometric progression from `smallest` to hi.
    """

    kind: str
    n: int
    parameters: Mapping[str, float] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.kind not in PARAMETERS:
            raise ValueError(f"grid kind {self.kind!r} is not one of {', '.join(PARAMETERS)}")
        if self.n < 2:
            raise ValueError("a grid needs at least 2 nodes")
        missing = [p for p in PARAMETERS[self.kind] if p not in self.parameters]
        extra = [p for p in self.parameters if p not in PARAMETERS[self.kind]]
        if missing or extra:
            raise ValueError(
                f"a {self.kind} grid takes {list(PARAMETERS[self.kind])}, not {dict(self.parameters)}"
            )

    def nodes(self, lo: float = 0.0, hi: float = 1.0) -> Array:
        """The nodes on [lo, hi], lo and hi included, strictly increasing."""
        n, p = self.n, self.parameters
        s = np.linspace(0.0, 1.0, n)
        if self.kind == "uniform":
            x = lo + (hi - lo) * s
        elif self.kind == "power":
            x = lo + (hi - lo) * s ** p["exponent"]
        elif self.kind == "piecewise":
            brk, frac = p["break"], p["fraction"]
            if not lo < brk < hi or not 0.0 < frac < 1.0:
                raise ValueError(
                    f"a piecewise grid needs lo < break < hi and 0 < fraction < 1, not {dict(p)}"
                )
            m = int(np.clip(round(frac * (n - 1)), 1, n - 2))
            x = np.concatenate([np.linspace(lo, brk, m + 1), np.linspace(brk, hi, n - m)[1:]])
        else:
            small = p["smallest"]
            if not lo < small < hi or n < 3:
                raise ValueError(f"a log grid needs lo < smallest < hi and 3 nodes, not {dict(p)}")
            x = np.concatenate([[lo], np.geomspace(small, hi, n - 1)])
        x[0], x[-1] = lo, hi
        if not np.all(np.diff(x) > 0):
            raise ValueError(f"the {self.kind} grid {dict(p)} of {n} nodes has coincident nodes")
        return np.asarray(x)


def split(x: Array, parts: NDArray[np.int64]) -> Array:
    """The nodes x with interval i split into parts[i] equal intervals."""
    pieces = [np.linspace(x[i], x[i + 1], int(k) + 1)[:-1] for i, k in enumerate(parts)]
    return np.asarray(np.concatenate([*pieces, x[-1:]]))
