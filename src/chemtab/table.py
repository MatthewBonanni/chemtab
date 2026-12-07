"""A table as plain arrays: named axes, fields on subsets of them, tags, model data and provenance."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Protocol

import numpy as np
from numpy.typing import NDArray
from scipy.interpolate import RegularGridInterpolator

Array = NDArray[np.float64]


@dataclass
class Axis:
    """The nodes of an axis, with its units, the quantity it enters with, its transform, the axis
    whose variance it normalizes (of), and how its nodes were placed (grid and its parameters)."""

    nodes: Array
    units: str
    quantity: str
    transform: str
    of: str | None = None
    grid: str | None = None
    grid_parameters: dict[str, float] = field(default_factory=dict)


class Lazy(Protocol):
    """Values computed when read: a large table holds none of its fields but the one being read."""

    @property
    def shape(self) -> tuple[int, ...]:
        """The values' shape."""
        ...

    def __call__(self) -> NDArray[Any]: ...


@dataclass
class Field:
    """Values on a subset of the table's axes, in their order, with units; data holds them or computes
    them each time they are read (Lazy)."""

    data: NDArray[Any] | Lazy
    axes: tuple[str, ...]
    units: str

    @property
    def values(self) -> NDArray[Any]:
        """The values, computed now when data is Lazy."""
        return self.data if isinstance(self.data, np.ndarray) else self.data()

    @property
    def shape(self) -> tuple[int, ...]:
        """The values' shape, without computing them."""
        return tuple(self.data.shape)


@dataclass
class Stream:
    """An inlet stream of the flamelets: temperature (K) and mass fractions."""

    T: float
    Y: dict[str, float]


@dataclass
class Provenance:
    """What made the table: generator and version, creation time (RFC 3339, UTC), mechanism and its
    SHA-256, dependency versions and the input."""

    generator: str
    version: str
    created: str
    mechanism: str
    mechanism_sha256: str
    dependencies: dict[str, str]
    input: str
    revision: str | None = None


@dataclass
class Table:
    """A table as plain arrays: model and thermodynamics tags, named axes, fields on subsets of them,
    the species block, pressure (Pa; None on a P axis), model data and provenance. progress_adjustment:
    the largest change of the mean C the fpv model's adjustment made at any (Z, SZ), by which
    sum_k w_k Y_k may differ from the C its LAMBDA nodes stand for. model_data: the model's own
    attributes of /model_data (fpi: flame and flammability), strings, numbers or lists of numbers."""

    model: str
    thermodynamics: str
    axes: dict[str, Axis]
    fields: dict[str, Field]
    species: list[str]
    pressure: float | None
    transport: str
    stoichiometric_mixture_fraction: float
    progress_variable: dict[str, float]
    streams: dict[str, Stream]
    provenance: Provenance
    pdf: dict[str, str] = field(default_factory=dict)
    flamelets: dict[str, NDArray[Any]] = field(default_factory=dict)
    progress_adjustment: float = 0.0
    model_data: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        for name, f in self.fields.items():
            expected = tuple(len(self.axes[a].nodes) for a in f.axes)
            if f.shape != expected:
                raise ValueError(f"field {name}: shape {f.shape}, its axes {f.axes} have {expected}")

    def lookup(
        self, name: str, Z: Array, SZ: Array, C: Array, P: float | None = None, H: Array | None = None
    ) -> Array:
        """A field at points (Z, SZ, C), multilinear as a solver looks it up, with each bounds axis
        located from the axes before it: on an H_NORM axis, H_NORM = (H - H_MIN) / (H_MAX - H_MIN)
        at the points' enthalpy H (J/kg), then LAMBDA = (C - C_MIN) / (C_MAX - C_MIN), both clipped
        to [0, 1]. On a P axis, at pressure P, linear in ln P."""
        grid, points, lo, hi = self._located(Z, SZ, P, H)
        points.append(np.clip((np.asarray(C) - lo) / np.where(hi > lo, hi - lo, 1.0), 0.0, 1.0))
        grid.append(self.axes["LAMBDA"].nodes)
        values = self.fields[name].values.astype(float)
        return np.asarray(
            RegularGridInterpolator(tuple(grid), values)(np.stack(np.broadcast_arrays(*points), axis=-1))
        )

    def bounds(
        self, Z: Array, SZ: Array, P: float | None = None, H: Array | None = None
    ) -> tuple[Array, Array]:
        """C_MIN and C_MAX at points (Z, SZ), as lookup locates them."""
        _, _, lo, hi = self._located(Z, SZ, P, H)
        return lo, hi

    def _located(
        self, Z: Array, SZ: Array, P: float | None, H: Array | None
    ) -> tuple[list[Array], list[Any], Array, Array]:
        """The axes before LAMBDA and the points located on them, and C_MIN and C_MAX there."""
        grid: list[Array] = []
        points: list[Any] = []
        if "P" in self.axes:
            if P is None:
                raise ValueError("a table on a P axis is looked up at a pressure P")
            grid.append(np.log(self.axes["P"].nodes))
            points.append(np.full(np.shape(Z), np.log(P)))
        grid += [self.axes["Z"].nodes, self.axes["SZ"].nodes]
        points += [Z, SZ]

        def bounds(lo_name: str, hi_name: str) -> tuple[Array, Array]:
            at = np.stack(np.broadcast_arrays(*points), axis=-1)
            lo = RegularGridInterpolator(tuple(grid), self.fields[lo_name].values)(at)
            hi = RegularGridInterpolator(tuple(grid), self.fields[hi_name].values)(at)
            return np.asarray(lo), np.asarray(hi)

        if "H_NORM" in self.axes:
            if H is None:
                raise ValueError("a table on an H_NORM axis is looked up at an enthalpy H")
            lo, hi = bounds("H_MIN", "H_MAX")
            points.append(np.clip((np.asarray(H) - lo) / np.where(hi > lo, hi - lo, 1.0), 0.0, 1.0))
            grid.append(self.axes["H_NORM"].nodes)
        lo, hi = bounds("C_MIN", "C_MAX")
        return grid, points, lo, hi

    def C(self) -> Array:
        """The mean progress variable at every node, from the bounds."""
        lam = self.axes["LAMBDA"].nodes
        lo, hi = self.fields["C_MIN"].values, self.fields["C_MAX"].values
        return np.asarray(lo[..., None] + lam * (hi - lo)[..., None])
