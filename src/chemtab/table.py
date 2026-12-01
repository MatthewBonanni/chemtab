"""A table as plain arrays: named axes, fields on subsets of them, tags, model data and provenance."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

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


@dataclass
class Field:
    """Values on a subset of the table's axes, in their order, with units."""

    values: NDArray[Any]
    axes: tuple[str, ...]
    units: str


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
    the species block, pressure (Pa; None on a P axis), model data and provenance."""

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

    def __post_init__(self) -> None:
        for name, f in self.fields.items():
            expected = tuple(len(self.axes[a].nodes) for a in f.axes)
            if f.values.shape != expected:
                raise ValueError(f"field {name}: shape {f.values.shape}, its axes {f.axes} have {expected}")

    def lookup(self, name: str, Z: Array, SZ: Array, C: Array, P: float | None = None) -> Array:
        """A field at points (Z, SZ, C), multilinear in (Z, SZ, LAMBDA) as a solver looks it up: the
        bounds at (Z, SZ), then LAMBDA = (C - C_MIN) / (C_MAX - C_MIN) clipped to [0, 1]. On a P axis,
        at pressure P, linear in ln P."""
        names = ("P", "Z", "SZ") if "P" in self.axes else ("Z", "SZ")
        grid = tuple(np.log(self.axes[a].nodes) if a == "P" else self.axes[a].nodes for a in names)
        points: tuple[Any, ...] = (Z, SZ)
        if "P" in self.axes:
            if P is None:
                raise ValueError("a table on a P axis is looked up at a pressure P")
            points = (np.full(np.shape(Z), np.log(P)), Z, SZ)
        zs = np.stack(np.broadcast_arrays(*points), axis=-1)
        lo = RegularGridInterpolator(grid, self.fields["C_MIN"].values)(zs)
        hi = RegularGridInterpolator(grid, self.fields["C_MAX"].values)(zs)
        span = np.where(hi > lo, hi - lo, 1.0)
        lam = np.clip((np.asarray(C) - lo) / span, 0.0, 1.0)
        full = (*grid, self.axes["LAMBDA"].nodes)
        values = self.fields[name].values.astype(float)
        return np.asarray(
            RegularGridInterpolator(full, values)(np.concatenate([zs, lam[..., None]], axis=-1))
        )

    def C(self) -> Array:
        """The mean progress variable at every node, from the bounds."""
        lam = self.axes["LAMBDA"].nodes
        lo, hi = self.fields["C_MIN"].values, self.fields["C_MAX"].values
        return np.asarray(lo[..., None] + lam * (hi - lo)[..., None])
