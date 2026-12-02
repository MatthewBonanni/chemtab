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

    def lookup(
        self, name: str, Z: Array, SZ: Array, C: Array, P: float | None = None, H: Array | None = None
    ) -> Array:
        """A field at points (Z, SZ, C), multilinear as a solver looks it up, with each bounds axis
        located from the axes before it: on an H_NORM axis, H_NORM = (H - H_MIN) / (H_MAX - H_MIN)
        at the points' enthalpy H (J/kg), then LAMBDA = (C - C_MIN) / (C_MAX - C_MIN), both clipped
        to [0, 1]. On a P axis, at pressure P, linear in ln P."""
        grid: list[Array] = []
        points: list[Any] = []
        if "P" in self.axes:
            if P is None:
                raise ValueError("a table on a P axis is looked up at a pressure P")
            grid.append(np.log(self.axes["P"].nodes))
            points.append(np.full(np.shape(Z), np.log(P)))
        grid += [self.axes["Z"].nodes, self.axes["SZ"].nodes]
        points += [Z, SZ]

        def locate(value: Any, lo_name: str, hi_name: str) -> Array:
            at = np.stack(np.broadcast_arrays(*points), axis=-1)
            lo = RegularGridInterpolator(tuple(grid), self.fields[lo_name].values)(at)
            hi = RegularGridInterpolator(tuple(grid), self.fields[hi_name].values)(at)
            return np.asarray(np.clip((np.asarray(value) - lo) / np.where(hi > lo, hi - lo, 1.0), 0.0, 1.0))

        if "H_NORM" in self.axes:
            if H is None:
                raise ValueError("a table on an H_NORM axis is looked up at an enthalpy H")
            points.append(locate(H, "H_MIN", "H_MAX"))
            grid.append(self.axes["H_NORM"].nodes)
        points.append(locate(C, "C_MIN", "C_MAX"))
        grid.append(self.axes["LAMBDA"].nodes)
        values = self.fields[name].values.astype(float)
        return np.asarray(
            RegularGridInterpolator(tuple(grid), values)(np.stack(np.broadcast_arrays(*points), axis=-1))
        )

    def C(self) -> Array:
        """The mean progress variable at every node, from the bounds."""
        lam = self.axes["LAMBDA"].nodes
        lo, hi = self.fields["C_MIN"].values, self.fields["C_MAX"].values
        return np.asarray(lo[..., None] + lam * (hi - lo)[..., None])
