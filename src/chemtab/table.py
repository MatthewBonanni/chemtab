"""A table as plain arrays: named axes, fields on subsets of them, tags, model data and provenance."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
from numpy.typing import NDArray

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
    the species block, pressure (Pa), model data and provenance."""

    model: str
    thermodynamics: str
    axes: dict[str, Axis]
    fields: dict[str, Field]
    species: list[str]
    pressure: float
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

    def C(self) -> Array:
        """The mean progress variable at every node, from the bounds."""
        lam = self.axes["LAMBDA"].nodes
        lo, hi = self.fields["C_MIN"].values, self.fields["C_MAX"].values
        return np.asarray(lo[..., None] + lam * (hi - lo)[..., None])
