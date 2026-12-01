"""The fpv model: a flamelet library -> a table on (Z, SZ, LAMBDA) in Mallard's format.

Every field of every flamelet is integrated over a beta PDF in Z at each node of the library's Z grid
(the table's Z axis) and each normalized variance SZ; the flamelets are ordered by C_st, and each
(Z, SZ) column is remapped from that label to LAMBDA between the column's least and largest mean C.
The report gives each field's interpolation error: the table's multilinear lookup against the
manifold at the midpoints between its nodes.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.library import Library
from chemtab.manifold import UNITS, library_fields
from chemtab.pdf import beta_matrix
from chemtab.remap import Remapped, remap
from chemtab.table import Axis, Field, Provenance, Stream, Table

Array = NDArray[np.float64]


@dataclass(frozen=True)
class Report:
    """What the build did: the flamelets in label order (C_st, chi_st, branch), the flamelets
    dropped per (Z, SZ) column, and the table's interpolation error per field (interpolation_error)."""

    C_st: Array
    chi_st: Array
    branch: NDArray[np.int64]
    dropped: NDArray[np.int64]
    interpolation_error: dict[str, float]


@dataclass(frozen=True)
class Manifold:
    """What the table tabulates: every field of every flamelet, in label order, and their progress
    variable C, on the source's Z grid. evaluate() gives the table's values at any nodes."""

    Z: Array
    fields: dict[str, Array]
    C: Array

    def evaluate(self, Z: Array, SZ: Array, LAMBDA: Array) -> Remapped:
        """The bounds and fields at the nodes (Z, SZ, LAMBDA): beta-PDF means, then the remap."""
        names = list(self.fields)
        mean = integrate({"C": self.C, **self.fields}, self.Z, SZ, Z)
        return remap(mean.pop("C"), {n: mean[n] for n in names}, LAMBDA)


def sz_nodes(n: int, exponent: float = 3.0) -> Array:
    """n normalized variances from 0 to 1, (k / (n - 1))^exponent: dense where the flame is resolved."""
    if n < 2:
        raise ValueError("the SZ axis needs at least 2 nodes")
    return np.asarray(np.linspace(0.0, 1.0, n) ** exponent)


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


def interpolation_error(
    manifold: Manifold, Z: Array, SZ: Array, LAMBDA: Array, table: Remapped, block: int = 8
) -> dict[str, float]:
    """The largest error of the table on (Z, SZ, LAMBDA), multilinear, against the manifold at the
    midpoints of its intervals, per field, relative to the field's range on the table's nodes.

    table holds the table's values at the nodes. The bounds C_MIN and C_MAX are interpolated on
    (Z, SZ), every other field on all three axes; the manifold is evaluated `block` Z intervals at a
    time. A field constant on the table has error 0.
    """
    coarse = {"C_MIN": table.C_MIN, "C_MAX": table.C_MAX, **table.fields}
    scale = {n: float(np.max(v) - np.min(v)) for n, v in coarse.items()}
    worst = dict.fromkeys(coarse, 0.0)
    SZ_fine, LAMBDA_fine = midpoints(SZ), midpoints(LAMBDA)
    for i0 in range(0, len(Z) - 1, block):
        i1 = min(i0 + block, len(Z) - 1)
        fine = manifold.evaluate(midpoints(Z[i0 : i1 + 1]), SZ_fine, LAMBDA_fine)
        for name, v in {"C_MIN": fine.C_MIN, "C_MAX": fine.C_MAX, **fine.fields}.items():
            interpolated = coarse[name][i0 : i1 + 1]
            for axis in range(v.ndim):
                interpolated = _refine(interpolated, axis)
            worst[name] = max(worst[name], float(np.max(np.abs(interpolated - v))))
    return {n: worst[n] / scale[n] if scale[n] > 0 else 0.0 for n in coarse}


def _refine(v: Array, axis: int) -> Array:
    v = np.moveaxis(v, axis, 0)
    out = np.empty((2 * v.shape[0] - 1, *v.shape[1:]))
    out[::2] = v
    out[1::2] = 0.5 * (v[1:] + v[:-1])
    return np.moveaxis(out, 0, axis)


def _stream(gas: ct.Solution, Y: Array, T: float) -> Stream:
    return Stream(T, {gas.species_names[k]: float(y) for k, y in enumerate(Y) if y > 0.0})


def build(
    gas: ct.Solution,
    library: Library,
    progress_weights: Mapping[str, float],
    species: Sequence[str],
    provenance: Provenance,
    *,
    n_SZ: int = 11,
    n_LAMBDA: int = 51,
    SZ_exponent: float = 3.0,
) -> tuple[Table, Report]:
    """The fpv / saghafian2015 table of a library; the progress variable's species join the species block."""
    block = list(species) + [s for s in progress_weights if s not in species]
    flat = library_fields(gas, library, progress_weights, block)
    C_lab = library.C_st(gas, progress_weights)
    order = np.argsort(C_lab, kind="stable")
    flat = {name: v[order] for name, v in flat.items()}
    manifold = Manifold(library.Z, flat, library.progress(gas, progress_weights)[order])
    Z = library.Z
    SZ = sz_nodes(n_SZ, SZ_exponent)
    LAMBDA = np.linspace(0.0, 1.0, n_LAMBDA)
    r = manifold.evaluate(Z, SZ, LAMBDA)
    full = ("Z", "SZ", "LAMBDA")
    fields = {
        "C_MIN": Field(r.C_MIN, ("Z", "SZ"), "1"),
        "C_MAX": Field(r.C_MAX, ("Z", "SZ"), "1"),
    }
    for name, values in r.fields.items():
        fields[name] = Field(values, full, UNITS.get(name, "1"))
    streams = library.streams
    table = Table(
        model="fpv",
        thermodynamics="saghafian2015",
        axes={
            "Z": Axis(Z, "1", "Z", "identity"),
            "SZ": Axis(
                SZ,
                "1",
                "ZVAR",
                "normalized-variance",
                of="Z",
                grid="power",
                grid_parameters={"exponent": SZ_exponent},
            ),
            "LAMBDA": Axis(LAMBDA, "1", "C", "bounds", grid="uniform"),
        },
        fields=fields,
        species=block,
        pressure=library.pressure,
        transport="unity-lewis",
        stoichiometric_mixture_fraction=library.Z_st,
        progress_variable=dict(progress_weights),
        streams={
            "fuel": _stream(gas, streams.Y_fuel, library.fuel.T),
            "oxidizer": _stream(gas, streams.Y_oxidizer, library.oxidizer.T),
        },
        provenance=provenance,
        pdf={"Z": "beta", "SZ": "none", "LAMBDA": "delta"},
    )
    branch = np.array([library.flamelets[i].branch for i in order], dtype=np.int64)
    chi = np.array([library.flamelets[i].chi_st for i in order])
    error = interpolation_error(manifold, Z, SZ, LAMBDA, r)
    return table, Report(np.asarray(C_lab[order]), chi, branch, r.dropped, error)
