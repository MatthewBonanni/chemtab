"""The fpv model: a flamelet library -> a table on (Z, SZ, LAMBDA) in Mallard's format.

Every field of every flamelet is integrated over a beta PDF in Z at each node of the library's Z grid
(the table's Z axis) and each normalized variance SZ; the flamelets are ordered by C_st, and each
(Z, SZ) column is remapped from that label to LAMBDA between the column's least and largest mean C.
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
from chemtab.remap import remap
from chemtab.table import Axis, Field, Provenance, Stream, Table

Array = NDArray[np.float64]


@dataclass(frozen=True)
class Report:
    """What the build did: the flamelets in label order (C_st, chi_st, branch) and the flamelets
    dropped per (Z, SZ) column."""

    C_st: Array
    chi_st: Array
    branch: NDArray[np.int64]
    dropped: NDArray[np.int64]


def sz_nodes(n: int, exponent: float = 3.0) -> Array:
    """n normalized variances from 0 to 1, (k / (n - 1))^exponent: dense where the flame is resolved."""
    if n < 2:
        raise ValueError("the SZ axis needs at least 2 nodes")
    return np.asarray(np.linspace(0.0, 1.0, n) ** exponent)


def integrate(fields: Mapping[str, Array], Z: Array, SZ: Array) -> dict[str, Array]:
    """Beta-PDF means of fields (n_flamelets, n_Z) with mean Z at each node and each SZ.

    Returns arrays (n_flamelets, n_Z, n_SZ).
    """
    W = np.stack([beta_matrix(Z, Z, float(s)) for s in SZ], axis=-1)
    return {name: np.einsum("fz,mzs->fms", v, W) for name, v in fields.items()}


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
    Z = library.Z
    SZ = sz_nodes(n_SZ, SZ_exponent)
    LAMBDA = np.linspace(0.0, 1.0, n_LAMBDA)
    mean = integrate(flat, Z, SZ)
    C = sum(w * mean[f"Y_{s}"] for s, w in progress_weights.items())
    r = remap(np.asarray(C), mean, LAMBDA)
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
    return table, Report(np.asarray(C_lab[order]), chi, branch, r.dropped)
