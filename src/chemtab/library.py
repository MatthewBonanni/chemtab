"""A family of flamelets on one Z grid, labeled by C_st = C(Z_st): the source's output, closed by mixing."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.mechanism import Stream, StreamStates
from chemtab.sources.zspace import SCurve

Array = NDArray[np.float64]

MIXING = -1


@dataclass(frozen=True)
class Flamelet:
    """One flamelet on the library's Z grid, boundaries included.

    branch: BURNING, UNSTABLE or EXTINGUISHED (chemtab.sources.zspace), or MIXING for the mixing solution.
    """

    chi_st: float
    branch: int
    T: Array
    Y: Array


@dataclass(frozen=True)
class Library:
    """The flamelets of one mechanism, pressure and pair of streams on a common Z grid."""

    mechanism: str
    pressure: float
    fuel: Stream
    oxidizer: Stream
    streams: StreamStates
    Z: Array
    flamelets: tuple[Flamelet, ...]

    @property
    def Z_st(self) -> float:
        """The stoichiometric mixture fraction."""
        return self.streams.Z_st

    def progress(self, gas: ct.Solution, weights: Mapping[str, float]) -> Array:
        """C(Z) of every flamelet: (n_flamelets, n_Z)."""
        return np.array([f.Y @ weight_vector(gas, weights) for f in self.flamelets])

    def C_st(self, gas: ct.Solution, weights: Mapping[str, float]) -> Array:
        """C at Z_st of every flamelet, the label that orders them."""
        return np.array([np.interp(self.Z_st, self.Z, c) for c in self.progress(gas, weights)])


def weight_vector(gas: ct.Solution, weights: Mapping[str, float]) -> Array:
    """Progress-variable weights by species name as a vector over the mechanism's species."""
    w = np.zeros(gas.n_species)
    for name, value in weights.items():
        w[gas.species_index(name)] = value
    return w


def default_progress_variable(gas: ct.Solution) -> dict[str, float]:
    """Y_H2O for hydrogen; Y_CO2 + Y_CO + Y_H2O + Y_H2 when the mechanism has carbon (Ihme & Pitsch)."""
    names = ["CO2", "CO", "H2O", "H2"] if "C" in gas.element_names else ["H2O"]
    return {name: 1.0 for name in names if name in gas.species_names}


def from_s_curve(curve: SCurve, mechanism: str) -> Library:
    """Every flamelet of the S-curve, then the mixing solution (h and Y linear in Z, frozen).

    Mass fractions are clipped at zero: Newton's round-off leaves traces near -1e-40.
    """
    problem = curve.problem
    flamelets = [
        Flamelet(p.chi_st, p.branch, T, np.maximum(problem.op.full(p.Y), 0.0))
        for p, T in zip(curve.points, curve.T, strict=True)
    ]
    mixing_Y = np.array([problem.mixed(z) for z in problem.Z])
    flamelets.append(Flamelet(0.0, MIXING, problem.mixing_temperature(), mixing_Y))
    return Library(
        mechanism,
        problem.P,
        problem.fuel,
        problem.oxidizer,
        problem.streams,
        problem.Z.copy(),
        tuple(flamelets),
    )
