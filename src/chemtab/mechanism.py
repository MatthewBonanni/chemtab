"""Streams and Bilger's mixture fraction on a Cantera mechanism."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from importlib.resources import files

import cantera as ct
import numpy as np
from numpy.typing import NDArray


@dataclass(frozen=True)
class Stream:
    """An inlet stream: mole fractions and temperature."""

    X: Mapping[str, float]
    T: float

    def composition(self) -> str:
        """The mole fractions as a Cantera composition string."""
        return ",".join(f"{k}:{v}" for k, v in self.X.items())


@dataclass(frozen=True)
class StreamStates:
    """Mass fractions and specific enthalpy (J/kg) of both streams at one pressure, and Z_st."""

    Y_oxidizer: NDArray[np.float64]
    Y_fuel: NDArray[np.float64]
    h_oxidizer: float
    h_fuel: float
    Z_st: float


def stream_states(gas: ct.Solution, fuel: Stream, oxidizer: Stream, pressure: float) -> StreamStates:
    """Both streams' mass fractions and enthalpies, and Bilger's stoichiometric mixture fraction."""
    gas.TPX = fuel.T, pressure, fuel.composition()
    Y_fuel, h_fuel = gas.Y.copy(), float(gas.enthalpy_mass)
    gas.TPX = oxidizer.T, pressure, oxidizer.composition()
    Y_ox, h_ox = gas.Y.copy(), float(gas.enthalpy_mass)
    gas.set_equivalence_ratio(1.0, fuel.composition(), oxidizer.composition())
    Z_st = float(gas.mixture_fraction(Y_fuel, Y_ox, "mass", "Bilger"))
    return StreamStates(Y_ox, Y_fuel, h_ox, h_fuel, Z_st)


def mixture_fraction(phi: float, Z_st: float) -> float:
    """Bilger's mixture fraction of the streams mixed at equivalence ratio phi:
    phi = Z (1 - Z_st) / (Z_st (1 - Z))."""
    return phi * Z_st / (1.0 - Z_st + phi * Z_st)


def equivalence_ratio(Z: NDArray[np.float64], Z_st: float) -> NDArray[np.float64]:
    """The equivalence ratio of the streams mixed at mixture fraction Z (below 1)."""
    Z = np.asarray(Z, dtype=float)
    return np.asarray(Z * (1.0 - Z_st) / (Z_st * (1.0 - Z)))


@dataclass(frozen=True)
class BundledMechanism:
    """A mechanism shipped with chemtab in chemtab/mechanisms/, and how to cite it."""

    file: str
    title: str
    scope: str
    citation: str
    url: str


BUNDLED: dict[str, BundledMechanism] = {
    m.file: m
    for m in (
        BundledMechanism(
            "ffcm2.yaml",
            "FFCM-2, Foundational Fuel Chemistry Model Version 2.0",
            "C0 to C4 fuels, including methane",
            "Y. Zhang, W. Dong, L. Vandewalle, R. Xu, G. P. Smith and H. Wang, Foundational Fuel "
            "Chemistry Model Version 2.0 (FFCM-2), 2023",
            "https://web.stanford.edu/group/haiwanglab/FFCM2",
        ),
    )
}


def mechanism_path(name: str) -> str:
    """The path of a mechanism bundled with chemtab (e.g. "ffcm2.yaml"); any other name as given."""
    if name in BUNDLED:
        return str(files("chemtab") / "mechanisms" / name)
    return name
