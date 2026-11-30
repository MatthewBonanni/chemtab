"""Thermochemical states -> the fields of Mallard's fpv / saghafian2015 contract.

Saghafian, Terrapon & Pitsch (2015): gamma(T) = GAMMA0 + A_GAMMA (T - T0) about each tabulated state,
with A_GAMMA = d(cp/cv)/dT = -R (dcv/dT) / cv^2 at fixed composition, in closed form from the NASA
polynomials. The optional exponents complete the model: mu ~ T^A_MU, kappa/cp ~ T^A_KAPPA_CP, and the
source's activation temperature T_A = T^2 d(ln omega_C)/dT at fixed density and composition.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.library import Library, weight_vector

Array = NDArray[np.float64]

UNITS = {
    "T0": "K",
    "E0": "J kg-1",
    "R": "J kg-1 K-1",
    "GAMMA0": "1",
    "A_GAMMA": "K-1",
    "RHO0": "kg m-3",
    "MU": "Pa s",
    "KAPPA": "W m-1 K-1",
    "CP": "J kg-1 K-1",
    "OMEGA_C": "kg m-3 s-1",
    "HRR": "W m-3",
    "A_MU": "1",
    "A_KAPPA_CP": "1",
    "T_A": "K",
}

_REL_DT = 1e-4


class _NasaCp:
    """d cp_k / dT (J kg-1 K-2) of every species from its 7-coefficient NASA polynomials."""

    def __init__(self, gas: ct.Solution):
        K = gas.n_species
        self.T_mid = np.empty(K)
        self.low = np.empty((K, 4))
        self.high = np.empty((K, 4))
        for k in range(K):
            thermo = gas.species(k).thermo
            if type(thermo).__name__ != "NasaPoly2":
                raise ValueError(f"species {gas.species_name(k)}: A_GAMMA needs NASA-7 thermodynamics")
            c = thermo.coeffs
            self.T_mid[k] = c[0]
            self.high[k] = c[2:6]
            self.low[k] = c[9:13]
        self.R_k = ct.gas_constant / gas.molecular_weights

    def dcp_dT(self, T: float) -> Array:
        a = np.where((T > self.T_mid)[:, None], self.high, self.low)
        return np.asarray(self.R_k * (a[:, 0] + T * (2 * a[:, 1] + T * (3 * a[:, 2] + T * 4 * a[:, 3]))))


def state_fields(
    gas: ct.Solution,
    T: Array,
    Y: Array,
    pressure: float,
    progress_weights: Mapping[str, float],
    species: Sequence[str],
) -> dict[str, Array]:
    """The contract's fields at states (T[i], Y[i]) and pressure: each an array of T's shape."""
    T = np.asarray(T, dtype=float)
    shape = T.shape
    T_flat = T.ravel()
    Y_flat = np.asarray(Y, dtype=float).reshape(len(T_flat), gas.n_species)
    out = {name: np.empty(len(T_flat)) for name in UNITS}
    for name in species:
        out[f"Y_{name}"] = np.empty(len(T_flat))
    idx = {name: gas.species_index(name) for name in species}
    wC = weight_vector(gas, progress_weights) * gas.molecular_weights
    nasa = _NasaCp(gas)
    for i, (t, y) in enumerate(zip(T_flat, Y_flat, strict=True)):
        gas.TPY = t, pressure, y
        rho, cp, cv = gas.density, gas.cp_mass, gas.cv_mass
        R = cp - cv
        omega_C = float(wC @ gas.net_production_rates)
        out["T0"][i] = t
        out["E0"][i] = gas.int_energy_mass
        out["R"][i] = R
        out["GAMMA0"][i] = cp / cv
        out["A_GAMMA"][i] = -R * float(gas.Y @ nasa.dcp_dT(t)) / cv**2
        out["RHO0"][i] = rho
        out["MU"][i] = gas.viscosity
        out["KAPPA"][i] = gas.thermal_conductivity
        out["CP"][i] = cp
        out["OMEGA_C"][i] = omega_C
        out["HRR"][i] = gas.heat_release_rate
        for name, k in idx.items():
            out[f"Y_{name}"][i] = gas.Y[k]
        dT = _REL_DT * t
        gas.TPY = t + dT, pressure, y
        mu_p, kcp_p = gas.viscosity, gas.thermal_conductivity / gas.cp_mass
        gas.TPY = t - dT, pressure, y
        mu_m, kcp_m = gas.viscosity, gas.thermal_conductivity / gas.cp_mass
        dlnT = np.log((t + dT) / (t - dT))
        out["A_MU"][i] = np.log(mu_p / mu_m) / dlnT
        out["A_KAPPA_CP"][i] = np.log(kcp_p / kcp_m) / dlnT
        gas.TDY = t + dT, rho, y
        w_p = float(wC @ gas.net_production_rates)
        gas.TDY = t - dT, rho, y
        w_m = float(wC @ gas.net_production_rates)
        same_sign = w_p * w_m > 0.0 and w_p * omega_C > 0.0
        out["T_A"][i] = t * t * np.log(w_p / w_m) / (2 * dT) if same_sign else 0.0
    return {name: v.reshape(shape) for name, v in out.items()}


def library_fields(
    gas: ct.Solution, library: Library, progress_weights: Mapping[str, float], species: Sequence[str]
) -> dict[str, Array]:
    """The fields of every flamelet of the library: (n_flamelets, n_Z) each."""
    T = np.array([f.T for f in library.flamelets])
    Y = np.array([f.Y for f in library.flamelets])
    return state_fields(gas, T, Y, library.pressure, progress_weights, species)
