"""The flamelet operator on a Z grid: the residual of the flamelet equations, its Jacobian, and the
source terms from a Cantera mechanism."""

from __future__ import annotations

from typing import Any, Protocol

import cantera as ct
import numpy as np
from numpy.typing import NDArray
from scipy.special import erfcinv

from chemtab.solvers.counterflow_zspace.linear import BlockTridiagonal

Array = NDArray[np.float64]

T_GUESS = 1000.0


class ConvergenceError(RuntimeError):
    """A Newton iteration, a corrector or a temperature solve failed to converge."""


class SourceTerms(Protocol):
    """omega_k/rho (1/s) at the interior nodes and its derivative in the mass fractions."""

    n_species: int

    def __call__(self, Y: Array, jacobian: bool) -> tuple[Array, Array | None]: ...


def erfc_profile(Z: Array, Z_st: float) -> Array:
    """chi(Z) / chi_st for the counterflow profile exp(-2 [erfc^-1(2Z)]^2)."""

    def f(z: Array) -> Array:
        return np.asarray(np.exp(-2.0 * erfcinv(2.0 * np.asarray(z, dtype=float)) ** 2))

    return f(Z) / f(np.array(Z_st))


def z_grid(n: int, Z_st: float, *, clustering: float = 8.0) -> Array:
    """n nodes on [0, 1], denser near Z_st by `clustering` and stretched over the rich side."""
    s = np.linspace(0.0, 1.0, 20001)
    width = np.where(s < Z_st, Z_st, 2.0 * Z_st * (1.0 - Z_st) + Z_st) * 0.6
    density = 1.0 + clustering * np.exp(-0.5 * ((s - Z_st) / width) ** 2)
    cumulative = np.concatenate([[0.0], np.cumsum(0.5 * (density[1:] + density[:-1]) * np.diff(s))])
    Z: Array = np.interp(np.linspace(0.0, cumulative[-1], n), cumulative, s)
    Z[0], Z[-1] = 0.0, 1.0
    return Z


class FlameletOperator:
    """Residual F(Y, lambda) and its Jacobian on a fixed Z grid."""

    def __init__(self, Z: Array, chi_shape: Array, source: SourceTerms, Y_left: Array, Y_right: Array):
        self.Z = np.asarray(Z, dtype=float)
        self.n = len(self.Z) - 2
        self.K = source.n_species
        self.source = source
        self.Y_left = np.asarray(Y_left, dtype=float)
        self.Y_right = np.asarray(Y_right, dtype=float)
        hm = self.Z[1:-1] - self.Z[:-2]
        hp = self.Z[2:] - self.Z[1:-1]
        self.a = 2.0 / (hm * (hm + hp))
        self.c = 2.0 / (hp * (hm + hp))
        self.b = -(self.a + self.c)
        self.half_chi = 0.5 * np.asarray(chi_shape, dtype=float)[1:-1]

    def full(self, Y: Array) -> Array:
        """Interior mass fractions (n, K) with the boundary nodes added: (n + 2, K)."""
        return np.vstack([self.Y_left, Y, self.Y_right])

    def diffusion(self, Y: Array) -> Array:
        """chi_shape/2 d2Y/dZ2 at the interior nodes; the residual's dF/dlambda divided by chi_st."""
        Yf = self.full(Y)
        lap = self.a[:, None] * Yf[:-2] + self.b[:, None] * Yf[1:-1] + self.c[:, None] * Yf[2:]
        return np.asarray(self.half_chi[:, None] * lap)

    def residual(self, Y: Array, lam: float) -> Array:
        """F(Y, lambda) at the interior nodes."""
        S, _ = self.source(Y, False)
        return np.asarray(np.exp(lam) * self.diffusion(Y) + S)

    def linearize(self, Y: Array, lam: float) -> tuple[Array, Array, BlockTridiagonal]:
        """F, dF/dlambda and dF/dY (block tridiagonal)."""
        S, dS = self.source(Y, True)
        assert dS is not None
        D = np.exp(lam) * self.diffusion(Y)
        chi_half = np.exp(lam) * self.half_chi
        blocks = dS + (chi_half * self.b)[:, None, None] * np.eye(self.K)[None]
        return D + S, D, BlockTridiagonal(blocks, chi_half[1:] * self.a[1:], chi_half[:-1] * self.c[:-1])


class CanteraSource:
    """omega_k/rho from a Cantera mechanism at fixed pressure and specific enthalpy per node.

    The temperature follows from h and Y, so at fixed h, dT/dY_m = -h_m/cp; Cantera supplies the
    rates, their derivatives in the concentrations at fixed T (ddCi) and in T at fixed
    concentrations (ddT). The state is that of max(Y, 0): a slightly negative radical would stall
    the chain-branching reactions and make spurious frozen solutions, so a negative mass fraction
    counts as 0, and the Jacobian is that at max(Y, 0), the derivative from above.
    """

    def __init__(self, gas: ct.Solution, h: Array, pressure: float):
        self.gas = gas
        self.h = np.asarray(h, dtype=float)
        self.P = pressure
        self.n_species = gas.n_species
        self.W = gas.molecular_weights.copy()
        gas.derivative_settings = {"skip-third-bodies": False, "skip-falloff": False}

    def set_state(self, j: int, y: Array) -> None:
        """Set the gas to node j's enthalpy and pressure with mass fractions max(y, 0).

        The temperature iteration always starts from T_GUESS, so the state is a function of (h, P, y)
        alone, not of the states set before it.
        """
        try:
            self.gas.TP = T_GUESS, self.P
            self.gas.set_unnormalized_mass_fractions(np.maximum(y, 0.0))
            self.gas.HP = self.h[j], self.P
        except ct.CanteraError as e:
            raise ConvergenceError(f"no temperature at node {j}") from e

    def temperature(self, Y: Array) -> Array:
        """Temperature (K) at the interior nodes."""
        T = np.empty(len(Y))
        for j, y in enumerate(Y):
            self.set_state(j, y)
            T[j] = self.gas.T
        return T

    def net_production(self, Y: Array) -> Array:
        """omega_k (kg m-3 s-1) at the nodes."""
        out = np.empty_like(Y)
        for j, y in enumerate(Y):
            self.set_state(j, y)
            out[j] = self.W * self.gas.net_production_rates
        return out

    def __call__(self, Y: Array, jacobian: bool) -> tuple[Array, Array | None]:
        gas, W = self.gas, self.W
        n, K = Y.shape
        Y = np.maximum(Y, 0.0)
        wdot, rho = np.empty((n, K)), np.empty(n)
        if jacobian:
            T, cp, M = np.empty(n), np.empty(n), np.empty(n)
            h, dwdT, dwdC = np.empty((n, K)), np.empty((n, K)), np.empty((n, K, K))
            # Cantera's dense ddCi costs twice its sparse one.
            ct.use_sparse(True)
        try:
            for j in range(n):
                self.set_state(j, Y[j])
                rho[j] = gas.density
                wdot[j] = gas.net_production_rates
                if jacobian:
                    T[j], cp[j], M[j] = gas.T, gas.cp_mass, gas.mean_molecular_weight
                    h[j] = gas.partial_molar_enthalpies
                    dwdT[j] = gas.net_production_rates_ddT
                    ddCi: Any = gas.net_production_rates_ddCi
                    dwdC[j] = ddCi.toarray()
        finally:
            if jacobian:
                ct.use_sparse(False)
        S = W * wdot / rho[:, None]
        if not jacobian:
            return S, None
        dT = -h / W / cp[:, None]
        drho = -rho[:, None] * M[:, None] / W - rho[:, None] / T[:, None] * dT
        dC = (Y / W)[:, :, None] * drho[:, None, :]
        diag = np.arange(K)
        dC[:, diag, diag] += rho[:, None] / W
        dwdY = dwdC @ dC + dwdT[:, :, None] * dT[:, None, :]
        dS = (W[None, :, None] * dwdY - S[:, :, None] * drho[:, None, :]) / rho[:, None, None]
        return S, dS
