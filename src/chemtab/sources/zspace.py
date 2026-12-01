"""Steady flamelets in mixture-fraction space, traced over chi_st by pseudo-arclength continuation.

The flamelet equations with unity Lewis number,

    chi(Z)/2 d2Y_k/dZ2 + omega_k / rho = 0,    Y(0) = Y_oxidizer,  Y(1) = Y_fuel,

with the specific enthalpy linear in Z and chi(Z) = chi_st f(Z) / f(Z_st), f the counterflow
(erfc) profile. The unknowns are the mass fractions at the interior nodes, ordered node-major,
so the Jacobian is block tridiagonal. The parameter is lambda = ln(chi_st).
"""

from __future__ import annotations

import hashlib
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, ClassVar, Protocol

import cantera as ct
import numpy as np
import scipy.sparse as sp
from numpy.typing import NDArray
from scipy.sparse.linalg import splu
from scipy.special import erfcinv

from chemtab.config import ConfigError, Reader, count
from chemtab.mechanism import Stream, stream_states
from chemtab.states import StateSet, Streams

Array = NDArray[np.float64]


BURNING, UNSTABLE, EXTINGUISHED = 0, 1, 2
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
    Z = np.interp(np.linspace(0.0, cumulative[-1], n), cumulative, s)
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
        n, K = self.n, self.K
        node = np.arange(n)[:, None, None] * K
        rows = node + np.arange(K)[None, :, None] + np.zeros((1, 1, K), dtype=int)
        cols = node + np.arange(K)[None, None, :] + np.zeros((1, K, 1), dtype=int)
        self._block_rows, self._block_cols = rows.ravel(), cols.ravel()
        eye = np.arange(K)
        self._lo_rows = (np.arange(1, n)[:, None] * K + eye).ravel()
        self._lo_cols = self._lo_rows - K
        self._up_rows = (np.arange(n - 1)[:, None] * K + eye).ravel()
        self._up_cols = self._up_rows + K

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

    def linearize(self, Y: Array, lam: float) -> tuple[Array, Array, sp.csc_matrix]:
        """F, dF/dlambda and dF/dY (sparse, block tridiagonal)."""
        S, dS = self.source(Y, True)
        assert dS is not None
        D = np.exp(lam) * self.diffusion(Y)
        chi_half = np.exp(lam) * self.half_chi
        blocks = dS + (chi_half * self.b)[:, None, None] * np.eye(self.K)[None]
        lo = np.repeat(chi_half[1:] * self.a[1:], self.K)
        up = np.repeat(chi_half[:-1] * self.c[:-1], self.K)
        N = self.n * self.K
        J = sp.csc_matrix(
            (
                np.concatenate([blocks.ravel(), lo, up]),
                (
                    np.concatenate([self._block_rows, self._lo_rows, self._up_rows]),
                    np.concatenate([self._block_cols, self._lo_cols, self._up_cols]),
                ),
            ),
            shape=(N, N),
        )
        return D + S, D, J


class CanteraSource:
    """omega_k/rho from a Cantera mechanism at fixed pressure and specific enthalpy per node.

    The temperature follows from h and Y, so at fixed h, dT/dY_m = -h_m/cp; Cantera supplies the
    rates, their derivatives in the concentrations at fixed T (ddCi) and in T at fixed
    concentrations (ddT).
    """

    def __init__(self, gas: ct.Solution, h: Array, pressure: float):
        self.gas = gas
        self.h = np.asarray(h, dtype=float)
        self.P = pressure
        self.n_species = gas.n_species
        self.W = gas.molecular_weights.copy()
        gas.derivative_settings = {"skip-third-bodies": False, "skip-falloff": False}

    def set_state(self, j: int, y: Array) -> None:
        """Set the gas to node j's enthalpy and pressure with mass fractions y.

        The temperature iteration always starts from T_GUESS, so the state is a function of (h, P, y)
        alone, not of the states set before it.
        """
        try:
            self.gas.TP = T_GUESS, self.P
            self.gas.set_unnormalized_mass_fractions(y)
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
        S = np.empty((n, K))
        dS = np.empty((n, K, K)) if jacobian else None
        diag = np.arange(K)
        for j in range(n):
            y = Y[j]
            self.set_state(j, y)
            rho, T = gas.density, gas.T
            S[j] = W * gas.net_production_rates / rho
            if dS is None:
                continue
            dT = -gas.partial_molar_enthalpies / W / gas.cp_mass
            drho = -rho * gas.mean_molecular_weight / W - rho / T * dT
            dC = np.outer(y / W, drho)
            dC[diag, diag] += rho / W
            dwdC = gas.net_production_rates_ddCi
            dwdY = (dwdC @ dC if sp.issparse(dwdC) else np.asarray(dwdC) @ dC) + np.outer(
                gas.net_production_rates_ddT, dT
            )
            dS[j] = (W[:, None] * dwdY - np.outer(S[j], drho)) / rho
        return S, dS


@dataclass
class Point:
    """A converged flamelet: lambda, interior mass fractions and branch (BURNING, UNSTABLE, EXTINGUISHED).

    Along one continuation the branch counts the turning points passed before the point.
    """

    lam: float
    Y: Array
    branch: int
    newton_iterations: int = 0

    @property
    def chi_st(self) -> float:
        """Scalar dissipation rate at Z_st (1/s)."""
        return float(np.exp(self.lam))


@dataclass
class ContinuationSettings:
    """Step sizes in arclength, Newton limits and tolerances of the continuation.

    ds_initial, ds_min, ds_max: arclength steps; weight_Y: weight of the state's RMS against
    lambda in the arclength; max_dT: largest temperature change (K) at any node in one step;
    max_angle: largest angle (rad) between the tangents at the two ends of a step, which shortens
    the steps where the curve turns, at the extinction point above all; max_newton: corrector
    iterations before a step is rejected; fast_newton: iterations at or below which the step grows
    (if it turned by less than half of max_angle); rtol, atol: convergence of the mass fractions;
    max_steps: steps before the continuation gives up.
    """

    ds_initial: float = 0.1
    ds_min: float = 1e-6
    ds_max: float = 0.5
    weight_Y: float = 10.0
    max_dT: float = 50.0
    max_angle: float = 0.1
    max_newton: int = 8
    fast_newton: int = 3
    rtol: float = 1e-7
    atol: float = 1e-10
    max_steps: int = 2000


@dataclass
class ContinuationResult:
    """The converged points in order, why the continuation stopped, the rejected steps and the
    turning points as (lambda, index of the first point after it)."""

    points: list[Point]
    reason: str
    steps_rejected: int = 0
    turning_points: list[tuple[float, int]] = field(default_factory=list)


@dataclass
class ContinuationState:
    """A continuation after its last accepted step, everything its next step depends on: the points so
    far, the unit tangent (tY, tl) at the last one, the arclength step ds, the current branch, the last
    point's temperature, the steps attempted and rejected, and the turning points passed."""

    points: list[Point]
    tY: Array
    tl: float
    ds: float
    branch: int
    T: Array | None
    attempts: int = 0
    steps_rejected: int = 0
    turning_points: list[tuple[float, int]] = field(default_factory=list)


def _converged(dY: Array, Y: Array, s: ContinuationSettings) -> bool:
    return bool(np.all(np.abs(dY) <= s.atol + s.rtol * np.abs(Y)))


def solve_fixed(
    op: FlameletOperator, Y0: Array, lam: float, settings: ContinuationSettings | None = None
) -> tuple[Array, int]:
    """Damped Newton at fixed chi_st, with pseudo-transient continuation when Newton stalls."""
    s = settings or ContinuationSettings()
    Y = Y0.copy()
    shape = Y.shape
    dt = 1e-7
    for outer in range(200):
        try:
            return _damped_newton(op, Y, lam, s), outer
        except ConvergenceError:
            pass
        for _ in range(10):
            Y, ok = _implicit_euler(op, Y, lam, dt, s)
            dt = dt * 2.0 if ok else dt / 4.0
        Y = Y.reshape(shape)
    raise ConvergenceError("no steady solution from the initial state")


def _damped_newton(op: FlameletOperator, Y0: Array, lam: float, s: ContinuationSettings) -> Array:
    Y = Y0.copy()
    for _ in range(50):
        F, _, J = op.linearize(Y, lam)
        lu = splu(J)
        dY = lu.solve(-F.ravel()).reshape(Y.shape)
        if _converged(dY, Y, s):
            return np.asarray(Y + dY)
        alpha = 1.0
        norm = np.linalg.norm(dY)
        while alpha > 1e-4:
            trial = Y + alpha * dY
            step = lu.solve(-op.residual(trial, lam).ravel())
            if np.linalg.norm(step) < (1.0 - 0.5 * alpha) * norm:
                break
            alpha *= 0.5
        else:
            raise ConvergenceError("damped Newton stalled")
        Y = trial
    raise ConvergenceError("damped Newton did not converge")


def _implicit_euler(
    op: FlameletOperator, Y0: Array, lam: float, dt: float, s: ContinuationSettings
) -> tuple[Array, bool]:
    Y = Y0.copy()
    shift = sp.identity(op.n * op.K, format="csc") / dt
    for _ in range(6):
        F, _, J = op.linearize(Y, lam)
        G = F - (Y - Y0) / dt
        dY = splu((J - shift).tocsc()).solve(-G.ravel()).reshape(Y.shape)
        Y = Y + dY
        if _converged(dY, Y, s):
            return Y, True
    return Y0, False


class ArclengthContinuation:
    """Pseudo-arclength continuation of F(Y, lambda) = 0 in lambda = ln(chi_st).

    The arclength uses the inner product <u, v> = w^2 (u_Y . v_Y)/n + u_lam v_lam, w = weight_Y,
    so the state counts as its RMS over the nodes. Steps grow after fast corrector convergence and
    are halved on failure or when the temperature (if `temperature` is given) moves by more than
    max_dT anywhere.
    """

    def __init__(
        self,
        op: FlameletOperator,
        settings: ContinuationSettings | None = None,
        temperature: Callable[[Array], Array] | None = None,
    ):
        self.op = op
        self.s = settings or ContinuationSettings()
        self.temperature = temperature
        self.w2 = self.s.weight_Y**2 / op.n

    def _bordered(self, J: sp.csc_matrix, Fl: Array, tY: Array, tl: float) -> sp.csc_matrix:
        N = J.shape[0]
        col = sp.csc_matrix(Fl.reshape(N, 1))
        row = sp.csr_matrix(np.concatenate([self.w2 * tY.ravel(), [tl]]).reshape(1, N + 1))
        return sp.vstack([sp.hstack([J, col]), row], format="csc")

    def tangent(self, Y: Array, lam: float, tY: Array, tl: float) -> tuple[Array, float]:
        """The unit tangent at (Y, lam), oriented along the previous tangent (tY, tl)."""
        _, Fl, J = self.op.linearize(Y, lam)
        rhs = np.zeros(J.shape[0] + 1)
        rhs[-1] = 1.0
        x = splu(self._bordered(J, Fl, tY, tl)).solve(rhs)
        uY, ul = x[:-1].reshape(Y.shape), float(x[-1])
        norm = np.sqrt(self.w2 * np.sum(uY**2) + ul**2)
        return uY / norm, ul / norm

    def corrector(self, Y0: Array, lam0: float, tY: Array, tl: float, ds: float) -> tuple[Array, float, int]:
        """Newton on F = 0 and the arclength condition from the predictor (Y0, lam0) + ds (tY, tl).

        Returns the converged Y, lambda and the number of iterations; raises ConvergenceError.
        """
        Y, lam = Y0 + ds * tY, lam0 + ds * tl
        for it in range(1, self.s.max_newton + 1):
            F, Fl, J = self.op.linearize(Y, lam)
            g = self.w2 * np.sum(tY * (Y - Y0)) + tl * (lam - lam0) - ds
            rhs = -np.concatenate([F.ravel(), [g]])
            x = splu(self._bordered(J, Fl, tY, tl)).solve(rhs)
            if not np.all(np.isfinite(x)):
                break
            dY, dl = x[:-1].reshape(Y.shape), float(x[-1])
            Y, lam = Y + dY, lam + dl
            if _converged(dY, Y, self.s) and abs(dl) <= self.s.atol + self.s.rtol:
                return Y, lam, it
        raise ConvergenceError("corrector did not converge")

    def run(
        self,
        Y0: Array,
        lam0: float,
        *,
        lam_min: float,
        lam_max: float,
        stop: Callable[[Point], bool] | None = None,
        direction: float = 1.0,
        state: ContinuationState | None = None,
        on_step: Callable[[ContinuationState], None] | None = None,
    ) -> ContinuationResult:
        """Trace the curve from a converged (Y0, lam0), starting towards increasing chi_st (direction > 0).

        Given a state saved by on_step, which is called after every accepted step, the continuation
        replays stop over its points and resumes, taking the steps it would have taken without stopping.
        """
        s = self.s
        if state is None:
            _, Fl, J = self.op.linearize(Y0, lam0)
            dYdl = splu(J).solve(-Fl.ravel()).reshape(Y0.shape)
            sign = float(np.sign(direction))
            tY, tl = self.tangent(Y0, lam0, sign * dYdl, sign)
            T0 = self.temperature(Y0) if self.temperature else None
            state = ContinuationState([Point(lam0, Y0.copy(), 0)], tY, tl, s.ds_initial, 0, T0)
        st = state

        def result(reason: str) -> ContinuationResult:
            return ContinuationResult(st.points, reason, st.steps_rejected, st.turning_points)

        def finished(point: Point) -> str | None:
            if point.lam > lam_max or point.lam < lam_min:
                return "chi_st out of range"
            if stop is not None and stop(point):
                return "stop condition"
            return None

        for point in st.points[1:]:
            if reason := finished(point):
                return result(reason)
        while st.attempts < s.max_steps:
            st.attempts += 1
            p = st.points[-1]
            try:
                Y, lam, its = self.corrector(p.Y, p.lam, st.tY, st.tl, st.ds)
                T = self.temperature(Y) if self.temperature else None
                if T is not None and st.T is not None and np.max(np.abs(T - st.T)) > s.max_dT:
                    raise ConvergenceError("temperature step too large")
            except ConvergenceError:
                st.steps_rejected += 1
                st.ds *= 0.5
                if st.ds < s.ds_min:
                    return result("step size below ds_min")
                continue
            tY_new, tl_new = self.tangent(Y, lam, st.tY, st.tl)
            cos = self.w2 * float(np.sum(st.tY * tY_new)) + st.tl * tl_new
            angle = float(np.arccos(np.clip(cos, -1.0, 1.0)))
            if angle > s.max_angle and st.ds > s.ds_min:
                st.steps_rejected += 1
                st.ds *= 0.5
                continue
            if np.sign(tl_new) != np.sign(st.tl):
                st.branch += 1
                st.turning_points.append((lam, len(st.points)))
            st.tY, st.tl, st.T = tY_new, tl_new, T
            point = Point(lam, Y, st.branch, its)
            st.points.append(point)
            if its <= s.fast_newton and angle < 0.5 * s.max_angle:
                st.ds = min(1.5 * st.ds, s.ds_max)
            elif its >= s.max_newton - 2:
                st.ds *= 0.7
            if on_step is not None:
                on_step(st)
            if reason := finished(point):
                return result(reason)
        return result("max_steps")


def fold_from_points(points: list[Point], values: list[float]) -> tuple[float, float]:
    """lambda and a value at the extinction turning point of the S-curve's points (fold)."""
    return fold(np.array([p.lam for p in points]), np.array([p.branch for p in points]), np.asarray(values))


def fold(lam: Array, branch: NDArray[Any], values: Array) -> tuple[float, float]:
    """lambda and a value at the extinction turning point, by parabolas through the 3 points around it,
    of points in the order of the S-curve.

    The extinction point is the largest lambda of the burning and unstable branches (branch 0 and 1).
    """
    lams = np.where(branch <= UNSTABLE, lam, -np.inf)
    i = int(np.clip(np.argmax(lams), 1, len(lams) - 2))
    seg = np.cumsum(
        [0.0]
        + [float(np.hypot(lams[k + 1] - lams[k], values[k + 1] - values[k])) for k in range(i - 1, i + 1)]
    )
    a = np.polyfit(seg, lams[i - 1 : i + 2], 2)
    s_star = -a[1] / (2 * a[0]) if a[0] < 0 else seg[1]
    lam_star = float(np.polyval(a, s_star))
    v = np.polyfit(seg, values[i - 1 : i + 2], 2)
    return lam_star, float(np.polyval(v, s_star))


class ZSpaceProblem:
    """Streams, grid, chi(Z) shape and the flamelet operator for one mechanism and pressure."""

    def __init__(
        self,
        gas: ct.Solution,
        fuel: Stream,
        oxidizer: Stream,
        pressure: float,
        Z: Array | int = 101,
        profile: Callable[[Array, float], Array] = erfc_profile,
    ):
        self.gas, self.P = gas, pressure
        self.fuel, self.oxidizer = fuel, oxidizer
        self.streams = stream_states(gas, fuel, oxidizer, pressure)
        self.Z_st = self.streams.Z_st
        self.Z = z_grid(Z, self.Z_st) if isinstance(Z, int) else np.asarray(Z, dtype=float)
        st = self.streams
        self.h = (1 - self.Z) * st.h_oxidizer + self.Z * st.h_fuel
        self.source = CanteraSource(gas, self.h[1:-1], pressure)
        self.op = FlameletOperator(self.Z, profile(self.Z, self.Z_st), self.source, st.Y_oxidizer, st.Y_fuel)

    def mixed(self, z: float) -> Array:
        """Mass fractions of the unreacted mixture at mixture fraction z."""
        return np.asarray((1 - z) * self.streams.Y_oxidizer + z * self.streams.Y_fuel)

    def equilibrium(self) -> Array:
        """Equilibrium mass fractions at constant h and P at the interior nodes."""
        Y = np.empty((self.op.n, self.gas.n_species))
        for j, z in enumerate(self.Z[1:-1]):
            self.gas.HPY = self.h[j + 1], self.P, self.mixed(z)
            self.gas.equilibrate("HP")
            Y[j] = self.gas.Y
        return Y

    def mixing_temperature(self) -> Array:
        """Temperature of the unreacted mixture on the whole grid."""
        T = np.empty(len(self.Z))
        for j, z in enumerate(self.Z):
            self.gas.HPY = self.h[j], self.P, self.mixed(z)
            T[j] = self.gas.T
        return T

    def temperature(self, Y: Array) -> Array:
        """Temperature on the whole grid, boundaries included."""
        return np.concatenate([[self.oxidizer.T], self.source.temperature(Y), [self.fuel.T]])


class Checkpoint(Protocol):
    """Where s_curve keeps each continuation as it goes ("upper": burning and unstable branches,
    "lower": the extinguished branch), so that an interrupted S-curve resumes."""

    def load(self, phase: str) -> ContinuationState | ContinuationResult | None:
        """The phase's state after its last accepted step, its result if it finished, or None."""
        ...

    def step(self, phase: str, state: ContinuationState) -> None:
        """Keep the state after an accepted step."""
        ...

    def finish(self, phase: str, result: ContinuationResult) -> None:
        """Keep the phase's result."""
        ...


def _continue(
    cont: ArclengthContinuation,
    checkpoint: Checkpoint | None,
    phase: str,
    start: Callable[[], tuple[Array, float]],
    **kw: Any,
) -> ContinuationResult:
    saved = checkpoint.load(phase) if checkpoint else None
    if isinstance(saved, ContinuationResult):
        return saved
    on_step = (lambda st: checkpoint.step(phase, st)) if checkpoint else None
    if saved is None:
        Y0, lam0 = start()
        result = cont.run(Y0, lam0, on_step=on_step, **kw)
    else:
        result = cont.run(saved.points[0].Y, saved.points[0].lam, state=saved, on_step=on_step, **kw)
    if checkpoint:
        checkpoint.finish(phase, result)
    return result


@dataclass
class SCurve:
    """The flamelets of an S-curve, their temperatures on the whole grid, why the continuation of the
    burning and unstable branches stopped and the number of rejected steps.

    The points run along the burning branch (BURNING) to extinction, down the unstable branch
    (UNSTABLE), then along the extinguished branch (EXTINGUISHED) from low to high chi_st.
    """

    problem: ZSpaceProblem = field(repr=False)
    points: list[Point]
    T: list[Array]
    reason: str
    steps_rejected: int

    def branch(self, b: int) -> list[Point]:
        """The points of one branch, in order."""
        return [p for p in self.points if p.branch == b]


def s_curve(
    problem: ZSpaceProblem,
    *,
    chi_start: float = 1e-2,
    chi_max: float = 1e6,
    past_extinction: float = 3.0,
    settings: ContinuationSettings | None = None,
    checkpoint: Checkpoint | None = None,
) -> SCurve:
    """The whole S-curve: burning, unstable and extinguished branches over [chi_start, past extinction].

    The burning branch starts from equilibrium at chi_start and is continued through extinction and
    down the unstable branch. If the continuation passes an ignition turning point and carries on to
    past extinction, the points after it are the extinguished branch. Otherwise the extinguished
    branch is computed from the mixing solution at chi_start, and any turning points the unstable
    branch makes on its way back below chi_start stay part of the unstable branch. Either way the
    extinguished branch is continued up to past_extinction times the extinction chi_st.

    With a checkpoint, each continuation is kept as it goes and resumed from where it stopped, and the
    S-curve is the same as without one.
    """
    lam0 = float(np.log(chi_start))
    lam_max = float(np.log(chi_max))
    source = problem.source
    cont = ArclengthContinuation(problem.op, settings, source.temperature)
    lam_ext = [lam0]

    def past(p: Point) -> bool:
        if p.branch <= UNSTABLE:
            lam_ext[0] = max(lam_ext[0], p.lam)
            return False
        return bool(p.lam > lam_ext[0] + np.log(past_extinction))

    def burning() -> tuple[Array, float]:
        return solve_fixed(problem.op, problem.equilibrium(), lam0, settings)[0], lam0

    result = _continue(cont, checkpoint, "upper", burning, lam_min=lam0, lam_max=lam_max, stop=past)
    points, rejected = list(result.points), result.steps_rejected
    if result.reason != "stop condition":
        points = [Point(p.lam, p.Y, min(p.branch, UNSTABLE), p.newton_iterations) for p in points]
        lam_ext[0] = max([lam0] + [p.lam for p in result.points if p.branch <= UNSTABLE])

        def extinguished() -> tuple[Array, float]:
            mixed = np.array([problem.mixed(z) for z in problem.Z[1:-1]])
            Y_low, _ = solve_fixed(problem.op, mixed, lam0, settings)
            T_mix = problem.mixing_temperature()[1:-1]
            rise = float(np.max(source.temperature(Y_low) - T_mix))
            unstable = [p for p in points if p.branch == UNSTABLE]
            if unstable and rise >= float(np.max(source.temperature(unstable[-1].Y) - T_mix)):
                raise ConvergenceError(f"no extinguished flamelet at chi_st = {chi_start:g} 1/s")
            return Y_low, lam0

        lam_end = min(lam_ext[0] + float(np.log(past_extinction)), lam_max)
        lower = _continue(cont, checkpoint, "lower", extinguished, lam_min=lam0 - 1.0, lam_max=lam_end)
        points += [Point(p.lam, p.Y, EXTINGUISHED + p.branch, p.newton_iterations) for p in lower.points]
        rejected += lower.steps_rejected
    T = [problem.temperature(p.Y) for p in points]
    return SCurve(problem, points, T, result.reason, rejected)


@dataclass(frozen=True)
class ZSpaceSource:
    """The "zspace" source: the steady flamelets of the whole S-curve, solved in mixture-fraction space.

    nodes: of the Z grid (z_grid); chi_start, past_extinction: s_curve's range; max_angle, max_dT:
    the continuation's (ContinuationSettings). Its states are the S-curve's flamelets on the whole Z
    grid, labeled by chi_st and branch, with negative mass fractions (Newton's round-off, about
    -1e-40) set to zero.
    """

    name: ClassVar[str] = "zspace"
    stores: ClassVar[bool] = True
    fuel: Stream
    oxidizer: Stream
    pressure: float
    nodes: int = 201
    chi_start: float = 0.01
    past_extinction: float = 3.0
    max_angle: float = 0.1
    max_dT: float = 50.0

    @classmethod
    def parse(cls, section: Reader, fuel: Stream, oxidizer: Stream) -> ZSpaceSource:
        """The source from the [source] section of the input."""
        source = cls(
            fuel,
            oxidizer,
            section.number("pressure"),
            count(section, "nodes", 201, 11),
            section.number("chi_start", 0.01),
            section.number("past_extinction", 3.0),
            section.number("max_angle", 0.1),
            section.number("max_dT", 50.0),
        )
        if source.past_extinction <= 1.0:
            raise ConfigError("source.past_extinction must exceed 1")
        return source

    def describe(self) -> str:
        """What the source solves, for the command's output."""
        return f"the S-curve on {self.nodes} nodes in Z"

    def problem(self, gas: ct.Solution) -> ZSpaceProblem:
        """The flamelet problem of these streams, pressure and nodes."""
        return ZSpaceProblem(gas, self.fuel, self.oxidizer, self.pressure, self.nodes)

    def continuation(self) -> ContinuationSettings:
        """The continuation's settings."""
        return ContinuationSettings(max_angle=self.max_angle, max_dT=self.max_dT)

    def settings(self, problem: ZSpaceProblem, mechanism_sha256: str) -> dict[str, Any]:
        """Everything that determines the S-curve: the flamelet store's key."""
        return {
            "source": "zspace",
            "mechanism_sha256": mechanism_sha256,
            "cantera": ct.__version__,
            "fuel": {"X": dict(self.fuel.X), "T": self.fuel.T},
            "oxidizer": {"X": dict(self.oxidizer.X), "T": self.oxidizer.T},
            "pressure": self.pressure,
            "Z_sha256": hashlib.sha256(problem.Z.tobytes()).hexdigest(),
            "chi_start": self.chi_start,
            "past_extinction": self.past_extinction,
            "continuation": asdict(self.continuation()),
        }

    def curve(self, gas: ct.Solution, mechanism_sha256: str = "", store: Path | None = None) -> SCurve:
        """The S-curve, from and to the flamelet store at that path if one is given."""
        from chemtab.store import FlameletStore

        problem = self.problem(gas)
        checkpoint = None
        if store is not None:
            checkpoint = FlameletStore(store).curve(self.settings(problem, mechanism_sha256))
        return s_curve(
            problem,
            chi_start=self.chi_start,
            past_extinction=self.past_extinction,
            settings=self.continuation(),
            checkpoint=checkpoint,
        )

    def solve(
        self, gas: ct.Solution, mechanism: str, mechanism_sha256: str, store: Path | None = None
    ) -> StateSet:
        """The S-curve's flamelets, labeled by chi_st and branch."""
        curve = self.curve(gas, mechanism_sha256, store)
        problem = curve.problem
        Y = np.array([np.maximum(problem.op.full(p.Y), 0.0) for p in curve.points])
        return StateSet(
            mechanism,
            self.pressure,
            "Z",
            problem.Z.copy(),
            np.array(curve.T),
            Y,
            {
                "chi_st": np.array([p.chi_st for p in curve.points]),
                "branch": np.array([p.branch for p in curve.points], dtype=np.int64),
            },
            Streams(self.fuel, self.oxidizer, problem.streams),
            self.settings(problem, mechanism_sha256),
        )

    def off_table(self, gas: ct.Solution, states: StateSet) -> StateSet:
        """The burning flamelet halfway in ln(chi_st) across the widest step in peak temperature between
        neighbors on the burning branch."""
        problem = self.problem(gas)
        burning = np.flatnonzero(states.labels["branch"] == BURNING)
        peak = states.T[burning].max(axis=1)
        k = int(np.argmax(np.abs(np.diff(peak))))
        a, b = burning[k], burning[k + 1]
        lam = 0.5 * float(np.log(states.labels["chi_st"][a]) + np.log(states.labels["chi_st"][b]))
        Y, _ = solve_fixed(problem.op, states.Y[a, 1:-1], lam, self.continuation())
        return StateSet(
            states.mechanism,
            self.pressure,
            "Z",
            problem.Z.copy(),
            problem.temperature(Y)[None],
            np.maximum(problem.op.full(Y), 0.0)[None],
            {"chi_st": np.array([np.exp(lam)]), "branch": np.array([BURNING], dtype=np.int64)},
            states.streams,
            states.settings,
        )
