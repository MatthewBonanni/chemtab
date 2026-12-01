"""Steady solutions at fixed chi_st (damped Newton) and pseudo-arclength continuation in
lambda = ln(chi_st), with the S-curve's branch labels and its turning point."""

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
from chemtab.solvers.counterflow_zspace.equations import T_GUESS, ConvergenceError, FlameletOperator

Array = NDArray[np.float64]

BURNING, UNSTABLE, EXTINGUISHED = 0, 1, 2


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
