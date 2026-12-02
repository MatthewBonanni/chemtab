import cantera as ct
import numpy as np
import pytest
import scipy.sparse as sp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.sparse.linalg import splu

from chemtab.mechanism import Stream, mechanism_path
from chemtab.solvers.counterflow_zspace import (
    BURNING,
    EXTINGUISHED,
    UNSTABLE,
    ArclengthContinuation,
    CounterflowZspaceProblem,
    FlameletOperator,
    SCurve,
    fold_from_points,
    s_curve,
    solve_fixed,
)
from chemtab.solvers.counterflow_zspace.linear import Array, BlockTridiagonal

AIR = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
H2_N2 = Stream({"H2": 0.5, "N2": 0.5}, 300.0)


@pytest.fixture(scope="module")
def h2_curve():
    return s_curve(CounterflowZspaceProblem(ct.Solution("h2o2.yaml"), H2_N2, AIR, 101325.0, 101))


def test_jacobian_matches_finite_differences():
    """dF/dY (Cantera's ddCi, ddT and the chain rule through T(h, Y) and rho) and dF/dlambda. The
    source and its derivatives see a negative mass fraction as 0."""
    problem = CounterflowZspaceProblem(ct.Solution("h2o2.yaml"), H2_N2, AIR, 101325.0, 9)
    rng = np.random.default_rng(0)
    Y = np.abs(problem.equilibrium() + 1e-3 * rng.random((problem.op.n, problem.gas.n_species)))
    negative = Y.copy()
    negative[::2, [problem.gas.species_index(k) for k in ("H", "O", "OH")]] *= -1.0
    S, dS = problem.source(negative, True)
    S_clipped, dS_clipped = problem.source(np.maximum(negative, 0.0), True)
    assert np.array_equal(S, S_clipped) and np.array_equal(dS, dS_clipped)
    lam = np.log(100.0)
    _, Fl, J_blocks = problem.op.linearize(Y, lam)
    J = J_blocks.toarray()
    x = Y.ravel()
    J_fd = np.empty_like(J)
    for i in range(len(x)):
        d = 1e-6 * max(abs(x[i]), 1e-4)
        xp, xm = x.copy(), x.copy()
        xp[i] += d
        xm[i] -= d
        J_fd[:, i] = (
            problem.op.residual(xp.reshape(Y.shape), lam) - problem.op.residual(xm.reshape(Y.shape), lam)
        ).ravel() / (2 * d)
    row_scale = np.abs(J_fd).max(axis=1, keepdims=True)
    assert np.max(np.abs(J - J_fd) / row_scale) < 1e-5
    Fl_fd = (problem.op.residual(Y, lam + 1e-6) - problem.op.residual(Y, lam - 1e-6)) / 2e-6
    assert np.max(np.abs(Fl - Fl_fd)) < 1e-6 * np.max(np.abs(Fl_fd))


def test_preheated_ignition_turning_point():
    """Air at 1000 K: from the frozen mixture at high strain down, the lower branch turns at the
    ignition point near 251 1/s. A negative radical stalls the chain branching, and the branch then
    slides past it on spurious frozen states."""
    problem = CounterflowZspaceProblem(
        ct.Solution("h2o2.yaml"), H2_N2, Stream({"O2": 0.21, "N2": 0.79}, 1000.0), 101325.0, 101
    )
    mixed = np.array([problem.mixed(z) for z in problem.Z[1:-1]])
    lam = np.log(1e5)
    Y0, _ = solve_fixed(problem.op, mixed, lam)
    cont = ArclengthContinuation(problem.op, temperature=problem.source.temperature)
    result = cont.run(Y0, lam, lam_min=np.log(1e-3), lam_max=np.log(1e6), direction=-1.0)
    assert result.turning_points
    assert np.exp(result.turning_points[0][0]) == pytest.approx(251.0, rel=0.1)


def preheated(T: float) -> CounterflowZspaceProblem:
    return CounterflowZspaceProblem(
        ct.Solution("h2o2.yaml"), H2_N2, Stream({"O2": 0.21, "N2": 0.79}, T), 101325.0, 101
    )


@pytest.mark.parametrize(("T", "chi_ign"), [(1000.0, 251.0), (1100.0, 3750.0)])
def test_autoignition_ends_the_extinguished_branch(T: float, chi_ign: float) -> None:
    """With air at 1000 K the unstable branch turns at the ignition point; at 1100 K it is so close to
    the frozen mixture that both continuations stall there and meet. Either way the extinguished
    branch runs from that point to past extinction, and below it only the burning branch exists."""
    curve = s_curve(preheated(T))
    burning, unstable, lower = (
        [p.chi_st for p in curve.branch(b)] for b in (BURNING, UNSTABLE, EXTINGUISHED)
    )
    assert min(burning) == pytest.approx(1e-2)
    assert min(lower) == pytest.approx(chi_ign, rel=0.1) and min(unstable) == pytest.approx(
        min(lower), rel=0.01
    )
    assert max(lower) > 2.9 * max(burning)


def test_past_the_cusp_the_s_curve_is_monotonic() -> None:
    """With air at 2000 K extinction and ignition have merged: the burning branch cools to the frozen
    mixture without turning, and it is the whole S-curve."""
    curve = s_curve(preheated(2000.0))
    assert curve.reason == "monotonic"
    assert {p.branch for p in curve.points} == {BURNING}
    T_mix = curve.problem.mixing_temperature()
    assert np.max(curve.T[-1] - T_mix) < 1.0 < np.max(curve.T[-2] - T_mix)


def test_a_fold_of_the_unstable_branch_is_not_the_ignition_point() -> None:
    """Methane at 0.5 atm on 21 nodes: the unstable branch turns up near 0.34 1/s and down again
    near 0.63 1/s, with the frozen mixture below both turns, and then passes below chi_start. The
    ignition point lies below the range, and the extinguished branch spans it."""
    problem = CounterflowZspaceProblem(
        ct.Solution(mechanism_path("ffcm2.yaml")), Stream({"CH4": 1.0}, 300.0), AIR, 50662.5, 21
    )
    curve = s_curve(problem)
    unstable, lower = ([p.chi_st for p in curve.branch(b)] for b in (UNSTABLE, EXTINGUISHED))
    assert min(unstable) < 1e-2 and min(lower) == pytest.approx(1e-2)
    assert max(lower) > 2.9 * max(unstable)
    assert np.max(curve.T[-1] - problem.mixing_temperature()) < 1.0


class Bratu:
    """omega/rho = A exp(Y): the Frank-Kamenetskii limit of one-step chemistry."""

    n_species = 1

    def __init__(self, A: float):
        self.A = A

    def __call__(self, Y, jacobian):
        S = self.A * np.exp(Y)
        return S, S[:, :, None] if jacobian else None


def test_one_step_turning_point_in_closed_form():
    """chi/2 Y'' + A e^Y = 0, Y(0) = Y(1) = 0 folds at chi = 2 A / delta_c, (theta/4) tanh(theta/4) = 1."""
    A = 1.0
    q = brentq(lambda q: q * np.tanh(q) - 1.0, 0.5, 2.0)
    delta_c = (4 * q) ** 2 / (2 * np.cosh(q) ** 2)
    Z = np.linspace(0.0, 1.0, 201)
    op = FlameletOperator(Z, np.ones_like(Z), Bratu(A), np.zeros(1), np.zeros(1))
    lam0 = np.log(100.0)
    Y0, _ = solve_fixed(op, np.zeros((op.n, 1)), lam0)
    result = ArclengthContinuation(op).run(Y0, lam0, lam_min=-5.0, lam_max=lam0 + 0.1, direction=-1.0)
    assert [b for b in {p.branch for p in result.points}] == [0, 1]
    lams = [p.lam for p in result.points]
    lam_fold, _ = fold_from_points(
        [type(p)(-p.lam, p.Y, p.branch) for p in result.points], [float(p.Y.max()) for p in result.points]
    )
    assert abs(min(lams) + lam_fold) < 1e-4
    assert np.exp(-lam_fold) == pytest.approx(2 * A / delta_c, rel=1e-4)


def test_stored_solutions_hold_on_a_refined_grid(h2_curve):
    """Every stored flamelet solves the discrete equations, and re-converged on a grid with each cell
    halved (with the arclength constraint along the curve, so points at the fold stay solvable) its
    temperature moves by under 1.5 K. Fails on an unconverged point being stored, or a wrong second
    difference on the nonuniform grid. The burning and unstable branches, which carry the flame.
    """
    problem = h2_curve.problem
    Z = problem.Z
    Zf = np.sort(np.concatenate([Z, 0.5 * (Z[1:] + Z[:-1])]))
    fine = CounterflowZspaceProblem(problem.gas, H2_N2, AIR, 101325.0, Zf)
    cont = ArclengthContinuation(fine.op)
    pts = [p for p in h2_curve.points if p.branch <= UNSTABLE]
    worst = 0.0
    for i, p in enumerate(pts):
        S = problem.source(p.Y, False)[0]
        assert np.max(np.abs(problem.op.residual(p.Y, p.lam))) < 1e-6 * np.max(np.abs(S))
        a, b = pts[max(i - 1, 0)], pts[min(i + 1, len(pts) - 1)]
        Yi = CubicSpline(Z, problem.op.full(p.Y), axis=0)(Zf)[1:-1]
        tY = CubicSpline(Z, problem.op.full(b.Y) - problem.op.full(a.Y), axis=0)(Zf)[1:-1]
        Y, _, _ = cont.corrector(Yi, p.lam, tY, b.lam - a.lam, 0.0)
        worst = max(worst, float(np.max(np.abs(fine.temperature(Y) - fine.temperature(Yi)))))
    assert worst < 1.5


def test_h2_s_curve_against_cantera_counterflow(h2_curve):
    """Documented sample: stable branch, extinction, unstable branch; extinction near the counterflow's.

    The counterflow's chi(Z) is not the erfc profile, so the band is the profile's effect, not an identity
    (docs/validation.md).
    """
    branches = [p.branch for p in h2_curve.points]
    assert branches[0] == 0 and max(branches) >= 1
    assert branches == sorted(branches)
    lam, T_ext = fold_from_points(h2_curve.points, [float(T.max()) for T in h2_curve.T])
    assert np.exp(lam) == pytest.approx(2777.0, rel=0.05)
    assert T_ext == pytest.approx(1246.0, abs=20.0)
    unstable_T = [float(T.max()) for p, T in zip(h2_curve.points, h2_curve.T, strict=True) if p.branch == 1]
    assert min(unstable_T) < 1000.0


def test_h2_s_curve_has_all_three_branches(h2_curve):
    """Burning, unstable and extinguished branches, in that order; the extinguished branch spans the
    burning branch's chi_st range and continues past extinction, and stays at the mixing temperature."""
    branches = [p.branch for p in h2_curve.points]
    assert branches == sorted(branches) and set(branches) == {BURNING, UNSTABLE, EXTINGUISHED}
    burning = [p.chi_st for p in h2_curve.branch(BURNING)]
    lower = [p.chi_st for p in h2_curve.branch(EXTINGUISHED)]
    lam_ext, _ = fold_from_points(h2_curve.points, [float(T.max()) for T in h2_curve.T])
    assert min(lower) <= min(burning) * (1 + 1e-12)
    assert max(lower) >= 3.0 * np.exp(lam_ext)
    assert np.all(np.diff(lower) > 0)
    T_mix = h2_curve.problem.mixing_temperature()
    rise = [
        float(np.max(T - T_mix)) for p, T in zip(h2_curve.points, h2_curve.T, strict=True) if p.branch == 2
    ]
    assert max(rise) < 1.0


def test_steps_resolve_the_extinction_point(h2_curve):
    """The steps shorten where the S-curve turns: many flamelets within 1% of the extinction chi_st,
    and the closest within 0.01% of the turning point, with no fit needed to find it."""
    T_max = [float(T.max()) for T in h2_curve.T]
    lam_q, _ = fold_from_points(h2_curve.points, T_max)
    lam = np.array([p.lam for p in h2_curve.points if p.branch <= UNSTABLE])
    assert np.count_nonzero(lam > lam_q - np.log(1.01)) >= 8
    assert lam_q - lam.max() < 1e-4


def _bordered_csc(J: BlockTridiagonal, b: Array, c: Array, d: float) -> sp.csc_matrix:
    A = J.tocsc()
    return sp.csc_matrix(
        sp.bmat(
            [[A, sp.csc_matrix(b.reshape(-1, 1))], [sp.csr_matrix(c.reshape(1, -1)), sp.csr_matrix([[d]])]]
        )
    )


def test_block_lu_matches_splu_where_the_jacobian_is_singular() -> None:
    """The block LU of a flamelet Jacobian, plain and bordered, matches splu to round-off; bordered, also
    where the Jacobian is singular, as at a turning point: the border is eliminated with the last
    block, so only the bordered matrix need be regular. Fails on a wrong elimination of the
    border or the off-diagonal blocks."""
    problem = CounterflowZspaceProblem(ct.Solution("h2o2.yaml"), H2_N2, AIR, 101325.0, 9)
    rng = np.random.default_rng(0)
    Y = np.abs(problem.equilibrium() + 1e-3 * rng.random((problem.op.n, problem.gas.n_species)))
    _, Fl, J = problem.op.linearize(Y, np.log(100.0))
    N = J.shape[0]
    r = rng.standard_normal(N + 1)
    x = J.factor().solve(r[:N])
    assert np.allclose(x, splu(J.tocsc()).solve(r[:N]), rtol=1e-11, atol=1e-13 * np.max(np.abs(x)))
    eig = np.linalg.eigvals(J.toarray())
    gap = np.sort(np.abs(eig[:, None] - eig[None, :]), axis=1)[:, 1]
    simple = eig[(eig.imag == 0.0) & (gap > 1e-6 * np.abs(eig))].real
    singular = J.shifted(-simple[np.argmin(np.abs(simple))])
    assert np.linalg.cond(singular.toarray()) > 1e12
    c = rng.standard_normal(N)
    for A in (J, singular):
        x = A.factor((Fl, c, 0.5)).solve(r)
        ref = splu(_bordered_csc(A, Fl, c, 0.5)).solve(r)
        assert np.max(np.abs(x - ref)) < 1e-9 * np.max(np.abs(ref))


class _SpluFactor:
    def __init__(self, J: BlockTridiagonal, border: tuple[Array, Array, float] | None = None):
        self.lu = splu(J.tocsc() if border is None else _bordered_csc(J, *border))

    def solve(self, rhs: Array) -> Array:
        return np.asarray(self.lu.solve(rhs))


def test_s_curve_is_that_of_splu(monkeypatch: pytest.MonkeyPatch) -> None:
    """The S-curve with the block LU is the one with a general sparse LU (splu): the same steps,
    Newton iterations and branches, and the same flamelets to well within the Newton tolerance.
    Fails on a block solve that loses accuracy anywhere along the curve, near the turning points
    above all, where the Jacobian is singular."""

    def curve() -> SCurve:
        return s_curve(CounterflowZspaceProblem(ct.Solution("h2o2.yaml"), H2_N2, AIR, 101325.0, 41))

    block = curve()
    monkeypatch.setattr(BlockTridiagonal, "factor", lambda J, border=None: _SpluFactor(J, border))
    ref = curve()
    assert [(p.branch, p.newton_iterations) for p in block.points] == [
        (p.branch, p.newton_iterations) for p in ref.points
    ]
    assert block.reason == ref.reason and block.steps_rejected == ref.steps_rejected
    for p, q in zip(block.points, ref.points, strict=True):
        assert abs(p.lam - q.lam) < 1e-9
        assert np.all(np.abs(p.Y - q.Y) <= 1e-2 * (1e-10 + 1e-7 * np.abs(q.Y)))
