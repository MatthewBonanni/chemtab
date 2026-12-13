"""The counterflow Z-space solver: steady flamelets in mixture-fraction space, traced over chi_st by
pseudo-arclength continuation.

The flamelet equations with unity Lewis number,

    chi(Z)/2 d2Y_k/dZ2 + omega_k / rho = 0,    Y(0) = Y_oxidizer,  Y(1) = Y_fuel,

with the specific enthalpy linear in Z and chi(Z) = chi_st f(Z) / f(Z_st), f the counterflow
(erfc) profile. The unknowns are the mass fractions at the interior nodes, ordered node-major,
so the Jacobian is block tridiagonal. The parameter is lambda = ln(chi_st).

Modules: equations (the flamelet operator and its source terms), linear (its block-tridiagonal
Jacobian and block LU), continuation (Newton and pseudo-arclength continuation), and tracing (the
problem of one mechanism, streams and pressure, and its whole S-curve).
"""

from chemtab.solvers.counterflow_zspace.continuation import (
    BRANCH_NAMES,
    BURNING,
    EXTINGUISHED,
    UNSTABLE,
    ArclengthContinuation,
    ContinuationResult,
    ContinuationSettings,
    ContinuationState,
    Point,
    fold,
    fold_from_points,
    solve_fixed,
)
from chemtab.solvers.counterflow_zspace.equations import (
    CanteraSource,
    ConvergenceError,
    FlameletOperator,
    SourceTerms,
    erfc_profile,
    z_grid,
)
from chemtab.solvers.counterflow_zspace.tracing import Checkpoint, CounterflowZspaceProblem, SCurve, s_curve

__all__ = [
    "BRANCH_NAMES",
    "BURNING",
    "EXTINGUISHED",
    "UNSTABLE",
    "ArclengthContinuation",
    "CanteraSource",
    "Checkpoint",
    "ContinuationResult",
    "ContinuationSettings",
    "ContinuationState",
    "ConvergenceError",
    "CounterflowZspaceProblem",
    "FlameletOperator",
    "Point",
    "SCurve",
    "SourceTerms",
    "erfc_profile",
    "fold",
    "fold_from_points",
    "s_curve",
    "solve_fixed",
    "z_grid",
]
