"""Data of the unstable-fold figure: the ch4-air S-curve at 0.5 atm, and its unstable branch around
the fold on finer grids (about 40 minutes on one thread).

    uv run python tools/docs/unstable_fold_data.py

Writes tools/docs/data/unstable_fold_ch4.json; theory_figures.py draws unstable-fold from it.
"""

from __future__ import annotations

import json
from pathlib import Path

import cantera as ct
import numpy as np

from chemtab.mechanism import Stream, mechanism_path
from chemtab.solvers.counterflow_zspace import (
    UNSTABLE,
    ArclengthContinuation,
    CounterflowZspaceProblem,
    s_curve,
    solve_fixed,
    z_grid,
)

OUT = Path(__file__).resolve().parent / "data" / "unstable_fold_ch4.json"
P = 50662.5
FUEL = Stream({"CH4": 1.0}, 300.0)
AIR = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
SEED_CHI = 0.47
CHI_RANGE = (0.1, 0.2)
REFINED = (0.015, 0.07)


def refined(Z: np.ndarray, k: int) -> np.ndarray:
    """Z with every interval starting in REFINED split into k, where the low-chi unstable flamelet's
    reaction zone lies."""
    nodes = [Z[0]]
    for a, b in zip(Z[:-1], Z[1:], strict=True):
        parts = k if REFINED[0] <= a < REFINED[1] else 1
        nodes += list(a + (b - a) * np.arange(1, parts + 1) / parts)
    return np.array(nodes)


def main() -> None:
    gas = ct.Solution(mechanism_path("ffcm2.yaml"))
    base = CounterflowZspaceProblem(gas, FUEL, AIR, P, 201)
    curve = s_curve(base)
    data: dict[str, object] = {
        "pressure": P,
        "curve": {
            "chi_st": [p.chi_st for p in curve.points],
            "T_max": [float(T.max()) for T in curve.T],
            "branch": [p.branch for p in curve.points],
        },
        "grids": [],
    }
    unstable = [p for p in curve.points if p.branch == UNSTABLE]
    seed = min(unstable, key=lambda p: abs(p.lam - np.log(SEED_CHI)))
    Y_seed = base.op.full(seed.Y)
    grids = [
        ("z_grid(201)", base.Z),
        ("z_grid(401)", z_grid(401, base.Z_st)),
        ("z_grid(201), x4", refined(base.Z, 4)),
        ("z_grid(201), x8", refined(base.Z, 8)),
    ]
    for label, Z in grids:
        problem = CounterflowZspaceProblem(gas, FUEL, AIR, P, Z)
        Y0 = np.array([np.interp(Z, base.Z, Y_seed[:, k]) for k in range(gas.n_species)]).T[1:-1]
        Y0, _ = solve_fixed(problem.op, Y0, seed.lam)
        cont = ArclengthContinuation(problem.op, temperature=problem.source.temperature)
        result = cont.run(Y0, seed.lam, lam_min=np.log(CHI_RANGE[0]), lam_max=np.log(1.0), direction=-1.0)
        inside = np.diff(Z)[(Z[:-1] >= 0.025) & (Z[:-1] < 0.04)]
        data["grids"].append(  # type: ignore[attr-defined]
            {
                "label": label,
                "nodes": len(Z),
                "dZ": float(inside.max()),
                "turns": [float(np.exp(lam)) for lam, _ in result.turning_points],
                "chi_st": [p.chi_st for p in result.points],
                "T_max": [float(problem.temperature(p.Y).max()) for p in result.points],
            }
        )
        print(label, len(Z), data["grids"][-1]["turns"], flush=True)  # type: ignore[index]
    OUT.write_text(json.dumps(data, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
