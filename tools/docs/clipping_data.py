"""Data of the figure of the source terms at max(Y, 0) (#53): the lower branch of the S-curve with air
at 1000 K on 101 nodes, continued from the frozen mixture at chi_st = 1e5 1/s downward, by the chemtab
importable here, for the ch4-air preset's streams (FFCM-2) and the h2-air preset's (h2o2.yaml).

    uv run --extra dev python tools/docs/clipping_data.py ch4 after
    PYTHONPATH=<checkout of 4a5976d^>/src python tools/docs/clipping_data.py ch4 before

Writes tools/docs/data/clipping_<case>_<label>.json: every point's chi_st, branch, peak temperature
and least mass fraction, and the turning points. tools/docs/clipping_figures.py draws the figure from
them.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import cantera as ct
import numpy as np

from chemtab.mechanism import Stream, mechanism_path
from chemtab.solvers.counterflow_zspace import ArclengthContinuation, CounterflowZspaceProblem, solve_fixed

OUT = Path(__file__).resolve().parent / "data"
NODES = 101
T_OX = 1000.0
CASES = {
    "ch4": ("ffcm2.yaml", Stream({"CH4": 1.0}, 300.0)),
    "h2": ("h2o2.yaml", Stream({"H2": 0.5, "N2": 0.5}, 300.0)),
}


def main(case: str, label: str) -> None:
    mechanism, fuel = CASES[case]
    gas = ct.Solution(mechanism_path(mechanism))
    problem = CounterflowZspaceProblem(gas, fuel, Stream({"O2": 0.21, "N2": 0.79}, T_OX), 101325.0, NODES)
    mixed = np.array([problem.mixed(z) for z in problem.Z[1:-1]])
    lam = np.log(1e5)
    Y0, _ = solve_fixed(problem.op, mixed, lam)
    cont = ArclengthContinuation(problem.op, temperature=problem.source.temperature)
    t = time.time()
    result = cont.run(Y0, lam, lam_min=np.log(1e-3), lam_max=np.log(1e6), direction=-1.0)
    points = result.points
    data = {
        "case": f"{case}-air preset's fuel, air at {T_OX:g} K, 1 atm, {mechanism}, {NODES} nodes",
        "reason": str(result.reason),
        "chi_st": [float(np.exp(p.lam)) for p in points],
        "branch": [int(p.branch) for p in points],
        "T_max": [float(problem.temperature(p.Y).max()) for p in points],
        "Y_min": [float(np.min(p.Y)) for p in points],
        "turning_points": [float(np.exp(lam)) for lam, _ in result.turning_points],
    }
    path = OUT / f"clipping_{case}_{label}.json"
    path.write_text(json.dumps(data, indent=1) + "\n")
    print(
        f"{label}: {len(points)} points, {result.reason}, turning {data['turning_points']}, "
        f"{time.time() - t:.0f} s; wrote {path}"
    )


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
