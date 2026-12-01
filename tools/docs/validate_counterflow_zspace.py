"""Data of the validation page: Z-space S-curves against Cantera's counterflow flames.

    uv run python tools/docs/validate_counterflow_zspace.py counterflow_cantera h2 ch4
    uv run python tools/docs/validate_counterflow_zspace.py counterflow_zspace h2 ch4
    uv run python tools/docs/validate_counterflow_zspace.py shape h2 ch4

The steps: Cantera's counterflow references; the counterflow Z-space solver's S-curves and grid
convergence; and the solver with the counterflow's chi(Z). Each writes
tools/docs/data/<step>_<case>.json; tools/docs/counterflow_zspace_figures.py draws the figures from
those files alone.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import cantera as ct
import numpy as np

from chemtab.mechanism import Stream, mechanism_path
from chemtab.solvers.counterflow_zspace import (
    EXTINGUISHED,
    UNSTABLE,
    ContinuationSettings,
    CounterflowZspaceProblem,
    fold_from_points,
    s_curve,
    solve_fixed,
)

OUT = Path(__file__).resolve().parent / "data"
P = 101325.0
AIR = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
CASES: dict[str, dict[str, Any]] = {
    "h2": dict(
        mechanism="h2o2.yaml",
        fuel=Stream({"H2": 0.5, "N2": 0.5}, 300.0),
        C=["H2O"],
        label="H2/N2 (1:1) / air, h2o2.yaml",
        counterflow=dict(width=0.1, mdot=0.01),
    ),
    "ch4": dict(
        mechanism="ffcm2.yaml",
        fuel=Stream({"CH4": 1.0}, 300.0),
        C=["CO2", "CO", "H2O", "H2"],
        label="CH4 / air, FFCM-2",
        counterflow=dict(width=0.02, mdot=0.2),
    ),
}
GRID_STUDY = [51, 101, 201, 401]
N_DEFAULT = 201
PROFILE_Z = np.linspace(0.0, 1.0, 201)


def progress(gas: ct.Solution, names: list[str]) -> np.ndarray:
    w = np.zeros(gas.n_species)
    for s in names:
        w[gas.species_index(s)] = 1.0
    return w


def short(x: Any) -> Any:
    if isinstance(x, np.ndarray):
        return [float(f"{v:.6g}") for v in x]
    return float(f"{x:.7g}") if isinstance(x, float) else x


# ------------------------------------------------------------------ Cantera counterflow reference
def counterflow(name: str) -> dict[str, Any]:
    """Unity-Lewis counterflow flames along the S-curve: the stable branch by strain scaling (inlet
    mass fluxes and velocity profiles doubled on the fixed domain) until a step lowers T_max by 100 K
    or extinguishes, then two-point control (Cantera's own continuation) through the turning point
    and down the unstable branch.

    With unity Lewis number the counterflow is an exact Z-space flamelet
    with its own chi(Z) = 2 D |dZ/dx|^2, D = lambda/(rho cp), so the profiles are stored to rerun the
    Z-space solver with that chi(Z).
    """
    case = CASES[name]
    gas = ct.Solution(mechanism_path(case["mechanism"]))
    gas.transport_model = "unity-Lewis-number"
    fuel = case["fuel"]
    problem = CounterflowZspaceProblem(gas, fuel, AIR, P, 11)
    st, Z_st, wC = problem.streams, problem.Z_st, progress(gas, case["C"])
    gas.TPY = fuel.T, P, st.Y_fuel
    rho_f = gas.density
    gas.TPY = AIR.T, P, st.Y_oxidizer
    rho_o = gas.density

    start = case["counterflow"]
    f = ct.CounterflowDiffusionFlame(gas, width=start["width"])
    f.P = P
    f.fuel_inlet.X, f.fuel_inlet.T = fuel.composition(), fuel.T
    f.oxidizer_inlet.X, f.oxidizer_inlet.T = AIR.composition(), AIR.T
    f.fuel_inlet.mdot = start["mdot"]
    f.oxidizer_inlet.mdot = start["mdot"] * np.sqrt(rho_o / rho_f)
    f.set_refine_criteria(ratio=3, slope=0.05, curve=0.1, prune=0.02)

    def record() -> dict[str, Any]:
        Z = np.empty(len(f.grid))
        for j in range(len(f.grid)):
            gas.TPY = f.T[j], P, f.Y[:, j]
            Z[j] = gas.mixture_fraction(st.Y_fuel, st.Y_oxidizer, "mass", "Bilger")
        D = f.thermal_conductivity / (f.density * f.cp_mass)
        chi = 2 * D * np.gradient(Z, f.grid) ** 2
        order = np.argsort(Z)
        Zs = Z[order]
        C = wC @ f.Y
        omega_C = (wC * gas.molecular_weights) @ f.net_production_rates
        chi_st = float(np.interp(Z_st, Zs, chi[order]))
        return dict(
            chi_st=chi_st,
            T_max=float(f.T.max()),
            C_st=float(np.interp(Z_st, Zs, C[order])),
            omega_C_st=float(np.interp(Z_st, Zs, omega_C[order])),
            T=np.interp(PROFILE_Z, Zs, f.T[order]),
            chi_shape=np.interp(PROFILE_Z, Zs, chi[order]) / chi_st,
            n_points=len(f.grid),
            Zx=Zs,
            Yx=f.Y[:, order].copy(),
        )

    def report(p: dict[str, Any]) -> None:
        print(
            f"{name}: T_max {p['T_max']:7.1f} K  chi_st {p['chi_st']:10.4g} 1/s  C_st {p['C_st']:.4f}",
            flush=True,
        )

    t0 = time.perf_counter()
    f.solve(loglevel=0, auto=True)
    points = [record()]
    T_in = max(fuel.T, AIR.T)
    burning = T_in + 0.25 * (points[0]["T_max"] - T_in)
    k = 2.0
    while True:
        saved = f.to_array()
        x = (f.grid - f.grid[0]) / (f.grid[-1] - f.grid[0])
        f.fuel_inlet.mdot *= k
        f.oxidizer_inlet.mdot *= k
        f.set_profile("velocity", x, f.velocity * k)
        f.set_profile("spreadRate", x, f.spread_rate * k)
        f.set_profile("Lambda", x, f.L * k**2)
        try:
            f.solve(loglevel=0)
            ok = f.T.max() > burning
        except ct.CanteraError:
            ok = False
        if ok:
            points.append(record())
            report(points[-1])
            if points[-2]["T_max"] - points[-1]["T_max"] > 100.0:
                break
        else:
            f.from_array(saved)
            break
    f.two_point_control_enabled = True
    sign, dT = 1.0, 10.0
    while len(points) < 600:
        saved = f.to_array()
        Tc = f.T.min() + 0.95 * (f.T.max() - f.T.min())
        f.set_left_control_point(Tc)
        f.set_right_control_point(Tc)
        f.left_control_point_temperature -= sign * dT
        f.right_control_point_temperature -= sign * dT
        try:
            f.solve(loglevel=0)
            p = record()
            ok = p["C_st"] < points[-1]["C_st"] - 1e-7
        except ct.CanteraError:
            ok = False
        if ok:
            points.append(p)
            dT = min(1.3 * dT, 20.0)
            report(p)
        else:
            f.from_array(saved)
            dT /= 2
            if dT < 0.01:
                if sign < 0:
                    break
                sign, dT = -1.0, 5.0
    runtime = time.perf_counter() - t0
    ext = int(np.argmax([p["chi_st"] for p in points]))
    profiles = sorted({0, ext, len(points) - 1} | set(range(0, len(points), max(1, len(points) // 12))))
    checks = [reproduce(name, points[i], i) for i in profiles]
    drop = ("T", "chi_shape", "Zx", "Yx")
    return dict(
        case=name,
        label=case["label"],
        Z_st=Z_st,
        runtime_s=runtime,
        Z=PROFILE_Z,
        extinction=dict(chi_st=points[ext]["chi_st"], T_max=points[ext]["T_max"], index=ext),
        points=[{k: v for k, v in p.items() if k not in drop} for p in points],
        profiles=[
            dict(index=i, chi_st=points[i]["chi_st"], T=points[i]["T"], chi_shape=points[i]["chi_shape"])
            for i in profiles
        ],
        reproduce=checks,
    )


# ------------------------------------------------------------------ Z-space
def zspace_curve(name: str, n_Z: int, profile: Any = None) -> dict[str, Any]:
    case = CASES[name]
    gas = ct.Solution(mechanism_path(case["mechanism"]))
    kwargs = {} if profile is None else dict(profile=profile)
    t0 = time.perf_counter()
    problem = CounterflowZspaceProblem(gas, case["fuel"], AIR, P, n_Z, **kwargs)
    sc = s_curve(problem)
    runtime = time.perf_counter() - t0
    wC = progress(gas, case["C"])
    rows = []
    for p, T in zip(sc.points, sc.T, strict=True):
        Yf = problem.op.full(p.Y)
        omega = np.concatenate([[0.0], problem.source.net_production(p.Y) @ wC, [0.0]])
        rows.append(
            dict(
                chi_st=p.chi_st,
                branch=p.branch,
                T_max=float(T.max()),
                C_st=float(np.interp(problem.Z_st, problem.Z, Yf @ wC)),
                omega_C_st=float(np.interp(problem.Z_st, problem.Z, omega)),
            )
        )
    lam, T_ext = fold_from_points(sc.points, [r["T_max"] for r in rows])
    T_mix = problem.mixing_temperature()
    lower = [
        (p.chi_st, float(np.max(T - T_mix))) for p, T in zip(sc.points, sc.T, strict=True) if p.branch == 2
    ]
    stable = [r for r in rows if r["branch"] == 0]
    T_at_1 = float(np.interp(0.0, np.log([r["chi_st"] for r in stable]), [r["T_max"] for r in stable]))
    return dict(
        case=name,
        n_Z=n_Z,
        runtime_s=runtime,
        steps=len(sc.points),
        rejected=sc.steps_rejected,
        reason=sc.reason,
        Z_st=problem.Z_st,
        extinction=dict(chi_st=float(np.exp(lam)), T_max=T_ext),
        T_max_at_chi_1=T_at_1,
        lower=dict(
            chi_min=min(c for c, _ in lower),
            chi_max=max(c for c, _ in lower),
            max_rise=max(r for _, r in lower),
        ),
        points=rows,
        problem=problem,
        curve=sc,
    )


def reproduce(name: str, cf: dict[str, Any], index: int, n_Z: int = N_DEFAULT) -> dict[str, Any]:
    """A counterflow flamelet solved in Z space at its own chi_st and chi(Z), from its own state.

    The Z-space residual of the interpolated counterflow state, and the temperature change on converging it.
    """
    case = CASES[name]
    gas = ct.Solution(mechanism_path(case["mechanism"]))
    shape = np.asarray(cf["chi_shape"])

    def profile(Z: np.ndarray, Z_st: float) -> np.ndarray:
        return np.interp(Z, PROFILE_Z, shape)

    problem = CounterflowZspaceProblem(gas, case["fuel"], AIR, P, n_Z, profile=profile)
    Zx, Yx = cf["Zx"], cf["Yx"]
    Y0 = np.stack([np.interp(problem.Z[1:-1], Zx, Yx[k]) for k in range(gas.n_species)], axis=1)
    lam = float(np.log(cf["chi_st"]))
    T0 = problem.temperature(Y0)
    out: dict[str, Any] = dict(index=index, chi_st=cf["chi_st"], T_max_cf=float(np.max(cf["T"])))
    try:
        Y, _ = solve_fixed(problem.op, Y0, lam, ContinuationSettings())
        T = problem.temperature(Y)
        out.update(T_max_z=float(T.max()), max_abs_dT=float(np.max(np.abs(T - T0))))
    except Exception as e:  # noqa: BLE001
        out["error"] = str(e)
    print(f"{name}: reproduce {out}", flush=True)
    return out


def zspace(name: str) -> dict[str, Any]:
    study = []
    for n in GRID_STUDY:
        r = zspace_curve(name, n)
        print(
            f"{name}: n_Z {n:4d}  extinction chi_st {r['extinction']['chi_st']:.5g}  T_max "
            f"{r['extinction']['T_max']:.2f}  T_max(chi=1) {r['T_max_at_chi_1']:.2f}  "
            f"{r['steps']} steps, {r['rejected']} rejected, {r['runtime_s']:.1f} s ({r['reason']})",
            flush=True,
        )
        study.append(r)
    main = next(r for r in study if r["n_Z"] == N_DEFAULT)
    out: dict[str, Any] = dict(
        case=name,
        label=CASES[name]["label"],
        Z_st=main["Z_st"],
        n_Z=N_DEFAULT,
        grid_study=[
            {
                k: r[k]
                for k in (
                    "n_Z",
                    "runtime_s",
                    "steps",
                    "rejected",
                    "reason",
                    "extinction",
                    "T_max_at_chi_1",
                    "lower",
                )
            }
            for r in study
        ],
        points=main["points"],
    )
    sc, problem = main["curve"], main["problem"]
    flame = [i for i, p in enumerate(sc.points) if p.branch <= UNSTABLE]
    lower = [i for i, p in enumerate(sc.points) if p.branch == EXTINGUISHED]
    picks = sorted(
        {0, max(flame, key=lambda i: sc.points[i].lam), flame[-1], lower[0], lower[-1]}
        | set(flame[:: max(1, len(flame) // 10)])
    )
    out["Z"] = problem.Z
    out["profiles"] = [dict(chi_st=sc.points[i].chi_st, branch=sc.points[i].branch, T=sc.T[i]) for i in picks]
    return out


def zspace_shape(name: str) -> dict[str, Any]:
    """The Z-space S-curve again, with the counterflow's chi(Z)/chi_st at its extinction in place of erfc."""
    out: dict[str, Any] = json.loads((OUT / f"counterflow_zspace_{name}.json").read_text())
    cf = json.loads((OUT / f"counterflow_cantera_{name}.json").read_text())
    ext = next(p for p in cf["profiles"] if p["index"] == cf["extinction"]["index"])
    Zp, shape = np.asarray(cf["Z"]), np.asarray(ext["chi_shape"])

    def profile(Z: np.ndarray, Z_st: float) -> np.ndarray:
        return np.interp(Z, Zp, shape)

    r = zspace_curve(name, N_DEFAULT, profile)
    out["counterflow_chi_shape"] = dict(
        extinction=r["extinction"], runtime_s=r["runtime_s"], lower=r["lower"], points=r["points"]
    )
    print(f"{name}: with the counterflow's chi(Z) at extinction: {r['extinction']}", flush=True)
    return out


def dump(obj: Any, path: Path) -> None:
    def clean(x: Any) -> Any:
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        return short(x)

    path.write_text(json.dumps(clean(obj), separators=(",", ":")) + "\n")
    print(f"wrote {path.relative_to(OUT.parents[2])}")


def main(argv: list[str]) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    step, names = argv[0], argv[1:] or list(CASES)
    if step == "counterflow_cantera":
        for name in names:
            dump(counterflow(name), OUT / f"counterflow_cantera_{name}.json")
    elif step == "counterflow_zspace":
        for name in names:
            dump(zspace(name), OUT / f"counterflow_zspace_{name}.json")
    elif step == "shape":
        for name in names:
            dump(zspace_shape(name), OUT / f"counterflow_zspace_{name}.json")
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
