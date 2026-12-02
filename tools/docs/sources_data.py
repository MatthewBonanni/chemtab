"""Data of the figures of the Sources and models page, for the h2-air preset's streams (a few minutes).

    uv run --extra dev python tools/docs/sources_data.py

Writes tools/docs/data/sources_h2.json: the S-curves of the counterflow zspace source and of the
counterflow cantera source at unity Lewis number and mixture-averaged, the counterflow domain's
width and Peclet number along its S-curve, and Bilger's mixture fraction at the inlets of single
counterflow flames on domains of fixed Peclet number. tools/docs/guide_figures.py draws the figures
from that file alone.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import cantera as ct
import numpy as np

from chemtab.mechanism import Stream, StreamStates
from chemtab.sources.counterflow_cantera import CounterflowCanteraSource
from chemtab.sources.counterflow_zspace import CounterflowZspaceSource
from chemtab.states import StateSet, default_progress_variable, weight_vector

OUT = Path(__file__).resolve().parent / "data" / "sources_h2.json"
P = 101325.0
FUEL = Stream({"H2": 0.5, "N2": 0.5}, 300.0)
AIR = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
MECHANISM = "h2o2.yaml"
PECLET_SWEEP = [8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 70.0, 100.0, 150.0, 200.0]


def short(x: Any) -> Any:
    if isinstance(x, np.ndarray):
        return [short(float(v)) for v in x]
    if isinstance(x, list):
        return [short(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(f"{float(x):.6g}")
    if isinstance(x, np.integer):
        return int(x)
    return x


def curve(gas: ct.Solution, states: StateSet, profiles: bool = False) -> dict[str, Any]:
    """chi_st, branch, peak temperature and C_st of every state; with profiles, T on Z too."""
    C = states.progress(gas, default_progress_variable(gas))
    Z_st = states.streams.Z_st if states.streams is not None else 0.5
    out: dict[str, Any] = {
        "chi_st": short(states.labels["chi_st"]),
        "branch": [int(b) for b in states.labels["branch"]],
        "T_max": short(states.T.max(axis=1)),
        "C_st": short(np.array([np.interp(Z_st, states.nodes, c) for c in C])),
    }
    if profiles:
        out["Z"] = short(states.nodes)
        out["T"] = [short(T) for T in states.T]
    return out


def rho_D_max(gas: ct.Solution, source: CounterflowCanteraSource, st: StreamStates) -> float:
    """The largest rho D of the streams' species, as CounterflowCanteraSource.domain takes it."""
    values = []
    for T, Y in ((source.fuel.T, st.Y_fuel), (source.oxidizer.T, st.Y_oxidizer)):
        gas.TPY = T, source.pressure, Y
        values.append(gas.density * float(np.max(gas.mix_diff_coeffs_mass[Y > 0.0])))
    return max(values)


def counterflow(gas: ct.Solution, transport: str) -> dict[str, Any]:
    source = CounterflowCanteraSource(FUEL, AIR, P, transport=transport)
    states = source.solve(gas, MECHANISM, "")
    out = curve(gas, states, profiles=True)
    g = source.solution(gas)
    st = source.streams(g)
    rho_D = rho_D_max(g, source, st)
    flames = source._traced["flames"]
    width = [float(fl.saved.grid[-1] - fl.saved.grid[0]) for fl in flames]
    out["width"] = short(np.array(width))
    out["peclet"] = short(np.array([fl.mdot[0] * w / rho_D for fl, w in zip(flames, width, strict=True)]))
    out["leak"] = short(np.array([fl.leak for fl in flames]))
    return out


@dataclass(frozen=True)
class FixedPeclet(CounterflowCanteraSource):
    """The counterflow cantera source's first flame on a domain of a given Peclet number."""

    peclet: float = 100.0

    def domain(self, gas: ct.Solution, st: StreamStates, mdot: float | None = None) -> float:
        return self.peclet * rho_D_max(gas, self, st) / (mdot or self.mdot)


def leak_sweep(gas: ct.Solution) -> dict[str, Any]:
    """Bilger's mixture fraction's distance from 0 or 1 at the inlets of the first flame (mdot 0.01
    kg/(m^2 s)) on domains of each Peclet number."""
    leak, chi = [], []
    for pe in PECLET_SWEEP:
        source = FixedPeclet(FUEL, AIR, P, peclet=pe)
        g = source.solution(gas)
        st = source.streams(g)
        f = source._flame(g, st)
        f.solve(loglevel=0, auto=True)
        flame = source._record(g, f, st, weight_vector(g, default_progress_variable(g)))
        leak.append(flame.leak)
        chi.append(flame.chi_st)
    return {"peclet": PECLET_SWEEP, "leak": short(np.array(leak)), "chi_st": short(np.array(chi))}


def main() -> None:
    gas = ct.Solution(MECHANISM)
    zspace = CounterflowZspaceSource(FUEL, AIR, P).solve(gas, MECHANISM, "")
    data = {
        "case": "h2-air preset: H2/N2 (1:1) and air at 300 K, 1 atm, h2o2.yaml",
        "Z_st": short(zspace.streams.Z_st if zspace.streams is not None else 0.0),
        "counterflow_zspace": curve(gas, zspace),
        "counterflow_cantera": counterflow(gas, "unity-lewis"),
        "counterflow_cantera_mixture_averaged": counterflow(gas, "mixture-averaged"),
        "leak_sweep": leak_sweep(gas),
    }
    OUT.write_text(json.dumps(data, indent=1) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
