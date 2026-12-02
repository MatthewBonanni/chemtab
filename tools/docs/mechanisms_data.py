"""Data of the figure of the Mechanisms page: the S-curve of the ch4-air preset's streams with FFCM-2 and
with GRI-Mech 3.0 (several minutes).

    uv run --extra dev python tools/docs/mechanisms_data.py

Writes tools/docs/data/mechanisms_ch4.json, which tools/docs/guide_figures.py draws.
"""

from __future__ import annotations

import json
from pathlib import Path

import cantera as ct
import numpy as np
from sources_data import curve, short

from chemtab.mechanism import Stream, mechanism_path
from chemtab.sources.counterflow_zspace import CounterflowZspaceSource

OUT = Path(__file__).resolve().parent / "data" / "mechanisms_ch4.json"
FUEL = Stream({"CH4": 1.0}, 300.0)
AIR = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
MECHANISMS = ["ffcm2.yaml", "gri30.yaml"]


def main() -> None:
    data: dict[str, object] = {"case": "ch4-air preset: CH4 and air at 300 K, 1 atm"}
    for name in MECHANISMS:
        gas = ct.Solution(mechanism_path(name))
        states = CounterflowZspaceSource(FUEL, AIR, 101325.0).solve(gas, name, "")
        data[name] = {**curve(gas, states), "species": gas.n_species, "reactions": gas.n_reactions}
        data["Z_st"] = short(float(states.streams.Z_st if states.streams else np.nan))
        print(f"{name}: {len(states)} flamelets")
    OUT.write_text(json.dumps(data, indent=1) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
