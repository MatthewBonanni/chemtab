"""Data of the figures of preheated streams: the ch4-air preset's S-curve (FFCM-2, 101 nodes, fuel at
300 K) at each oxidizer temperature of the table in docs/theory/flamelets.md (about 4 minutes each on
one thread).

    uv run --extra dev python tools/docs/preheat_data.py [--store FILE]

Writes tools/docs/data/preheat_ch4.json: per oxidizer temperature, every state's chi_st, branch and
peak temperature, and the ignition and extinction points; at PROFILE_T, T(Z) of the burning flamelet
of least chi_st, below the ignition point, and of the mixing solution, the table's C_MIN.
tools/docs/preheat_figures.py draws the figures from that file alone.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import cantera as ct
import numpy as np
from sources_data import short

from chemtab import api, fpv
from chemtab.config import PRESETS, parse
from chemtab.solvers.counterflow_zspace import BURNING, UNSTABLE

OUT = Path(__file__).resolve().parent / "data" / "preheat_ch4.json"
NODES = 101
T_OX = (300.0, 900.0, 1000.0, 1100.0, 1200.0, 1300.0, 1400.0, 1500.0, 1700.0, 2000.0, 2500.0, 3000.0)
PROFILE_T = 1000.0


def config(T_ox: float) -> str:
    text = PRESETS["ch4-air"].replace(
        'type = "counterflow_zspace"', f'type = "counterflow_zspace"\nnodes = {NODES}'
    )
    head, oxidizer = text.split("[streams.oxidizer]")
    return head + "[streams.oxidizer]" + oxidizer.replace("T = 300.0", f"T = {T_ox}", 1)


def case(T_ox: float, store: Path | None) -> dict[str, Any]:
    cfg = parse(config(T_ox))
    gas = ct.Solution(str(api.mechanism_file(cfg.mechanism)))
    states = cfg.source.solve(gas, cfg.mechanism, api.provenance(cfg).mechanism_sha256, store)
    branch = states.labels["branch"]
    chi = states.labels["chi_st"]
    out: dict[str, Any] = {
        "T_ox": T_ox,
        "chi_st": short(chi),
        "branch": [int(b) for b in branch],
        "T_max": short(states.T.max(axis=1)),
        "monotonic": not bool(np.any(branch == UNSTABLE)),
        "chi_ign": None,
        "chi_ext": None,
    }
    if not out["monotonic"]:
        out["chi_ext"] = short(api.extinction(states)[0])
        out["chi_ign"] = short(fpv.ignition(states))
    if T_ox == PROFILE_T:
        burning = np.flatnonzero(branch == BURNING)
        k = int(burning[np.argmin(chi[burning])])
        mixing = fpv.with_mixing(gas, states)
        out["profile"] = {
            "Z": short(states.nodes),
            "chi_st": short(chi[k]),
            "T": short(states.T[k]),
            "T_mixing": short(mixing.T[-1]),
            "Z_st": short(states.streams.Z_st if states.streams is not None else 0.0),
        }
    print(f"T_ox {T_ox:g} K: {len(chi)} states, ignition {out['chi_ign']}, extinction {out['chi_ext']}")
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--store", type=Path, default=None)
    args = parser.parse_args()
    data = {
        "case": f"ch4-air preset: CH4 at 300 K, air at T_ox, 1 atm, FFCM-2, {NODES} nodes",
        "cases": [case(T, args.store) for T in T_OX],
    }
    OUT.write_text(json.dumps(data, indent=1) + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
