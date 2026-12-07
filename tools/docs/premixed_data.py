"""Data of the figures of the premixed_cantera source and the fpi model: the ch4-air-fpi preset (FFCM-2,
methane and air at 300 K and 1 atm) built by chemtab.api.build.

    uv run --extra dev python tools/docs/premixed_data.py

Writes tools/docs/data/premixed_ch4.json: every flame's phi, Z, flame speed, thickness and burnt
temperature, the levels of progress, T and C at the levels of the leanest, stoichiometric and richest
flames, the off-table flames' phi and speed, the table's T0 and OMEGA_C at S_Z = 0, and every
off-table column's largest error. tools/docs/premixed_figures.py draws the figures from that file
alone.
"""

from __future__ import annotations

import argparse
import json
import logging
import time
from pathlib import Path
from typing import Any

import cantera as ct
import numpy as np
from sources_data import short

from chemtab import api
from chemtab.config import PRESETS, parse
from chemtab.states import StateSet

OUT = Path(__file__).resolve().parent / "data" / "premixed_ch4.json"


def rows(a: Any) -> list[Any]:
    return [short(np.asarray(r)) for r in np.asarray(a)]


def column_errors(extra: StateSet, gas: ct.Solution, table: Any) -> list[float]:
    """The largest error of each column of extra against the table at S_Z = 0, relative to the
    column's peak temperature (api.off_table_columns)."""
    C = extra.progress(gas, table.progress_variable)
    T = table.lookup("T0", np.broadcast_to(extra.nodes, C.shape), np.zeros_like(C), C)
    return short(np.max(np.abs(T - extra.T), axis=0) / extra.T.max(axis=0))


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="  %(message)s")
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, help="another input than the preset's, to try the script")
    args = parser.parse_args()
    config = parse(args.input.read_text() if args.input else PRESETS["ch4-air-fpi"])
    gas = ct.Solution(str(api.mechanism_file(config.mechanism)))
    start = time.time()
    result = api.build(config, log=lambda m: print(f"  {m}", flush=True))
    print(f"built in {time.time() - start:.0f} s")
    table, states = result.table, result.states
    phi, Z = states.columns["phi"], states.nodes
    C = states.progress(gas, table.progress_variable)
    shown = {"lean": 0, "stoichiometric": int(np.argmin(np.abs(phi - 1.0))), "rich": len(phi) - 1}
    extra, mixing = result.checked
    between = ~np.isin(extra.columns["phi"], phi)
    Z_t, lam = table.axes["Z"].nodes, table.axes["LAMBDA"].nodes
    data = {
        "case": "ch4-air-fpi preset: CH4 and air at 300 K, 1 atm, FFCM-2",
        "Z_st": short(states.streams.Z_st if states.streams is not None else 0.0),
        "phi": short(phi),
        "Z": short(Z),
        "SL": short(states.columns["SL"]),
        "DELTA_L": short(states.columns["DELTA_L"]),
        "T_b": short(states.T[-1]),
        "levels": short(states.labels["progress"]),
        "profiles": {
            name: {"phi": short(phi[j]), "T": short(states.T[:, j]), "C": short(C[:, j])}
            for name, j in shown.items()
        },
        "off_table_flames": {
            "phi": short(extra.columns["phi"][between]),
            "SL": short(extra.columns["SL"][between]),
        },
        "table": {
            "Z": short(Z_t),
            "LAMBDA": short(lam),
            "C_MIN": short(table.fields["C_MIN"].values[:, 0]),
            "C_MAX": short(table.fields["C_MAX"].values[:, 0]),
            "T0": rows(table.fields["T0"].values[:, 0, :]),
            "OMEGA_C": rows(table.fields["OMEGA_C"].values[:, 0, :]),
            "SL": short(table.fields["SL"].values[:, 0]),
        },
        "check": {
            "flames": {"Z": short(extra.nodes), "between": [bool(b) for b in between]},
            "flame_errors": column_errors(extra, gas, table),
            "mixing": {"Z": short(mixing.nodes), "errors": column_errors(mixing, gas, table)},
            "tolerance": api.OFF_TABLE_TOLERANCE,
            "error": short(result.off_table.error),
            "labels": {k: short(v) for k, v in result.off_table.labels.items()},
            "passed": bool(result.off_table.passed),
        },
        "grid": {a: len(table.axes[a].nodes) for a in table.axes},
        "interpolation_error": {k: short(v) for k, v in result.report.interpolation_error.items()},
    }
    out = OUT if args.input is None else args.input.with_suffix(".json")
    out.write_text(json.dumps(data, indent=1) + "\n")
    print(f"wrote {out}: {len(phi)} flames, phi {phi[0]:.3f} to {phi[-1]:.3f}, off-table {result.off_table}")


if __name__ == "__main__":
    main()
