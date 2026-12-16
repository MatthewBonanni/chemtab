"""Data of the figures of the single-valuedness limit: the ch4-air preset's table, built by
chemtab.api.build with every flamelet of the S-curve, checked against every state of its source
(about ten minutes, peak memory about 1 GB).

    uv run --extra dev python tools/docs/fold_data.py [case] [--store FILE] [--out FILE]

case is ch4 (the preset, the default), h2, ch4-h (the heat-loss levels HEAT_LOSS), ch4-P
(on a P axis, 1 and 2 atm) or ch4-half (the preset at 0.5 atm). Writes tools/docs/data/fold_ch4.json
for ch4, which tools/docs/fold_figures.py draws, and prints the off-table check's distribution for any case.
"""

from __future__ import annotations

import argparse
import json
import logging
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

import cantera as ct
import numpy as np
from numpy.typing import NDArray
from sources_data import short

from chemtab import api, fpv, remap
from chemtab.config import HEAT_LOSS, PRESETS, parse
from chemtab.manifold import state_fields
from chemtab.solvers.counterflow_zspace import BURNING, UNSTABLE
from chemtab.states import StateSet

Array = NDArray[np.float64]
DATA = Path(__file__).resolve().parent / "data"
NAMES = {BURNING: "burning", UNSTABLE: "unstable", 2: "extinguished"}


def config(case: str) -> str:
    """The input of a case: a preset, with heat-loss levels or on a P axis."""
    text = PRESETS["h2-air" if case == "h2" else "ch4-air"]
    if case == "ch4-h":
        text = text.replace(
            'type = "counterflow_zspace"', f'type = "counterflow_zspace"\nheat_loss = {list(HEAT_LOSS)}', 1
        )
    if case == "ch4-half":
        text = text.replace("pressure = 101325.0", "pressure = 50662.5")
    if case == "ch4-P":
        text = text.replace("pressure = 101325.0", "pressure = [101325.0, 202650.0]")
    return text


def checked(source: Any, states: StateSet, gas: ct.Solution) -> StateSet:
    """Every state the build's check measures: the source's off-table states and every flamelet."""
    return api._unseen(source, states, gas)


def field_errors(extra: StateSet, gas: ct.Solution, result: api.Result, names: list[str]) -> dict[str, float]:
    """The largest off-table error of each field at the states' own Z and C, S_Z = 0, relative to the
    field's range on the table."""
    table = result.table
    fields = state_fields(gas, extra.T, extra.Y, extra.pressure, table.progress_variable, table.species)
    C = extra.progress(gas, table.progress_variable)
    Z = np.broadcast_to(extra.nodes, C.shape)
    P = extra.pressure if "P" in table.axes else None
    H = fpv.enthalpy(gas, extra) if "H_NORM" in table.axes else None
    out = {}
    for name in names:
        values = table.fields[name].values
        span = float(np.max(values) - np.min(values))
        if span <= 0:
            continue
        one = replace(table, fields={**table.fields, name: replace(table.fields[name], data=values)})
        looked_up = one.lookup(name, Z, np.zeros_like(Z), C, P, H)
        out[name] = float(np.max(np.abs(looked_up - fields[name])) / span)
    return out


def near_tie(
    row: dict[str, Any], sets: list[StateSet], gas: ct.Solution, result: api.Result
) -> dict[str, Any]:
    """The column of the state the check holds to a near-tie with the largest error at its own T: the
    S-curve's C and T at its Z with the state in place, the state, the LAMBDA cell that holds it and
    the table across that cell."""
    extra, i, j = sets[row["set"]], row["index"], row["tied_j"]
    table = result.table
    group = api._group(extra, i, result.states)
    assert group is not None
    both, k = api._with(group, extra, i)
    C = both.progress(gas, table.progress_variable)[:, j]
    Z = extra.nodes[j : j + 1]
    lam = table.axes["LAMBDA"].nodes
    C_MIN, C_MAX = (float(v[0]) for v in table.bounds(Z, np.zeros(1)))
    m = int(np.searchsorted(lam, (C[k] - C_MIN) / (C_MAX - C_MIN), side="right")) - 1
    lo, hi = C_MIN + lam[m] * (C_MAX - C_MIN), C_MIN + lam[m + 1] * (C_MAX - C_MIN)
    nodes = C_MIN + lam * (C_MAX - C_MIN)
    window = (nodes > lo - 3 * (hi - lo)) & (nodes < hi + 3 * (hi - lo))
    C_tab = np.linspace(float(nodes[window][0]), float(nodes[window][-1]), 241)
    T_tab = table.lookup("T0", np.full(len(C_tab), Z[0]), np.zeros(len(C_tab)), C_tab)
    return {
        "Z": short(float(Z[0])),
        "chi_st": short(row["chi_st"]),
        "branch": [int(b) for b in both.labels["branch"]],
        "C": short(C),
        "T": short(both.T[:, j]),
        "k": int(k),
        "cell": [short(lo), short(hi)],
        "nodes": short(nodes[window]),
        "table": {"C": short(C_tab), "T": short(T_tab)},
        "error": short(row["tied_error"]),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("case", nargs="?", default="ch4", choices=["ch4", "h2", "ch4-h", "ch4-P", "ch4-half"])
    parser.add_argument("--store")
    parser.add_argument("--out")
    parser.add_argument("--slope", type=float)
    parser.add_argument("--memory-limit", type=float, help="table.memory_limit (GiB)")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    if args.slope is not None:
        remap.SLOPE = args.slope
    cfg = parse(config(args.case))
    if args.memory_limit is not None:
        cfg = replace(cfg, memory_limit=args.memory_limit)
    gas = ct.Solution(str(api.mechanism_file(cfg.mechanism)))
    start = time.time()
    result = api.build(cfg, args.store)
    built = time.time() - start
    states, table = result.states, result.table
    sources = [replace(cfg.source, pressure=p) for p in cfg.pressures or (cfg.source.pressure,)]
    sets = []
    for source, (_, at_p) in zip(sources, states.pressures(), strict=True):
        sets.append(checked(source, at_p, gas))
    controlled = [n for n in table.fields if n not in fpv.EXPONENTS and n not in ("C_MIN", "C_MAX")]
    controlled = [n for n in controlled if n not in ("H_MIN", "H_MAX")]
    rows, worst_fields = [], dict.fromkeys(controlled, 0.0)
    for n_set, extra in enumerate(sets):
        e = api.off_table_errors(extra, gas, table, states)
        error, ambiguity = e.error, e.ambiguity
        fold = (ambiguity > api.OFF_TABLE_TOLERANCE) | (e.shift > api.MOVED)
        tied = ~fold & (e.tie > api.OFF_TABLE_TOLERANCE)
        unique = ~fold & ~tied
        for i in range(len(extra)):
            j = int(np.argmax(error[i]))
            rows.append(
                {
                    "chi_st": float(extra.labels["chi_st"][i]),
                    "branch": int(extra.labels["branch"][i]),
                    "heat_loss": float(extra.labels.get("heat_loss", np.zeros(len(extra)))[i]),
                    "P": extra.pressure,
                    "error": float(error[i, j]),
                    "Z": float(extra.nodes[j]),
                    "ambiguity": float(ambiguity[i, j]),
                    "labeled": float(np.max(error[i][unique[i]], initial=0.0)),
                    "labeled_Z": float(extra.nodes[np.argmax(np.where(unique[i], error[i], -1.0))]),
                    "tied": bool(tied[i].any()),
                    "tied_error": float(np.max(error[i][tied[i]], initial=0.0)),
                    "tied_j": int(np.argmax(np.where(tied[i], error[i], -1.0))),
                    "set": n_set,
                    "index": i,
                    "near": float(np.max(e.near[i][tied[i]], initial=0.0)),
                    "fold": bool(fold[i, j]),
                    "profile": error[i],
                }
            )
        for name, e in field_errors(extra, gas, result, controlled).items():
            worst_fields[name] = max(worst_fields[name], e)
    errors = np.array([r["error"] for r in rows])
    tol = api.OFF_TABLE_TOLERANCE
    fold = np.array([r["fold"] for r in rows])
    sizes = " x ".join(str(len(a.nodes)) for a in table.axes.values())
    adjustment = result.report.adjustment
    C_range = float(np.max(table.fields["C_MAX"].values) - np.min(table.fields["C_MIN"].values))
    print(f"\n{args.case}: {len(rows)} states checked, table {sizes}, built in {built:.0f} s")
    off = result.off_table
    print(
        f"  check: {100 * off.error:.3g}% at {off.labels}, labeled {100 * off.labeled:.3g}%, "
        f"near-ties {100 * off.near:.3g}%, "
        f"excess {100 * off.excess:.3g}%, bound {100 * off.bound:.3g}%, passed {off.passed}, "
        f"cause {off.cause}"
    )
    print(
        f"  T error, % of peak: worst {100 * errors.max():.3g}, median {100 * np.median(errors):.3g}, "
        f"95th {100 * np.percentile(errors, 95):.3g}; over {100 * tol:g}%: {int(np.sum(errors > tol))}"
    )
    top = max(rows, key=lambda r: r["labeled"])
    print(
        f"  labeled uniquely: worst {100 * top['labeled']:.3g}% at Z {top['labeled_Z']:.3g}, "
        f"{NAMES[top['branch']]}, chi_st {top['chi_st']:.3g}; "
        f"{sum(r['labeled'] > tol for r in rows)} states over"
    )
    ties = [r for r in rows if r["tied"]]
    if ties:
        top = max(ties, key=lambda r: r["tied_error"])
        print(
            f"  near-ties of C within a LAMBDA cell, {len(ties)} states: worst at its own T "
            f"{100 * top['tied_error']:.3g}% ({NAMES[top['branch']]}, chi_st {top['chi_st']:.3g}), "
            f"from the nearest T between it and those it ties with "
            f"{100 * max(r['near'] for r in ties):.3g}%"
        )
    print(
        f"  states whose worst Z is in a fold (ambiguity > {100 * tol:g}%): {int(fold.sum())}, "
        f"over tolerance {int(np.sum(fold & (errors > tol)))}"
    )
    print(
        f"  lower bound of any (Z, C) table, half the largest ambiguity: "
        f"{50 * max(r['ambiguity'] for r in rows):.3g}%"
    )
    print(
        f"  adjustment of C: at most {100 * float(adjustment.max()) / C_range:.3g}% of the range of C, "
        f"in {int(np.sum(adjustment > 1e-3 * C_range))} of {adjustment.size} columns over 0.1%"
    )
    for b in (BURNING, UNSTABLE):
        mine = [r for r in rows if r["branch"] == b]
        if mine:
            top = max(mine, key=lambda r: r["error"])
            print(
                f"  {NAMES[b]:9s}: worst {100 * top['error']:.3g}% at Z {top['Z']:.3g}, "
                f"chi_st {top['chi_st']:.3g}, "
                f"heat loss {top['heat_loss']:g}, P {top['P']:g}, ambiguity {100 * top['ambiguity']:.3g}%; "
                f"{sum(r['error'] > tol for r in mine)} of {len(mine)} over"
            )
    print(
        "  fields, largest off-table error relative to range: "
        + ", ".join(f"{n} {e:.2g}" for n, e in sorted(worst_fields.items(), key=lambda kv: -kv[1])[:8])
    )
    placement = {n: e for n, e in result.report.interpolation_error.items() if n not in fpv.EXPONENTS}
    print(f"  interpolation error (placement): {max(placement.values()):.2g}")
    peak = api.peak_memory()
    if peak is not None:
        print(f"  peak memory {peak / 2**30:.2f} GiB")
    out = Path(args.out) if args.out else (DATA / "fold_ch4.json" if args.case == "ch4" else None)
    if out is None:
        return
    adiabatic = states if "heat_loss" not in states.labels else states.split("heat_loss")[0][1]
    ordered = fpv.with_mixing(gas, adiabatic)
    ordered = ordered.select(fpv.s_curve_order(ordered))
    C = ordered.progress(gas, table.progress_variable)
    T_rel = ordered.T / ordered.T.max()
    s = np.concatenate([[0.0], np.cumsum(np.sqrt(np.mean(np.diff(T_rel, axis=0) ** 2, axis=1)))])
    s /= s[-1]
    span = C.max(axis=0) - C.min(axis=0)
    fitted = np.array(C)
    for j in range(len(ordered.nodes)):
        order, fit, _ = remap.plan(C[:, j], ordered.T[:, j])
        fitted[order, j] = fit
    gap = np.max(np.abs(fitted - C), axis=0) / np.where(span > 0, span, 1.0)
    j = int(np.argmax(gap))
    Z_st = ordered.streams.Z_st if ordered.streams is not None else 0.5
    data = {
        "case": "ch4-air preset: CH4 and air at 300 K, 1 atm, FFCM-2, 201 nodes",
        "Z_st": short(Z_st),
        "flamelets": {
            "chi_st": short(ordered.labels["chi_st"]),
            "branch": [int(b) for b in ordered.labels["branch"]],
            "T_max": short(ordered.T.max(axis=1)),
            "C_st": short(np.array([np.interp(Z_st, ordered.nodes, c) for c in C])),
        },
        "column": {
            "Z": short(ordered.nodes[j]),
            "C": short(C[:, j]),
            "adjusted": short(fitted[:, j]),
            "s": short(s),
            "branch": [int(b) for b in ordered.labels["branch"]],
            "T": short(ordered.T[:, j]),
        },
        "states": {
            "Z": short(states.nodes),
            "chi_st": short(np.array([r["chi_st"] for r in rows])),
            "branch": [r["branch"] for r in rows],
            "error": [short(np.round(r["profile"], 6)) for r in rows],
        },
        "check": {"tolerance": tol, "worst": short(float(errors.max()))},
        "tie": near_tie(max(rows, key=lambda r: r["tied_error"]), sets, gas, result),
    }
    out.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
