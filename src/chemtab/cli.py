"""The chemtab command: init, run, check and info."""

from __future__ import annotations

import argparse
import logging
import sys
from collections.abc import Sequence
from pathlib import Path

import h5py
import numpy as np

from chemtab import api, fpi, fpv
from chemtab.config import PRESETS, ConfigError, load
from chemtab.io import mallard
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED, UNSTABLE


def _init(args: argparse.Namespace) -> int:
    out = Path(args.output)
    if out.exists() and not args.force:
        print(f"{out} exists; pass --force to overwrite it", file=sys.stderr)
        return 1
    out.write_text(PRESETS[args.preset])
    print(f"wrote {out}; run it with: chemtab run {out}")
    return 0


def _run(args: argparse.Namespace) -> int:
    progress = logging.StreamHandler(sys.stdout)
    progress.setFormatter(logging.Formatter("  %(message)s"))
    sources = logging.getLogger("chemtab.sources")
    sources.addHandler(progress)
    sources.setLevel(logging.INFO)
    try:
        config = load(args.config)
        print(f"solving {config.source.describe()} with {config.mechanism}", flush=True)
        store = api.store_path(config, args.output) if not args.no_store else None
        if store is not None:
            print(f"  flamelet store {store}", flush=True)
        result, problems = api.run(
            config, args.output, store=not args.no_store, log=lambda m: print(f"  {m}", flush=True)
        )
    except ConfigError as e:
        print(f"{args.config}: {e}", file=sys.stderr)
        return 1
    states, report = result.states, result.report
    for p, at_p in states.pressures():
        pad = "  "
        if "P" in states.labels:
            print(f"{pad}at {p:g} Pa:")
            pad += "  "
        for f, group in at_p.split("heat_loss"):
            at = pad
            if "heat_loss" in states.labels:
                print(f"{pad}heat loss {f:g}:")
                at += "  "
            labels = group.labels
            if "chi_st" in labels and "branch" in labels:
                for name, b in (("burning", BURNING), ("unstable", UNSTABLE), ("extinguished", EXTINGUISHED)):
                    chi = labels["chi_st"][labels["branch"] == b]
                    if len(chi):
                        span = f"chi_st {chi.min():.4g} to {chi.max():.4g} 1/s"
                        print(f"{at}{name:12s} branch: {len(chi):4d} flamelets, {span}")
                if not np.any(labels["branch"] == UNSTABLE):
                    print(
                        f"{at}monotonic S-curve: no extinction or ignition, "
                        "the mixture autoignites at every chi_st"
                    )
                    continue
                chi_ext, T_ext = api.extinction(group)
                print(f"{at}extinction at chi_st = {chi_ext:.5g} 1/s, T_max = {T_ext:.1f} K")
                chi_ign = fpv.ignition(group)
                if chi_ign is not None:
                    print(
                        f"{at}autoignition: no extinguished flamelet below the ignition point, "
                        f"chi_st = {chi_ign:.4g} 1/s"
                    )
            elif "progress" in labels and "phi" in group.columns:
                phi, SL, Z = group.columns["phi"], group.columns["SL"], group.nodes
                print(
                    f"{at}{len(Z)} free flames, phi {phi[0]:.4g} to {phi[-1]:.4g} "
                    f"(Z {Z[0]:.4g} to {Z[-1]:.4g}), each at {len(group)} levels of progress"
                )
                k = int(np.argmax(SL))
                fastest = f"the fastest at phi = {phi[k]:.4g}"
                print(f"{at}flame speed {SL.min():.3g} to {SL.max():.3g} m/s, {fastest}")
                print(
                    f"{at}flammability limits reached at phi = {phi[0]:.4g} and {phi[-1]:.4g}; beyond them, "
                    "the limit flames mixed with the pure streams (branch mixing)"
                )
            else:
                print(f"{at}{len(group)} states")
    fields = result.table.fields
    C_range = float(np.max(fields["C_MAX"].values) - np.min(fields["C_MIN"].values)) or 1.0
    moved = report.adjustment > 1e-9 * C_range
    premixed = config.model == "fpi"
    along, kept = ("through each flame", "state") if premixed else ("along the S-curve", "flamelet")
    if config.monotone_progress:
        print(
            f"  every {kept} kept; C adjusted to rise {along} in {int(np.count_nonzero(moved))} "
            f"of {moved.size} columns, by at most {100 * float(np.max(report.adjustment)) / C_range:.2g}% "
            "of the range of C"
        )
    else:
        print(f"  every {kept} kept; C not adjusted (table.monotone_progress = false): columns ordered by C")
    errors = sorted(report.interpolation_error.items(), key=lambda kv: -kv[1])
    for heading, controlling in (
        ("interpolation error, the largest relative to each field's range:", True),
        ("not controlling the grid's placement:", False),
    ):
        listed = [(n, e) for n, e in errors if (n in report.controlled) == controlling]
        print(f"  {heading}")
        for k in range(0, len(listed), 6):
            print("    " + ", ".join(f"{name} {e:.2g}" for name, e in listed[k : k + 6]))
    off = result.off_table
    where = ", ".join(
        f"{k} = {fpi.BRANCHES.get(int(v), v)}" if premixed and k == "branch" else f"{k} = {v:.4g}"
        for k, v in off.labels.items()
    )
    fold, folds = ("FPI_FOLD", "C falls back through the flame") if premixed else ("FPV_FOLD", "C folds back")
    curve = "flame" if premixed else "S-curve"
    tol = 100 * api.OFF_TABLE_TOLERANCE
    verdict = "within" if off.within else "NOT within"
    print(f"  off-table state at {where}: T0 within {100 * off.error:.2f}% of its peak, {verdict} {tol:.1f}%")
    if not off.within and off.labeled <= api.OFF_TABLE_TOLERANCE:
        if off.ambiguity > api.OFF_TABLE_TOLERANCE:
            print(
                f"  {fold}: there {folds}; another state of the {curve} with its (Z, C) differs by "
                f"{100 * off.ambiguity:.2g}% of its peak T, and the table's C is adjusted by "
                f"{100 * off.adjustment:.2g}% of the range of C"
            )
        else:
            print(
                f"  {fold}: there {folds} and the table's C is adjusted by "
                f"{100 * off.adjustment:.2g}% of the range of C; no other state of the {curve} with its "
                "(Z, C) differs by more than "
                f"{100 * off.ambiguity:.2g}% of its peak T"
            )
        print(
            f"  no (Z, C) table can miss this {curve} by less than {100 * off.bound:.2g}% somewhere; where C "
            f"labels the states, within {100 * off.labeled:.2f}% (at near-ties of C within a LAMBDA cell, "
            f"{100 * off.near:.2f}% from the temperatures they tie); elsewhere {100 * off.excess:.2f}% "
            "beyond twice that"
        )
        if off.passed:
            print(f"  {off.cause}")
    path = args.output or config.output
    if not off.passed:
        print(f"{path} fails the off-table check: {off.cause}", file=sys.stderr)
        return 1
    if problems:
        print(f"{path} fails the table format's checks:", file=sys.stderr)
        for problem in problems:
            print(f"  {problem}", file=sys.stderr)
        return 1
    unread = mallard.unread(path)
    if unread:
        print(f"wrote {path}; it passes every check of the table format, but Mallard does not read yet")
        print(f"  {', '.join(unread)}")
    else:
        print(f"wrote {path}; it passes every check of Mallard's table format")
    return 0


def _check(args: argparse.Namespace) -> int:
    status = 0
    for path in args.tables:
        problems = mallard.check(path)
        if problems:
            status = 1
            print(f"{path}: {len(problems)} problems", file=sys.stderr)
            for p in problems:
                print(f"  {p}", file=sys.stderr)
        else:
            unread = mallard.unread(path)
            print(f"{path}: valid" + (f"; Mallard does not read yet: {', '.join(unread)}" if unread else ""))
    return status


def _info(args: argparse.Namespace) -> int:
    with h5py.File(args.table, "r") as f:
        a = f.attrs
        print(
            f"{args.table}: {a.get('format')} version {a.get('version')}, model {a.get('model')}, "
            f"thermodynamics {a.get('thermodynamics')}"
            + (f", pressure {a.get('pressure')} Pa" if "pressure" in a else "")
        )
        for name in f.get("axes", {}):
            d = f["axes"][name]
            print(f"  axis {name}: {d.shape[0]} nodes, {d[0]:.4g} to {d[-1]:.4g}, {d.attrs.get('transform')}")
        for name, d in f.get("fields", {}).items():
            axes = ", ".join(s.decode() if isinstance(s, bytes) else str(s) for s in d.attrs.get("axes", []))
            print(f"  field {name} ({d.attrs.get('units')}) on ({axes}), {d.dtype}")
        md = f.get("model_data")
        if md is not None:
            print(
                f"  transport {md.attrs.get('transport')}, "
                f"Z_st {md.attrs.get('stoichiometric_mixture_fraction')}"
            )
            if "progress_variable" in md:
                print(f"  progress variable: {dict(md['progress_variable'].attrs)}")
        pr = f.get("provenance")
        if pr is not None:
            gen, mech = pr.get("generator"), pr.get("mechanism")
            if gen is not None:
                made = f"{gen.attrs.get('name')} {gen.attrs.get('version')}"
                print(f"  made by {made} on {pr.attrs.get('created')}")
            if mech is not None:
                print(f"  mechanism {mech.attrs.get('name')}, sha256 {mech.attrs.get('sha256')}")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point of the chemtab command; returns the exit status."""
    parser = argparse.ArgumentParser(prog="chemtab", description="Chemistry tables for CFD.")
    parser.add_argument("--version", action="version", version=f"chemtab {api._version('chemtab')}")
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("init", help="write a sample input file")
    p.add_argument("preset", choices=sorted(PRESETS))
    p.add_argument("-o", "--output", default="chemtab.toml")
    p.add_argument("--force", action="store_true", help="overwrite an existing file")
    p.set_defaults(func=_init)
    p = sub.add_parser("run", help="solve the flamelets, build the table, write and check it")
    p.add_argument("config")
    p.add_argument("-o", "--output", help="the table's path, instead of table.output")
    p.add_argument("--no-store", action="store_true", help="neither read nor write the flamelet store")
    p.set_defaults(func=_run)
    p = sub.add_parser("check", help="check tables against Mallard's table format")
    p.add_argument("tables", nargs="+")
    p.set_defaults(func=_check)
    p = sub.add_parser("info", help="print a table's tags, axes, fields and provenance")
    p.add_argument("table")
    p.set_defaults(func=_info)
    args = parser.parse_args(argv)
    status: int = args.func(args)
    return status


if __name__ == "__main__":
    sys.exit(main())
