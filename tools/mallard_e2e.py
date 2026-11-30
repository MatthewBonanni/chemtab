"""A chemtab table in Mallard: `mallard check` and a one-step run, compared with the table itself.

    uv run python tools/mallard_e2e.py TABLE --mallard PATH/TO/mallard [--workdir DIR]

The case is a strip 0 <= x <= 1 of N cells with Z = x, at rest, initialized burnt (C = "burnt", the
table's C_MAX at Z) and, in a second run, fresh (C = 0). Mallard writes T_TABLE, C_NORM and HRR, looked
up in the table at each cell's Z and C (HRR scaled by (RHO / RHO0)^2, as Mallard scales the source); the
script looks the same fields up in the table itself
(multilinear in Z and LAMBDA at SZ = 0) from the cells' Z and C, and compares. Needs a Mallard built
with HDF5. Exit status 1 if Mallard fails or a field differs by more than the tolerance.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np

from chemtab.io import mallard

N = 200
CASE = """[run]
n_steps = 1
cfl = 0.1

[mesh]
type = "cartesian"
Nx = {N}
Ny = 1
Lx = 1.0
Ly = 0.01

[physics]
type = "euler"
gas = "flamelet"
table = "{table}"

[initialize]
type = "analytical"
p = "{p}"
T = "300"
u = ["0", "0"]
Z = "x"
C = "{C}"

[[boundaries]]
name = "left"
type = "symmetry"

[[boundaries]]
name = "right"
type = "symmetry"

[[boundaries]]
name = "bottom"
type = "symmetry"

[[boundaries]]
name = "top"
type = "symmetry"

[[write_data]]
prefix = "e2e"
format = "vtkhdf"
interval = 1
fields = ["T_TABLE", "C_NORM", "HRR", "RHO", "Y_Z", "Y_C"]
"""


def cells(path: Path) -> dict[str, np.ndarray]:
    """The first snapshot's cell fields and cell-center x from a VTKHDF file."""
    with h5py.File(path, "r") as f:
        root = f["VTKHDF"]
        points = root["Points"][()]
        conn = root["Connectivity"][()]
        offsets = root["Offsets"][()]
        n_cells = int(root["NumberOfCells"][0])
        x = np.array([points[conn[offsets[i] : offsets[i + 1]], 0].mean() for i in range(n_cells)])
        data = {name: root["CellData"][name][:n_cells] for name in root["CellData"]}
    data["x"] = x
    return data


def run_case(mallard_bin: Path, table: Path, workdir: Path, C: str, pressure: float) -> dict[str, np.ndarray]:
    workdir.mkdir(parents=True, exist_ok=True)
    (workdir / "input.toml").write_text(CASE.format(N=N, table=table.resolve(), C=C, p=pressure))
    for args in (["check", "input.toml"], ["-i", "input.toml", "--kokkos-num-threads=2"]):
        done = subprocess.run([str(mallard_bin), *args], cwd=workdir, capture_output=True, text=True)
        if done.returncode != 0:
            sys.stderr.write(done.stdout[-3000:] + done.stderr[-3000:])
            raise SystemExit(f"mallard {' '.join(args)} failed in {workdir}")
    first = workdir / "e2e_000000.vtkhdf"
    if not first.exists():
        raise SystemExit(f"no {first}")
    return cells(first)


def lookup(t: mallard.Table, name: str, Z: np.ndarray, C: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The table's field and LAMBDA at (Z, SZ = 0, C), multilinear: an independent lookup."""
    nodes, lam_nodes = t.axes["Z"].nodes, t.axes["LAMBDA"].nodes
    i = np.clip(np.searchsorted(nodes, Z, side="right") - 1, 0, len(nodes) - 2)
    w = (Z - nodes[i]) / (nodes[i + 1] - nodes[i])
    lo = (1 - w) * t.fields["C_MIN"].values[i, 0] + w * t.fields["C_MIN"].values[i + 1, 0]
    hi = (1 - w) * t.fields["C_MAX"].values[i, 0] + w * t.fields["C_MAX"].values[i + 1, 0]
    span = hi - lo
    lam = np.clip(np.divide(C - lo, span, out=np.zeros_like(C), where=span > 0), 0.0, 1.0)
    j = np.clip(np.searchsorted(lam_nodes, lam, side="right") - 1, 0, len(lam_nodes) - 2)
    v = (lam - lam_nodes[j]) / (lam_nodes[j + 1] - lam_nodes[j])
    f = t.fields[name].values[:, 0, :].astype(float)
    value = (
        (1 - w) * (1 - v) * f[i, j]
        + w * (1 - v) * f[i + 1, j]
        + (1 - w) * v * f[i, j + 1]
        + w * v * f[i + 1, j + 1]
    )
    return value, lam


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("table", type=Path)
    parser.add_argument("--mallard", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, default=Path("mallard_e2e"))
    parser.add_argument("--rtol", type=float, default=1e-9)
    args = parser.parse_args()
    problems = mallard.check(args.table)
    if problems:
        print("\n".join(problems), file=sys.stderr)
        return 1
    t = mallard.read(args.table)
    status = 0
    for C in ("burnt", "0"):
        got = run_case(args.mallard, args.table, args.workdir / f"C_{C}", C, t.pressure)
        z, c = got["Y_Z"], got["Y_C"]
        print(f"C = {C!r}: {len(z)} cells, Z from {z.min():.4f} to {z.max():.4f}")
        for name, table_name in (("T_TABLE", "T0"), ("HRR", "HRR")):
            want, lam = lookup(t, table_name, z, c)
            if name == "HRR":
                want = want * (got["RHO"] / lookup(t, "RHO0", z, c)[0]) ** 2
            scale = max(float(np.max(np.abs(t.fields[table_name].values[:, 0, :]))), 1e-300)
            err = float(np.max(np.abs(got[name] - want))) / scale
            ok = err <= args.rtol
            status |= not ok
            verdict = "ok" if ok else "FAIL"
            print(f"  {name}: largest difference {err:.2e} of the table's largest {scale:.6g} {verdict}")
        err = float(np.max(np.abs(got["C_NORM"] - lam)))
        status |= err > args.rtol
        print(f"  C_NORM: largest difference {err:.2e}, LAMBDA from {lam.min():.6f} to {lam.max():.6f}")
    return int(status)


if __name__ == "__main__":
    sys.exit(main())
