"""An on-disk store of solved flamelets: one HDF5 file, a group per S-curve keyed by what determines it.

The key is the SHA-256 of the source's settings (the solver's version, the mechanism's checksum,
Cantera's version, the streams, the pressure, the Z grid, and the continuation's settings), so a build
reuses flamelets only when it would have solved the same ones, and table options never change it.
Each continuation is written as it goes: its points, appended one per accepted step, and the state its
next step needs, so an interrupted S-curve resumes where it stopped.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import h5py
import numpy as np

from chemtab.solvers.counterflow_zspace import ContinuationResult, ContinuationState, Point

FORMAT = "chemtab-flamelets"
VERSION = 1


def key(settings: dict[str, Any]) -> str:
    """The SHA-256 of the settings as canonical JSON."""
    text = json.dumps(settings, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()


class FlameletStore:
    """The S-curves in one file, opened per write so that every accepted step is on disk."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        if self.path.exists():
            try:
                with h5py.File(self.path, "r") as f:
                    fmt = f.attrs.get("format")
            except OSError as e:
                raise OSError(f"{self.path} is not a readable flamelet store; delete it to start anew") from e
            if fmt != FORMAT:
                raise OSError(f"{self.path} is not a chemtab flamelet store (format {fmt!r})")

    def curve(self, settings: dict[str, Any]) -> CurveCheckpoint:
        """The checkpoint of the S-curve these settings determine, new or stored."""
        return CurveCheckpoint(self, key(settings), settings)

    def _open(self, mode: str) -> h5py.File:
        f = h5py.File(self.path, mode)
        if mode != "r" and "format" not in f.attrs:
            f.attrs["format"] = FORMAT
            f.attrs["version"] = VERSION
        return f


class CurveCheckpoint:
    """One S-curve's group in the store; the Checkpoint of chemtab.solvers.counterflow_zspace.s_curve."""

    def __init__(self, store: FlameletStore, key: str, settings: dict[str, Any]):
        self.store, self.key, self.settings = store, key, settings

    def _group(self, f: h5py.File, phase: str) -> h5py.Group | None:
        node = f.get(f"{self.key}/{phase}")
        return node if isinstance(node, h5py.Group) else None

    def load(self, phase: str) -> ContinuationState | ContinuationResult | None:
        """The phase's state after its last accepted step, its result if it finished, or None."""
        if not self.store.path.exists():
            return None
        with self.store._open("r") as f:
            g = self._group(f, phase)
            if g is None:
                return None
            n = int(g.attrs["n_points"])
            points = [
                Point(float(lam), np.asarray(Y), int(b), int(it))
                for lam, Y, b, it in zip(
                    g["lam"][:n], g["Y"][:n], g["branch"][:n], g["newton_iterations"][:n], strict=True
                )
            ]
            turning = [(float(lam), int(i)) for lam, i in g["turning_points"][()]]
            rejected = int(g.attrs["steps_rejected"])
            if "reason" in g.attrs:
                return ContinuationResult(points, str(g.attrs["reason"]), rejected, turning)
            return ContinuationState(
                points,
                np.asarray(g["tY"][()]),
                float(g.attrs["tl"]),
                float(g.attrs["ds"]),
                int(g.attrs["branch"]),
                np.asarray(g["T"][()]) if "T" in g else None,
                int(g.attrs["attempts"]),
                rejected,
                turning,
            )

    def _write(
        self, phase: str, points: list[Point], rejected: int, turning: list[tuple[float, int]]
    ) -> tuple[h5py.File, h5py.Group]:
        f = self.store._open("a")
        top = f.require_group(self.key)
        if "settings" not in top.attrs:
            top.attrs["settings"] = json.dumps(self.settings, sort_keys=True)
        g = self._group(f, phase)
        if g is None:
            g = top.create_group(phase)
            K = points[0].Y.shape
            g.create_dataset("lam", (0,), maxshape=(None,), dtype="f8", chunks=(64,))
            g.create_dataset("branch", (0,), maxshape=(None,), dtype="i8", chunks=(64,))
            g.create_dataset("newton_iterations", (0,), maxshape=(None,), dtype="i8", chunks=(64,))
            g.create_dataset("Y", (0, *K), maxshape=(None, *K), dtype="f8", chunks=(1, *K))
            g.attrs["n_points"] = 0
        n = int(g.attrs["n_points"])
        if len(points) > n:
            for name in ("lam", "branch", "newton_iterations", "Y"):
                g[name].resize(len(points), axis=0)
            new = points[n:]
            g["lam"][n:] = [p.lam for p in new]
            g["branch"][n:] = [p.branch for p in new]
            g["newton_iterations"][n:] = [p.newton_iterations for p in new]
            g["Y"][n:] = np.stack([p.Y for p in new])
        if "turning_points" not in g:
            g.create_dataset("turning_points", (0, 2), maxshape=(None, 2), dtype="f8", chunks=(8, 2))
        g["turning_points"].resize(len(turning), axis=0)
        if turning:
            g["turning_points"][...] = np.array(turning, dtype="f8")
        g.attrs["steps_rejected"] = rejected
        return f, g

    def step(self, phase: str, state: ContinuationState) -> None:
        """Append the new points and replace the state of the next step."""
        f, g = self._write(phase, state.points, state.steps_rejected, state.turning_points)
        with f:
            for name, value in (("tY", state.tY), ("T", state.T)):
                if value is None:
                    continue
                if name in g:
                    g[name][...] = value
                else:
                    g.create_dataset(name, data=value)
            g.attrs.update(tl=state.tl, ds=state.ds, branch=state.branch, attempts=state.attempts)
            g.attrs["n_points"] = len(state.points)

    def finish(self, phase: str, result: ContinuationResult) -> None:
        """Keep the phase's result; the state of a next step is no longer needed."""
        f, g = self._write(phase, result.points, result.steps_rejected, result.turning_points)
        with f:
            for name in ("tY", "T"):
                if name in g:
                    del g[name]
            g.attrs["n_points"] = len(result.points)
            g.attrs["reason"] = result.reason
