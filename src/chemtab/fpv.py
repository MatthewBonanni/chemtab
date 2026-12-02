"""The fpv model: flamelets in Z (a StateSet) -> a table on (Z, SZ, LAMBDA) in Mallard's format.

The flamelets, closed by the mixing solution, are ordered by C_st = C(Z_st). Every field of every
flamelet is integrated over a beta PDF in Z at each node Z and normalized variance SZ of the table,
and each (Z, SZ) column is remapped from that label to LAMBDA between the column's least and largest
mean C.
Flamelets at several pressures (labeled P) give a leading axis P, logarithmic, on whose nodes the
tables share the other axes' nodes.
The report gives each field's interpolation error: the table's multilinear lookup against the
manifold at the midpoints between its nodes and at the flamelets along LAMBDA.
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import dataclass, replace
from functools import partial
from typing import Any

import cantera as ct
import numpy as np
from numpy.typing import NDArray

from chemtab.grids import Grid, split
from chemtab.manifold import UNITS, state_fields
from chemtab.pdf import beta_matrix
from chemtab.remap import Remapped, remap
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED, UNSTABLE
from chemtab.states import StateSet
from chemtab.table import Axis, Field, Provenance, Stream, Table

Array = NDArray[np.float64]


@dataclass(frozen=True)
class Report:
    """What the build did: the flamelets in the order of C_st with the source's labels (chi_st and
    branch for chemtab's flamelets, MIXING for the mixing solution), the flamelets dropped per (Z, SZ)
    column, and the table's interpolation error per field (interpolation_error). On a P axis, the
    flamelets of each pressure in turn, labeled P, and the dropped per (P, Z, SZ); with heat-loss
    levels, those of each level in turn, labeled heat_loss, and the dropped per (Z, SZ, H_NORM)."""

    C_st: Array
    labels: dict[str, Array]
    dropped: NDArray[np.int64]
    interpolation_error: dict[str, float]


@dataclass(frozen=True)
class Manifold:
    """What the table tabulates: every field of every flamelet, in label order, and their progress
    variable C, on the source's Z grid. evaluate() gives the table's values at any nodes."""

    Z: Array
    fields: dict[str, Array]
    C: Array

    def evaluate(self, Z: Array, SZ: Array, LAMBDA: Array) -> Remapped:
        """The bounds and fields at the nodes (Z, SZ, LAMBDA): beta-PDF means, then the remap."""
        names = list(self.fields)
        mean = integrate({"C": self.C, **self.fields}, self.Z, SZ, Z)
        return remap(mean.pop("C"), {n: mean[n] for n in names}, LAMBDA)


def integrate(
    fields: Mapping[str, Array], Z: Array, SZ: Array, means: Array | None = None
) -> dict[str, Array]:
    """Beta-PDF means of fields (n_flamelets, n_Z), piecewise linear on Z, at each mean (Z's nodes by
    default) and each SZ.

    Returns arrays (n_flamelets, n_means, n_SZ).
    """
    means = Z if means is None else means
    W = np.stack([beta_matrix(Z, means, float(s)) for s in SZ], axis=1).reshape(-1, len(Z))
    names = list(fields)
    stacked = np.stack([np.asarray(fields[n], dtype=float) for n in names])
    n_fl = stacked.shape[1]
    out = (stacked.reshape(-1, len(Z)) @ W.T).reshape(len(names), n_fl, len(means), len(SZ))
    return {n: out[k] for k, n in enumerate(names)}


def midpoints(x: Array) -> Array:
    """The nodes with the midpoint of every interval inserted: 2 n - 1 points."""
    out = np.empty(2 * len(x) - 1)
    out[::2] = x
    out[1::2] = 0.5 * (x[1:] + x[:-1])
    return out


AXES = ("Z", "SZ", "LAMBDA")
EXPONENTS = ("T_A", "A_GAMMA", "A_MU", "A_KAPPA_CP")


@dataclass(frozen=True)
class Errors:
    """A table's interpolation error: per field, the largest relative to the field's range (fields);
    per axis, in each of its intervals, the largest over the controlled fields of the error between
    nodes along that axis alone (intervals)."""

    fields: dict[str, float]
    intervals: dict[str, Array]

    def largest(self, controlled: Collection[str]) -> float:
        """The largest error of the controlled fields."""
        return max(e for name, e in self.fields.items() if name in controlled)


def interpolation_error(
    manifold: Manifold,
    axes: Mapping[str, Array],
    table: Remapped,
    controlled: Collection[str] = (),
    block: int = 8,
) -> Errors:
    """The error of the table on axes (Z, SZ, LAMBDA), multilinear, against the manifold at the
    midpoints of its intervals and, along LAMBDA, at the flamelets (_at_flamelets), relative to each
    field's range on the table's nodes.

    table holds the table's values at the nodes. The bounds C_MIN and C_MAX are interpolated on
    (Z, SZ), every other field on all three axes; the manifold is evaluated `block` Z intervals at a
    time. A field constant on the table has error 0.
    """
    Z, SZ, LAMBDA = (np.asarray(axes[a]) for a in AXES)
    coarse = {"C_MIN": table.C_MIN, "C_MAX": table.C_MAX, **table.fields}
    scale = {n: float(np.max(v) - np.min(v)) for n, v in coarse.items()}
    worst = dict.fromkeys(coarse, 0.0)
    intervals = {a: np.zeros(len(axes[a]) - 1) for a in AXES}
    SZ_fine, LAMBDA_fine = midpoints(SZ), midpoints(LAMBDA)
    for i0 in range(0, len(Z) - 1, block):
        i1 = min(i0 + block, len(Z) - 1)
        fine = manifold.evaluate(midpoints(Z[i0 : i1 + 1]), SZ_fine, LAMBDA_fine)
        for name, v in {"C_MIN": fine.C_MIN, "C_MAX": fine.C_MAX, **fine.fields}.items():
            interpolated = coarse[name][i0 : i1 + 1]
            for axis in range(v.ndim):
                interpolated = _refine(interpolated, axis)
            error = np.abs(interpolated - v)
            worst[name] = max(worst[name], float(np.max(error)))
            if name not in controlled or scale[name] == 0:
                continue
            error /= scale[name]
            for axis in range(v.ndim):
                along = error[
                    tuple(slice(1, None, 2) if k == axis else slice(None, None, 2) for k in range(v.ndim))
                ]
                per = np.moveaxis(along, axis, 0).reshape(along.shape[axis], -1).max(axis=1)
                target = intervals[AXES[axis]]
                if axis == 0:
                    target[i0:i1] = np.maximum(target[i0:i1], per)
                else:
                    np.maximum(target, per, out=target)
    flamelets = _at_flamelets(manifold, Z, SZ, LAMBDA, table)
    for name, (largest, along) in flamelets.items():
        worst[name] = max(worst[name], largest)
        if name in controlled and scale[name] > 0:
            np.maximum(intervals["LAMBDA"], along / scale[name], out=intervals["LAMBDA"])
    return Errors({n: worst[n] / scale[n] if scale[n] > 0 else 0.0 for n in coarse}, intervals)


def _at_flamelets(
    manifold: Manifold, Z: Array, SZ: Array, LAMBDA: Array, table: Remapped
) -> dict[str, tuple[float, Array]]:
    """Each field's largest error along LAMBDA at the table's (Z, SZ) nodes, at the flamelets the
    remap keeps, and per LAMBDA interval. The manifold is piecewise linear in C between them and the
    table piecewise linear between its LAMBDA nodes, so the largest error along LAMBDA is at one of
    them, however narrow the C range of neighboring flamelets, which midpoints can miss."""
    names = list(manifold.fields)
    mean = integrate({"C": manifold.C, **manifold.fields}, manifold.Z, SZ, Z)
    n_fl = manifold.C.shape[0]
    C = mean.pop("C").reshape(n_fl, -1)
    values = np.stack([mean[n].reshape(n_fl, -1) for n in names])
    tabulated = np.stack([table.fields[n].reshape(-1, len(LAMBDA)) for n in names])
    worst = np.zeros(len(names))
    per = np.zeros((len(names), len(LAMBDA) - 1))
    for j in range(C.shape[1]):
        c = C[:, j]
        keep = [0]
        for i in range(1, n_fl):
            if c[i] > c[keep[-1]]:
                keep.append(i)
        if len(keep) < 2:
            continue
        ck = c[keep]
        lam = (ck - ck[0]) / (ck[-1] - ck[0])
        k = np.clip(np.searchsorted(LAMBDA, lam, side="right") - 1, 0, len(LAMBDA) - 2)
        t = (lam - LAMBDA[k]) / (LAMBDA[k + 1] - LAMBDA[k])
        looked_up = tabulated[:, j, k] * (1.0 - t) + tabulated[:, j, k + 1] * t
        error = np.abs(looked_up - values[:, keep, j])
        worst = np.maximum(worst, error.max(axis=1))
        for m in range(len(names)):
            np.maximum.at(per[m], k, error[m])
    return {n: (float(worst[m]), per[m]) for m, n in enumerate(names)}


def measure(
    manifolds: Sequence[Manifold], axes: Mapping[str, Array], controlled: Collection[str]
) -> tuple[list[Remapped], Errors]:
    """The table of each manifold on axes, and their interpolation error: the largest over them."""
    tables = [m.evaluate(*(axes[a] for a in AXES)) for m in manifolds]
    each = [interpolation_error(m, axes, t, controlled) for m, t in zip(manifolds, tables, strict=True)]
    errors = Errors(
        {n: max(e.fields[n] for e in each) for n in each[0].fields},
        {a: np.asarray(np.max([e.intervals[a] for e in each], axis=0), dtype=float) for a in AXES},
    )
    return tables, errors


@dataclass(frozen=True)
class Placed:
    """Error-controlled axes: the nodes, each manifold's table on them, their error and the
    iterations."""

    axes: dict[str, Array]
    tables: list[Remapped]
    errors: Errors
    iterations: int


STALL = 4


def place(
    manifolds: Sequence[Manifold],
    Z_st: float,
    tolerance: float,
    controlled: Collection[str],
    fixed: Mapping[str, Array] | None = None,
    max_iterations: int = 30,
    log: Callable[[str], None] | None = None,
    start: Mapping[str, Array] | None = None,
) -> Placed:
    """Nodes for every axis not in fixed such that every controlled field's interpolation error is at
    most tolerance in every manifold (one per pressure, on the same Z nodes).

    Starts from Z piecewise uniform with half its intervals below 2 Z_st (at the nearest source
    nodes), SZ as (k / 8)^3 and LAMBDA uniform, or from the nodes start gives (a previous placement,
    its Z among the source's nodes). Each iteration measures, in each interval of each
    axis, the error between nodes along that axis alone, and splits each interval whose error exceeds
    a third of the tolerance into ceil(sqrt(error / (tolerance / 3))) equal ones, as the error of
    linear interpolation goes as the square of the spacing. New Z nodes are the source's nodes
    nearest to the split points, as the manifold is linear between them at S_Z = 0.

    Stops when the largest error is within tolerance, or when every placed axis is done: its own
    error within a third of the tolerance, or Z with no source node inside the intervals to split.
    Then the rest of the error is the fixed axes' or the source's. Also stops when STALL iterations
    have not lowered the largest error by a tenth, or at once when an iteration leaves it unchanged:
    refining cannot remove a jump, where the remap drops a flamelet in a column and keeps it in the
    next.
    """
    fixed = dict(fixed or {})
    free = [a for a in AXES if a not in fixed]
    source_Z = manifolds[0].Z
    initial = {
        "Z": Grid("piecewise", 17, {"break": min(2.0 * Z_st, 0.5), "fraction": 0.5}).nodes(),
        "SZ": Grid("power", 9, {"exponent": 3.0}).nodes(),
        "LAMBDA": Grid("uniform", 17).nodes(),
    }
    if "Z" not in fixed:
        initial["Z"] = source_Z[np.unique(np.abs(initial["Z"][:, None] - source_Z[None, :]).argmin(axis=1))]
    initial.update(start or {})
    axes = {a: np.asarray(fixed.get(a, initial[a]), dtype=float) for a in AXES}
    saturated = False
    history: list[float] = []
    for iteration in range(1, max_iterations + 1):
        tables, errors = measure(manifolds, axes, controlled)
        if log is not None:
            worst = max(controlled, key=lambda n: errors.fields[n])
            sizes = ", ".join(f"{a} {len(axes[a])}" for a in AXES)
            log(f"grid {iteration}: {sizes} nodes, largest error {errors.fields[worst]:.2g} ({worst})")
        todo = [
            a for a in free if np.max(errors.intervals[a]) > tolerance / 3.0 and not (a == "Z" and saturated)
        ]
        largest = errors.largest(controlled)
        met = largest <= tolerance
        history.append(largest)
        unchanged = len(history) > 1 and abs(largest - history[-2]) <= 1e-3 * largest
        stalled = unchanged or len(history) > STALL and largest > 0.9 * history[-1 - STALL]
        if met or not todo or stalled:
            if not met and log is not None:
                if stalled:
                    log(f"the error stalls at {largest:.2g}: a jump of the remap that refining cannot remove")
                elif saturated:
                    log("Z errs most between neighboring flamelet nodes; more source.nodes refine it")
            return Placed(axes, tables, errors, iteration)
        for a in todo:
            ratio = errors.intervals[a] / (tolerance / 3.0)
            parts = np.where(ratio > 1.0, np.ceil(np.sqrt(ratio)), 1.0).astype(np.int64)
            if a == "Z":
                nodes = _split_on(axes["Z"], parts, source_Z)
                saturated = len(nodes) == len(axes["Z"])
            else:
                nodes = split(axes[a], parts)
            axes[a] = nodes
    raise ValueError(
        f"the interpolation error is {errors.largest(controlled):.3g} after {max_iterations} iterations, "
        f"above the tolerance {tolerance:g}"
    )


def _split_on(x: Array, parts: NDArray[np.int64], source: Array) -> Array:
    """split(x, parts), each new node moved to the nearest source node inside its interval; an
    interval to split with source nodes inside gains at least one."""
    out = [x[:1]]
    for i, k in enumerate(parts):
        inside = source[(source > x[i]) & (source < x[i + 1])]
        if k > 1 and len(inside):
            targets = np.linspace(x[i], x[i + 1], int(k) + 1)[1:-1]
            out.append(np.unique(inside[np.abs(targets[:, None] - inside[None, :]).argmin(axis=1)]))
        out.append(x[i + 1 : i + 2])
    return np.concatenate(out)


def _refine(v: Array, axis: int) -> Array:
    v = np.moveaxis(v, axis, 0)
    out = np.empty((2 * v.shape[0] - 1, *v.shape[1:]))
    out[::2] = v
    out[1::2] = 0.5 * (v[1:] + v[:-1])
    return np.moveaxis(out, 0, axis)


MIXING = -1


def with_mixing(gas: ct.Solution, states: StateSet) -> StateSet:
    """The states and the mixing solution, the streams mixed without reacting (Y and h linear in Z),
    labeled branch MIXING and chi_st 0, which closes the table at the least C."""
    if states.coordinate != "Z" or states.streams is None:
        raise ValueError("the fpv model needs flamelets in Z with their streams")
    st, Z = states.streams.states, states.nodes
    Y = (1.0 - Z)[:, None] * st.Y_oxidizer + Z[:, None] * st.Y_fuel
    h = (1.0 - Z) * st.h_oxidizer + Z * st.h_fuel
    T = np.empty(len(Z))
    for j in range(len(Z)):
        gas.HPY = h[j], states.pressure, Y[j]
        T[j] = gas.T
    labels = {"chi_st": 0.0, "branch": MIXING}
    return replace(
        states,
        T=np.vstack([states.T, T[None]]),
        Y=np.concatenate([states.Y, Y[None]]),
        labels={k: np.append(v, labels.get(k, 0)).astype(v.dtype) for k, v in states.labels.items()},
    )


def _field(name: str, table: Remapped) -> Array:
    return table.fields[name]


def _stream(gas: ct.Solution, Y: Array, T: float) -> Stream:
    return Stream(T, {gas.species_names[k]: float(y) for k, y in enumerate(Y) if y > 0.0})


def coverage(states: StateSet, adiabatic: bool = True) -> list[str]:
    """What the fpv model misses in states labeled by chi_st and branch: a burning branch of at least
    2 flamelets, and, when adiabatic, an unstable one and an extinguished one from the lower end of
    the burning branch, or from the ignition turning point where the unstable branch ends above it,
    to past its upper end (with a heat loss neither need exist, nor past the cusp, where the S-curve
    is monotonic and every flamelet burns)."""
    chi, branch = states.labels["chi_st"], states.labels["branch"]
    missing = []
    burning, unstable, lower = (chi[branch == b] for b in (BURNING, UNSTABLE, EXTINGUISHED))
    if len(burning) < 2:
        missing.append(f"{len(burning)} burning flamelets, not at least 2")
    if not adiabatic or (len(unstable) == 0 and len(lower) == 0):
        return missing
    if len(unstable) == 0:
        missing.append("no unstable flamelet")
        return missing
    start = max(burning.min(), unstable.min()) if len(burning) else unstable.min()
    short = len(lower) == 0 or lower.min() > start * 1.01 or lower.max() < burning.max()
    if len(burning) and short:
        span = f"{lower.min():.4g} to {lower.max():.4g}" if len(lower) else "none"
        missing.append(
            f"the extinguished branch spans chi_st {span} 1/s, not {start:.4g} to {burning.max():.4g} 1/s"
        )
    return missing


def ignition(states: StateSet) -> float | None:
    """chi_st (1/s) of the ignition turning point of an adiabatic S-curve when it lies above the
    burning branch's lower end, where the extinguished branch then starts; None otherwise."""
    chi, branch = states.labels["chi_st"], states.labels["branch"]
    burning, lower = chi[branch == BURNING], chi[branch == EXTINGUISHED]
    if len(lower) == 0 or len(burning) == 0 or lower.min() <= burning.min() * (1 + 1e-9):
        return None
    return float(lower.min())


def enthalpy(gas: ct.Solution, states: StateSet) -> Array:
    """The specific enthalpy (J/kg) of every state at every node: (n, n_points)."""
    h = np.empty(states.T.shape)
    for i in range(len(states)):
        for j in range(len(states.nodes)):
            gas.TPY = states.T[i, j], states.pressure, states.Y[i, j]
            h[i, j] = gas.enthalpy_mass
    return h


def labeled_by_C(states: StateSet, C: Array) -> NDArray[np.int64]:
    """The indices of a heat-loss level's states whose progress variable C (n, n_points) labels them:
    the burning branch, and the unstable branch from extinction down to the last flamelet whose C is
    nowhere above that of the one before it, in order of C at Z_st. Below, with no extinguished branch
    to reach low C, C turns up at some nodes while it falls at others, and the remap would keep and
    drop those flamelets from column to column: a jump no grid resolves."""
    Z_st = states.streams.Z_st if states.streams is not None else 0.5
    at = np.array([np.interp(Z_st, states.nodes, c) for c in C])
    burning = np.flatnonzero(states.labels["branch"] == BURNING)
    unstable = np.flatnonzero(states.labels["branch"] == UNSTABLE)
    previous = burning[np.argmin(at[burning])]
    kept = list(burning)
    for i in unstable[np.argsort(-at[unstable], kind="stable")]:
        if np.any(C[i, 1:-1] > C[previous, 1:-1]):
            break
        kept.append(i)
        previous = i
    return np.sort(np.asarray(kept, dtype=np.int64))


def _level_enthalpy(gas: ct.Solution, states: StateSet) -> Array:
    """The enthalpy profile h(Z) all of a heat-loss level's states share."""
    h = enthalpy(gas, states)
    spread = float(np.max(np.abs(h - h[0])))
    if spread > 1e-6 * float(np.max(np.abs(h[0])) + 1.0):
        raise ValueError(f"the states of one heat-loss level differ in enthalpy by {spread:.3g} J/kg")
    return np.asarray(h[0])


def build(
    gas: ct.Solution,
    states: StateSet,
    progress_weights: Mapping[str, float],
    species: Sequence[str],
    provenance: Provenance,
    *,
    grids: Mapping[str, Grid] | None = None,
    tolerance: float = 1e-2,
    controlled: Collection[str] | None = None,
    log: Callable[[str], None] | None = None,
    start: Mapping[str, Array] | None = None,
) -> tuple[Table, Report]:
    """The fpv / saghafian2015 table of flamelets in Z; the progress variable's species join the
    species block. States labeled by heat_loss give the fpv-h table, with the axis H_NORM between
    SZ and LAMBDA: each level's enthalpy H normalized by the adiabatic one's (H_MAX) and the deepest
    one's (H_MIN), its states only those that hold its enthalpy.

    Each axis in grids takes its nodes from it; the others are placed by place() so that the
    interpolation error of every controlled field (by default every field but the exponents T_A and
    A_*) is at most tolerance, starting from start's nodes when given (a previous placement).
    """
    heated = "heat_loss" in states.labels
    pressures = states.pressures()
    groups = [(p, f, g) for p, at_p in pressures for f, g in at_p.split("heat_loss")]
    for p, f, group in groups:
        missing = coverage(group, adiabatic=not heated or f == 0.0)
        if missing:
            at = ", ".join(
                ([f"{p:g} Pa"] if len(pressures) > 1 else []) + ([f"heat loss {f:g}"] if heated else [])
            )
            raise ValueError(
                f"the fpv model needs more flamelets{' at ' + at if at else ''}: " + "; ".join(missing)
            )
    if heated and not any(f == 0.0 for _, f, _ in groups):
        raise ValueError("the fpv-h model needs the adiabatic level, heat loss 0")
    block = list(species) + [s for s in progress_weights if s not in species]
    streams = states.streams
    if streams is None:
        raise ValueError("the fpv model needs flamelets in Z with their streams")
    Z_st = streams.Z_st
    manifolds, C_st, labels, profiles = [], [], [], []
    for p, f, group in groups:
        if heated:
            profiles.append(_level_enthalpy(gas, group))
        if not heated or f == 0.0:
            group = with_mixing(gas, group)
        else:
            kept = labeled_by_C(group, group.progress(gas, progress_weights))
            if log is not None and len(kept) < len(group):
                chi = group.labels["chi_st"][kept][group.labels["branch"][kept] == UNSTABLE]
                below = f" below chi_st = {chi.min():.4g} 1/s" if len(chi) else ""
                left = len(group) - len(kept)
                log(f"heat loss {f:g}: {left} unstable flamelets{below} are not labeled by C")
            group = group.select(kept)
        C = group.progress(gas, progress_weights)
        C_lab = np.array([np.interp(Z_st, group.nodes, c) for c in C])
        order = np.argsort(C_lab, kind="stable")
        group = group.select(order)
        flat = state_fields(gas, group.T, group.Y, p, progress_weights, block)
        manifolds.append(Manifold(group.nodes, flat, C[order]))
        C_st.append(C_lab[order])
        lab = dict(group.labels)
        if len(pressures) > 1:
            lab["P"] = np.full(len(group), p)
        if heated:
            lab["heat_loss"] = np.full(len(group), f)
        labels.append(lab)
    grids = dict(grids or {})
    if controlled is None:
        controlled = ["C_MIN", "C_MAX"] + [n for n in manifolds[0].fields if n not in EXPONENTS]
    fixed = {a: g.nodes() for a, g in grids.items()}
    if len(fixed) == len(AXES):
        placed = Placed(fixed, *measure(manifolds, fixed, controlled), 0)
    else:
        placed = place(manifolds, Z_st, tolerance, controlled, fixed, log=log, start=start)
    Z, SZ, LAMBDA = (placed.axes[a] for a in AXES)
    lead: tuple[str, ...] = ("P",) if len(pressures) > 1 else ()
    n_P, n_H = len(pressures), len(groups) // len(pressures)

    def stacked(values: Callable[[Remapped], NDArray[Any]]) -> NDArray[Any]:
        """Each group's values on (Z, SZ[, LAMBDA]) as the table's: (P,) Z, SZ, (H_NORM,) ..., with
        H_NORM from the deepest level up."""
        v = np.stack([values(t) for t in placed.tables])
        v = v.reshape(n_P, n_H, *v.shape[1:])[:, ::-1]
        v = np.moveaxis(v, 1, 3) if heated else v[:, 0]
        return v if lead else v[0]

    def grid(a: str) -> dict[str, Any]:
        if a in grids:
            return {"grid": grids[a].kind, "grid_parameters": dict(grids[a].parameters)}
        return {"grid": "error-controlled", "grid_parameters": {"tolerance": tolerance}}

    middle: tuple[str, ...] = ("H_NORM",) if heated else ()
    fields = {
        "C_MIN": Field(stacked(lambda t: t.C_MIN), (*lead, "Z", "SZ", *middle), "1"),
        "C_MAX": Field(stacked(lambda t: t.C_MAX), (*lead, "Z", "SZ", *middle), "1"),
    }
    axes = {"P": Axis(np.array([p for p, _ in pressures]), "Pa", "P", "log")} if lead else {}
    axes["Z"] = Axis(Z, "1", "Z", "identity", **grid("Z"))
    axes["SZ"] = Axis(SZ, "1", "ZVAR", "normalized-variance", of="Z", **grid("SZ"))
    if heated:
        H = integrate({"H": np.array(profiles)}, states.nodes, SZ, Z)["H"].reshape(n_P, n_H, len(Z), len(SZ))
        H_MAX, H_MIN = H[:, 0], H[:, -1]
        span = H_MAX - H_MIN
        resolved = span > 1e-9 * np.abs(H_MAX).max()
        norm = (H[:, ::-1] - H_MIN[:, None]) / np.where(resolved, span, 1.0)[:, None]
        nodes = np.array([np.median(norm[:, k][:, resolved[0]]) for k in range(n_H)])
        deviation = max(float(np.max(np.abs(norm[:, k][:, resolved[0]] - nodes[k]))) for k in range(n_H))
        if deviation > 1e-6:
            raise ValueError(
                f"the heat-loss levels' normalized enthalpy varies by {deviation:.3g} over (Z, SZ)"
            )
        nodes[0], nodes[-1] = 0.0, 1.0
        axes["H_NORM"] = Axis(nodes, "1", "H", "bounds")
        fields["H_MIN"] = Field(H_MIN if lead else H_MIN[0], (*lead, "Z", "SZ"), "J kg-1")
        fields["H_MAX"] = Field(H_MAX if lead else H_MAX[0], (*lead, "Z", "SZ"), "J kg-1")
    axes["LAMBDA"] = Axis(LAMBDA, "1", "C", "bounds", **grid("LAMBDA"))
    for name in placed.tables[0].fields:
        fields[name] = Field(
            stacked(partial(_field, name)), (*lead, "Z", "SZ", *middle, "LAMBDA"), UNITS.get(name, "1")
        )
    table = Table(
        model="fpv-h" if heated else "fpv",
        thermodynamics="saghafian2015",
        axes=axes,
        fields=fields,
        species=block,
        pressure=None if lead else states.pressure,
        transport=states.transport,
        stoichiometric_mixture_fraction=Z_st,
        progress_variable=dict(progress_weights),
        streams={
            "fuel": _stream(gas, streams.states.Y_fuel, streams.fuel.T),
            "oxidizer": _stream(gas, streams.states.Y_oxidizer, streams.oxidizer.T),
        },
        provenance=provenance,
        pdf={"Z": "beta", "SZ": "none", **({"H_NORM": "delta"} if heated else {}), "LAMBDA": "delta"},
    )
    report = Report(
        np.concatenate(C_st),
        {k: np.concatenate([lab[k] for lab in labels]) for k in labels[0]},
        stacked(lambda t: t.dropped),
        placed.errors.fields,
    )
    return table, report
