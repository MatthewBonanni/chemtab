"""The "precomputed" source: flamelets read from files instead of solved.

Formats (source.format):

- "store": chemtab's flamelet store (<table>.flamelets.h5), one S-curve of the counterflow Z-space
  solver, read without solving;
- "flamemaster": FlameMaster's ASCII flamelet files, one per flamelet (a header of "key = value"
  lines with chi_st, then after "body" each variable's name on a line followed by its values,
  until "trailer");
- "cantera": solutions of Cantera's CounterflowDiffusionFlame saved with save() to HDF5, every
  entry of each file one flamelet, its chi_st computed as the counterflow_cantera source does;
- "csv": one flamelet per file, "# chi_st = ..." and optionally "# branch = ..." comment lines, then
  a header row "Z, T, <species>..." (or "Y_<species>") and one row per point;
- "hdf5": one flamelet per top-level group, with datasets Z, T and Y_<species>, and attributes chi_st
  and optionally branch.

Each flamelet is mapped onto the source's Z nodes (chemtab.states.onto_z). Branches not given are
inferred: the flamelets whose peak temperature stays below a quarter of the way from the streams to
the hottest flamelet's are extinguished; of the others, those hotter than the flamelet of the largest
chi_st are burning and the rest unstable. One burning flamelet, the one its neighbors bracket most
widely in peak temperature, is held out of the states and is the off-table check's.
"""

from __future__ import annotations

import glob
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, ClassVar

import cantera as ct
import h5py
import numpy as np
from numpy.typing import NDArray

from chemtab.config import ConfigError, Reader, count
from chemtab.mechanism import Stream, stream_states
from chemtab.solvers.counterflow_zspace import BURNING, EXTINGUISHED, UNSTABLE, z_grid
from chemtab.states import StateSet, Streams, onto_z

Array = NDArray[np.float64]

FORMATS = ("store", "flamemaster", "cantera", "csv", "hdf5")
BRANCHES = {"burning": BURNING, "unstable": UNSTABLE, "extinguished": EXTINGUISHED}


@dataclass(frozen=True)
class Flamelet:
    """One flamelet as read: Z, T and Y (K, n) on its own points, chi_st (1/s) and branch, or None."""

    Z: Array
    T: Array
    Y: Array
    chi_st: float
    branch: int | None
    where: str


@dataclass(frozen=True)
class PrecomputedSource:
    """Flamelets of one format read from files: path (a file, or a glob pattern of files, relative
    to the working directory); nodes: the Z nodes they are mapped onto (z_grid, clustered at Z_st)."""

    name: ClassVar[str] = "precomputed"
    stores: ClassVar[bool] = False
    any_pressure: ClassVar[bool] = False
    fuel: Stream
    oxidizer: Stream
    pressure: float
    format: str
    path: str
    nodes: int = 201
    _held_out: dict[str, Any] = field(default_factory=dict, init=False, compare=False, repr=False)

    @classmethod
    def parse(cls, section: Reader, fuel: Stream, oxidizer: Stream) -> PrecomputedSource:
        """The source from the [source] section of the input."""
        fmt = section.get("format", str)
        if fmt not in FORMATS:
            raise ConfigError(f"source.format must be one of {', '.join(map(repr, FORMATS))}, not {fmt!r}")
        return cls(
            fuel,
            oxidizer,
            section.number("pressure"),
            fmt,
            section.get("path", str),
            count(section, "nodes", 201, 11),
        )

    def describe(self) -> str:
        """What the source reads, for the command's output."""
        return f"{self.format} flamelets from {self.path}, mapped to {self.nodes} nodes in Z,"

    def files(self) -> list[Path]:
        """The files path names, sorted."""
        found = sorted(Path(p) for p in glob.glob(self.path))
        if not found:
            raise ConfigError(f"source.path {self.path!r} names no file")
        return found

    def read(self, gas: ct.Solution, mechanism_sha256: str) -> list[Flamelet]:
        """Every flamelet of the files, in the order read."""
        if self.format == "store":
            return self._store(gas, mechanism_sha256)
        readers = {"flamemaster": _flamemaster, "cantera": self._cantera, "csv": _csv, "hdf5": _hdf5}
        reader = readers[self.format]
        out: list[Flamelet] = []
        for file in self.files():
            out += reader(gas, file)
        return out

    def _store(self, gas: ct.Solution, mechanism_sha256: str) -> list[Flamelet]:
        from chemtab.sources.counterflow_zspace import SOLVER_VERSION, CounterflowZspaceSource
        from chemtab.store import FlameletStore

        [file] = self.files()
        with h5py.File(file, "r") as f:
            keys = [k for k in f if isinstance(f[k], h5py.Group)]
            settings = [json.loads(f[k].attrs["settings"]) for k in keys]
            finished = [
                all(p in f[k] and "reason" in f[k][p].attrs for p in ("upper", "lower")) for k in keys
            ]
        complete = [s for s, done in zip(settings, finished, strict=True) if done]
        if len(complete) != 1:
            raise ConfigError(f"{file} holds {len(complete)} finished S-curves; the source reads exactly one")
        s = complete[0]
        if s["mechanism_sha256"] != mechanism_sha256:
            raise ConfigError(
                f"{file} was solved with another mechanism (sha256 {s['mechanism_sha256'][:12]}...)"
            )
        if s.get("solver_version") != SOLVER_VERSION:
            raise ConfigError(
                f"{file} was solved by another version of the counterflow_zspace solver; "
                "solve it again with this one"
            )
        source = CounterflowZspaceSource(
            Stream(s["fuel"]["X"], s["fuel"]["T"]),
            Stream(s["oxidizer"]["X"], s["oxidizer"]["T"]),
            s["pressure"],
            self.nodes,
            s["chi_start"],
            s["past_extinction"],
            s["continuation"]["max_angle"],
            s["continuation"]["max_dT"],
        )
        problem = source.problem(gas)
        if source.settings(problem, mechanism_sha256) != s:
            raise ConfigError(
                f"{file}: its S-curve was solved on another Z grid or Cantera version; "
                "set source.nodes to its own"
            )
        FlameletStore(file)
        states = source.solve(gas, "", mechanism_sha256, file)
        return [
            Flamelet(states.nodes, T, Y.T, float(chi), int(b), f"{file} #{i}")
            for i, (T, Y, chi, b) in enumerate(
                zip(states.T, states.Y, states.labels["chi_st"], states.labels["branch"], strict=True)
            )
        ]

    def _cantera(self, gas: ct.Solution, file: Path) -> list[Flamelet]:
        from chemtab.sources.counterflow_cantera import CounterflowCanteraSource

        names = _cantera_entries(file)
        source = CounterflowCanteraSource(self.fuel, self.oxidizer, self.pressure)
        g = source.solution(gas)
        st = source.streams(g)
        out = []
        for name in names:
            f = ct.CounterflowDiffusionFlame(g, width=1.0)
            f.restore(str(file), name)
            Z = source.mixture_fraction(g, f, st)
            D = f.thermal_conductivity / (f.density * f.cp_mass)
            chi = 2.0 * D * np.gradient(Z, f.grid) ** 2
            order = np.argsort(Z)
            chi_st = float(np.interp(st.Z_st, Z[order], chi[order]))
            out.append(Flamelet(Z, np.asarray(f.T), np.asarray(f.Y), chi_st, None, f"{file}:{name}"))
        return out

    def solve(
        self, gas: ct.Solution, mechanism: str, mechanism_sha256: str, store: Path | None = None
    ) -> StateSet:
        """The flamelets on the Z nodes, labeled by chi_st and branch, but for the held-out one."""
        flamelets = self.read(gas, mechanism_sha256)
        if len(flamelets) < 3:
            raise ValueError(f"{self.path}: {len(flamelets)} flamelets; a table needs at least 3")
        streams = Streams(
            self.fuel, self.oxidizer, stream_states(gas, self.fuel, self.oxidizer, self.pressure)
        )
        nodes = z_grid(self.nodes, streams.Z_st)
        T = np.empty((len(flamelets), len(nodes)))
        Y = np.empty((len(flamelets), len(nodes), gas.n_species))
        for i, fl in enumerate(flamelets):
            T[i], Y[i] = onto_z(streams, fl.Z, fl.T, fl.Y, nodes)
        chi = np.array([fl.chi_st for fl in flamelets])
        branch = infer_branches(chi, T.max(axis=1), [fl.branch for fl in flamelets], streams)
        order = np.lexsort((chi, branch))
        states = StateSet(
            mechanism,
            self.pressure,
            "Z",
            nodes,
            T[order],
            Y[order],
            {"chi_st": chi[order], "branch": branch[order]},
            streams,
            {"source": self.name, "format": self.format, "path": self.path, "nodes": self.nodes},
        )
        held = hold_out(states)
        self._held_out["state"] = states.select(np.array([held]))
        return states.select(np.delete(np.arange(len(states)), held))

    def off_table(self, gas: ct.Solution, states: StateSet) -> StateSet:
        """The burning flamelet held out of the states."""
        if "state" not in self._held_out:
            raise ValueError("off_table needs the flamelets of this source's solve")
        held: StateSet = self._held_out["state"]
        return held


def infer_branches(chi: Array, T_max: Array, given: list[int | None], streams: Streams) -> NDArray[np.int64]:
    """Each flamelet's branch: as given, or inferred from peak temperatures (the module's rule)."""
    T_in = max(streams.fuel.T, streams.oxidizer.T)
    lit = T_in + 0.25 * (float(np.max(T_max)) - T_in)
    reacting = T_max > lit
    branch = np.where(reacting, BURNING, EXTINGUISHED)
    if reacting.any():
        ext = np.flatnonzero(reacting)[np.argmax(chi[reacting])]
        branch[reacting & (T_max < T_max[ext])] = UNSTABLE
    out = np.array([b if b is not None else inferred for b, inferred in zip(given, branch, strict=True)])
    return out.astype(np.int64)


def hold_out(states: StateSet) -> int:
    """The burning flamelet, neither end of the branch, whose neighbors in chi_st differ most in peak
    temperature."""
    burning = np.flatnonzero(states.labels["branch"] == BURNING)
    burning = burning[np.argsort(states.labels["chi_st"][burning])]
    if len(burning) < 3:
        raise ValueError("the off-table check needs at least 3 burning flamelets")
    peak = states.T[burning].max(axis=1)
    k = 1 + int(np.argmax(np.abs(peak[2:] - peak[:-2])))
    return int(burning[k])


def _species(gas: ct.Solution, names: list[str], values: list[Array], where: str) -> Array:
    """Mass fractions (K, n) over the mechanism's species from named columns; an unknown species with
    any nonzero value is an error, a missing one zero."""
    Y = np.zeros((gas.n_species, len(values[0]) if values else 0))
    for name, v in zip(names, values, strict=True):
        if name in gas.species_names:
            Y[gas.species_index(name)] = v
        elif np.any(np.asarray(v) != 0.0):
            raise ConfigError(f"{where}: species {name} is not in the mechanism")
    return Y


def _branch(value: Any, where: str) -> int | None:
    if value is None:
        return None
    text = value.decode() if isinstance(value, bytes) else str(value)
    if text.strip().lower() not in BRANCHES:
        raise ConfigError(f"{where}: branch {text!r} is not one of {', '.join(BRANCHES)}")
    return BRANCHES[text.strip().lower()]


def _flamemaster(gas: ct.Solution, file: Path) -> list[Flamelet]:
    header: dict[str, str] = {}
    columns: dict[str, list[float]] = {}
    name: str | None = None
    body = False
    for line in file.read_text().splitlines():
        text = line.strip()
        if not text:
            continue
        if not body:
            if text.lower() == "body":
                body = True
            elif "=" in text:
                key, value = text.split("=", 1)
                header[key.strip().lower()] = value.strip()
            continue
        if text.lower() == "trailer":
            break
        try:
            values = [float(v) for v in text.split()]
            columns[name or ""].extend(values)
        except (ValueError, KeyError):
            name = text.split()[0]
            columns[name] = []
    where = str(file)
    chi = header.get("chi_st") or header.get("chi_ref")
    if chi is None or "Z" not in columns:
        raise ConfigError(f"{where}: a FlameMaster file needs chi_st in its header and a Z column")
    T = columns.get("temperature") or columns.get("T")
    if T is None:
        raise ConfigError(f"{where}: no temperature column")
    names = [n.removeprefix("massfraction-") for n in columns if n.startswith("massfraction-")]
    Y = _species(gas, names, [np.array(columns[f"massfraction-{n}"]) for n in names], where)
    chi_st = float(re.split(r"[\s\[]", chi)[0])
    return [
        Flamelet(np.array(columns["Z"]), np.array(T), Y, chi_st, _branch(header.get("branch"), where), where)
    ]


def _csv(gas: ct.Solution, file: Path) -> list[Flamelet]:
    meta: dict[str, str] = {}
    lines = file.read_text().splitlines()
    rows = []
    for line in lines:
        if line.startswith("#"):
            if "=" in line:
                key, value = line[1:].split("=", 1)
                meta[key.strip().lower()] = value.strip()
        elif line.strip():
            rows.append([c.strip() for c in line.split(",")])
    where = str(file)
    if "chi_st" not in meta or not rows:
        raise ConfigError(f"{where}: a CSV flamelet needs a '# chi_st = ...' line and a header row")
    head, data = rows[0], np.array(rows[1:], dtype=float)
    if "Z" not in head or "T" not in head:
        raise ConfigError(f"{where}: the header row needs Z and T")
    names = [n.removeprefix("Y_") for n in head if n not in ("Z", "T")]
    cols = [data[:, head.index(n if n in head else f"Y_{n}")] for n in names]
    Y = _species(gas, names, cols, where)
    return [
        Flamelet(
            data[:, head.index("Z")],
            data[:, head.index("T")],
            Y,
            float(meta["chi_st"]),
            _branch(meta.get("branch"), where),
            where,
        )
    ]


def _hdf5(gas: ct.Solution, file: Path) -> list[Flamelet]:
    out = []
    with h5py.File(file, "r") as f:
        for key in f:
            g = f[key]
            where = f"{file}:{key}"
            if not isinstance(g, h5py.Group) or "Z" not in g or "T" not in g or "chi_st" not in g.attrs:
                raise ConfigError(
                    f"{where}: a flamelet group needs datasets Z and T and the attribute chi_st"
                )
            names = [n.removeprefix("Y_") for n in g if n.startswith("Y_")]
            Y = _species(gas, names, [g[f"Y_{n}"][()] for n in names], where)
            branch = _branch(g.attrs.get("branch"), where)
            out.append(Flamelet(g["Z"][()], g["T"][()], Y, float(g.attrs["chi_st"]), branch, where))
    return out


def _cantera_entries(file: Path) -> list[str]:
    """The names of the solutions saved in a Cantera HDF5 file."""
    with h5py.File(file, "r") as f:
        return [k for k in f if isinstance(f[k], h5py.Group)]
