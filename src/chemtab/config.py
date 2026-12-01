"""The TOML input: every key is read through Reader, which records it, so an unused key is an error."""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover
    import tomli as tomllib

from chemtab.grids import PARAMETERS
from chemtab.mechanism import Stream


class ConfigError(ValueError):
    """An input file that chemtab cannot use, with the key and the reason."""


class Reader:
    """A TOML table whose reads are recorded; unused() lists the keys never read."""

    def __init__(self, data: dict[str, Any], where: str = ""):
        self.data, self.where, self.read = data, where, set[str]()
        self.children: list[Reader] = []

    def _key(self, key: str) -> str:
        return f"{self.where}.{key}" if self.where else key

    def has(self, key: str) -> bool:
        """Whether the key is present (not counted as a read)."""
        return key in self.data

    def get(self, key: str, kind: type | tuple[type, ...], default: Any = ...) -> Any:
        """The value of key, of the given type; required when no default is given."""
        if key not in self.data:
            if default is ...:
                raise ConfigError(f"{self._key(key)} is required")
            return default
        self.read.add(key)
        value = self.data[key]
        if kind is float and isinstance(value, int) and not isinstance(value, bool):
            value = float(value)
        kinds = kind if isinstance(kind, tuple) else (kind,)
        if not isinstance(value, kind) or isinstance(value, bool) and bool not in kinds:
            names = " or ".join(k.__name__ for k in kinds)
            raise ConfigError(f"{self._key(key)} must be a {names}, not {value!r}")
        return value

    def number(self, key: str, default: Any = ..., *, positive: bool = True) -> float:
        """A number, positive unless told otherwise."""
        value = float(self.get(key, float, default))
        if positive and not value > 0:
            raise ConfigError(f"{self._key(key)} must be positive, not {value}")
        return value

    def composition(self, key: str, default: Any = ...) -> dict[str, float] | None:
        """A table of species names to non-negative numbers."""
        table = self.get(key, dict, default)
        if table is None:
            return None
        out = {}
        for name, value in table.items():
            if isinstance(value, bool) or not isinstance(value, (int, float)) or value < 0:
                raise ConfigError(f"{self._key(key)}.{name} must be a non-negative number")
            out[name] = float(value)
        return out

    def section(self, key: str, required: bool = True) -> Reader:
        """A sub-table; an empty one when optional and absent."""
        data = self.get(key, dict) if required or key in self.data else {}
        child = Reader(data, self._key(key))
        self.children.append(child)
        return child

    def unused(self) -> list[str]:
        """Every key present in this table or its sub-tables and never read."""
        out = [self._key(k) for k in self.data if k not in self.read]
        for child in self.children:
            out += child.unused()
        return out


@dataclass(frozen=True)
class GridInput:
    """An axis' fixed grid as given: kind, node count and the parameters given (the others default)."""

    kind: str
    nodes: int
    parameters: dict[str, float] = field(default_factory=dict)


AXES = ("Z", "SZ", "LAMBDA")
DEFAULT_KINDS = {"Z": "piecewise", "SZ": "power", "LAMBDA": "uniform"}


@dataclass(frozen=True)
class Config:
    """An FPV table's input: mechanism, streams, pressure, progress variable, flamelets and table options.

    store: the flamelet store's path, True for the default next to the table, or False for none.
    grids: the axes with fixed grids; the others are placed to meet tolerance.
    """

    mechanism: str
    fuel: Stream
    oxidizer: Stream
    pressure: float
    output: str
    progress_variable: dict[str, float] | None = None
    species: list[str] | str = field(default_factory=list)
    precision: str = "float64"
    tolerance: float = 1e-2
    grids: dict[str, GridInput] = field(default_factory=dict)
    n_Z: int = 201
    chi_start: float = 0.01
    past_extinction: float = 3.0
    max_angle: float = 0.1
    max_dT: float = 50.0
    store: str | bool = True
    text: str = ""


def _count(reader: Reader, key: str, default: Any, least: int) -> int:
    n = reader.get(key, int, default)
    if n < least:
        raise ConfigError(f"{reader._key(key)} must be at least {least}, not {n}")
    return int(n)


def _stream(reader: Reader) -> Stream:
    X = reader.composition("X")
    if not X or sum(X.values()) <= 0:
        raise ConfigError(f"{reader.where}.X must name at least one species")
    return Stream(X, reader.number("T"))


def parse(text: str) -> Config:
    """A Config from TOML text; raises ConfigError on a missing, mistyped or unused key."""
    try:
        root = Reader(tomllib.loads(text))
    except tomllib.TOMLDecodeError as e:
        raise ConfigError(f"not valid TOML: {e}") from e
    mech = root.section("mechanism")
    streams = root.section("streams")
    model = root.section("model")
    table = root.section("table")
    flamelets = root.section("flamelets", required=False)
    model_type = model.get("type", str, "fpv")
    if model_type != "fpv":
        raise ConfigError(f"model.type {model_type!r} is not supported; supported: 'fpv'")
    species = table.get("species", (list, str), [])
    if isinstance(species, str) and species != "all":
        raise ConfigError('table.species must be a list of species names or "all"')
    if isinstance(species, list) and not all(isinstance(s, str) for s in species):
        raise ConfigError('table.species must be a list of species names or "all"')
    precision = table.get("precision", str, "float64")
    if precision not in ("float64", "float32"):
        raise ConfigError(f'table.precision must be "float64" or "float32", not {precision!r}')
    grids = {}
    grid_section = table.section("grids", required=False)
    for axis in list(grid_section.data):
        if axis not in AXES:
            continue
        g = grid_section.section(axis)
        kind = g.get("kind", str, DEFAULT_KINDS[axis])
        if kind not in PARAMETERS:
            raise ConfigError(f"table.grids.{axis}.kind must be one of {', '.join(PARAMETERS)}, not {kind!r}")
        params = {k: g.number(k, positive=False) for k in list(g.data) if k not in ("kind", "nodes")}
        unknown = [k for k in params if k not in PARAMETERS[kind]]
        if unknown:
            raise ConfigError(
                f"table.grids.{axis}: a {kind} grid takes {list(PARAMETERS[kind])}, not {unknown}"
            )
        grids[axis] = GridInput(kind, _count(g, "nodes", ..., 2), params)
    config = Config(
        mechanism=mech.get("file", str),
        fuel=_stream(streams.section("fuel")),
        oxidizer=_stream(streams.section("oxidizer")),
        pressure=model.number("pressure"),
        output=table.get("output", str),
        progress_variable=model.composition("progress_variable", None),
        species=species,
        precision=precision,
        tolerance=table.number("tolerance", 1e-2),
        grids=grids,
        n_Z=_count(flamelets, "nodes", 201, 11),
        chi_start=flamelets.number("chi_start", 0.01),
        past_extinction=flamelets.number("past_extinction", 3.0),
        max_angle=flamelets.number("max_angle", 0.1),
        max_dT=flamelets.number("max_dT", 50.0),
        store=flamelets.get("store", (bool, str), True),
        text=text,
    )
    if config.past_extinction <= 1.0:
        raise ConfigError("flamelets.past_extinction must exceed 1")
    unused = root.unused()
    if unused:
        raise ConfigError(f"unknown keys: {', '.join(unused)}")
    return config


def load(path: str | Path) -> Config:
    """A Config from a TOML file."""
    return parse(Path(path).read_text())


PRESETS = {
    "h2-air": """# chemtab: an FPV table of a diluted hydrogen flame in air
[mechanism]
file = "h2o2.yaml"                  # any Cantera mechanism; bundled names resolve

[streams.fuel]
X = { H2 = 0.5, N2 = 0.5 }          # mole fractions
T = 300.0                           # K

[streams.oxidizer]
X = { O2 = 0.21, N2 = 0.79 }
T = 300.0

[model]
type = "fpv"
pressure = 101325.0                 # Pa
progress_variable = { H2O = 1.0 }   # mass-fraction weights; default from the fuel's elements

[table]
output = "h2_fpv.h5"
species = ["OH", "H2O"]             # mass fractions stored for output, or "all"
tolerance = 1e-2                    # largest interpolation error of the fields, relative to their range
""",
    "ch4-air": """# chemtab: an FPV table of a methane flame in air, with FFCM-2
[mechanism]
file = "ffcm2.yaml"                 # bundled with chemtab

[streams.fuel]
X = { CH4 = 1.0 }                   # mole fractions
T = 300.0                           # K

[streams.oxidizer]
X = { O2 = 0.21, N2 = 0.79 }
T = 300.0

[model]
type = "fpv"
pressure = 101325.0                 # Pa
progress_variable = { CO2 = 1.0, CO = 1.0, H2O = 1.0, H2 = 1.0 }

[table]
output = "ch4_fpv.h5"
species = ["OH", "CO", "CO2", "H2O"]
tolerance = 1e-2                    # largest interpolation error of the fields, relative to their range
""",
}
