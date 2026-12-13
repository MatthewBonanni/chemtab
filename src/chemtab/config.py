"""The TOML input: every key is read through Reader, which records it, so an unused key is an error."""

from __future__ import annotations

import sys
from dataclasses import dataclass, field, replace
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
    """A table's input: mechanism, streams, the source, and the table's model and options.

    source: the parsed [source] section, an instance of the source class its type names
    (chemtab.sources.SOURCES). store: the source's store path, True for the default next to the
    table, or False for none. grids: the axes with fixed grids; the others are placed to meet
    tolerance. memory_limit: the largest estimated memory of the build (GiB), which bounds the
    placed grid; None for half the memory available when the build starts (system.memory_budget).
    monotone_progress: whether the fpv model adjusts C to rise along the S-curve in each
    (Z, SZ) column where it folds back (remap.plan); off, it orders each column by C instead.
    """

    mechanism: str
    fuel: Stream
    oxidizer: Stream
    source: Any
    output: str
    model: str = "fpv"
    progress_variable: dict[str, float] | None = None
    species: list[str] | str = field(default_factory=list)
    precision: str = "float64"
    tolerance: float = 1e-2
    memory_limit: float | None = None
    monotone_progress: bool = True
    grids: dict[str, GridInput] = field(default_factory=dict)
    pressures: tuple[float, ...] | None = None
    store: str | bool = True
    text: str = ""


def count(reader: Reader, key: str, default: Any, least: int) -> int:
    """The integer at key, default when it is absent; raises ConfigError below least."""
    n = reader.get(key, int, default)
    if n < least:
        raise ConfigError(f"{reader._key(key)} must be at least {least}, not {n}")
    return int(n)


def _stream(reader: Reader) -> Stream:
    X = reader.composition("X")
    if not X or sum(X.values()) <= 0:
        raise ConfigError(f"{reader.where}.X must name at least one species")
    return Stream(X, reader.number("T"))


HEAT_LOSS = (0.0, 0.1, 0.2, 0.3, 0.4)
"""The heat-loss levels of the fpv-h model when source.heat_loss does not give them."""


def heat_loss_levels(source: Reader) -> tuple[float, ...] | None:
    """The levels source.heat_loss lists: fractions of the adiabatic equilibrium's sensible enthalpy,
    from 0, increasing, below 1; None when absent."""
    values = source.get("heat_loss", list, None)
    if values is None:
        return None
    numbers = all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in values)
    ok = numbers and len(values) >= 2 and values[0] == 0 and values[-1] < 1
    if not ok or not all(a < b for a, b in zip(values, values[1:], strict=False)):
        raise ConfigError("source.heat_loss must be at least 2 increasing numbers from 0, below 1")
    return tuple(float(v) for v in values)


def _pressures(source: Reader) -> tuple[float, ...] | None:
    """The pressures source.pressure lists, after which the source reads the first; None for one."""
    if not isinstance(source.data.get("pressure"), list):
        return None
    values = source.get("pressure", list)
    numbers = all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in values)
    if len(values) < 2 or not numbers or not all(0 < a < b for a, b in zip(values, values[1:], strict=False)):
        raise ConfigError("source.pressure must be a number or at least 2 increasing positive numbers")
    source.data = {**source.data, "pressure": float(values[0])}
    return tuple(float(v) for v in values)


def parse(text: str) -> Config:
    """A Config from TOML text; raises ConfigError on a missing, mistyped or unused key."""
    try:
        root = Reader(tomllib.loads(text))
    except tomllib.TOMLDecodeError as e:
        raise ConfigError(f"not valid TOML: {e}") from e
    from chemtab.models import MODELS
    from chemtab.sources import SOURCES

    mech = root.section("mechanism")
    streams = root.section("streams")
    source = root.section("source")
    table = root.section("table")
    fuel, oxidizer = _stream(streams.section("fuel")), _stream(streams.section("oxidizer"))
    pressures = _pressures(source)
    source_type = source.get("type", str, "counterflow_zspace")
    if source_type not in SOURCES:
        raise ConfigError(f"source.type {source_type!r} is not one of {', '.join(map(repr, SOURCES))}")
    model = table.get("model", str, "fpv")
    if pressures is not None and not SOURCES[source_type].any_pressure:
        raise ConfigError(f"source.pressure: a {source_type} source takes one pressure")
    if model not in MODELS:
        raise ConfigError(f"table.model {model!r} is not one of {', '.join(map(repr, MODELS))}")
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
        grids[axis] = GridInput(kind, count(g, "nodes", ..., 2), params)
    config = Config(
        mechanism=mech.get("file", str),
        fuel=fuel,
        oxidizer=oxidizer,
        source=SOURCES[source_type].parse(source, fuel, oxidizer),
        output=table.get("output", str),
        model=model,
        progress_variable=table.composition("progress_variable", None),
        species=species,
        precision=precision,
        tolerance=table.number("tolerance", 1e-2),
        memory_limit=table.number("memory_limit") if table.has("memory_limit") else None,
        monotone_progress=table.get("monotone_progress", bool, True),
        grids=grids,
        pressures=pressures,
        store=source.get("store", (bool, str), True),
        text=text,
    )
    if getattr(SOURCES[source_type], "premixed", False) != (model == "fpi"):
        raise ConfigError(
            f"table.model {model!r} does not take a {source_type} source: "
            'the fpi model takes premixed flames (source.type = "premixed_cantera"), and only it does'
        )
    if model == "fpv-h":
        if not getattr(SOURCES[source_type], "heat_losses", False):
            raise ConfigError(f'table.model "fpv-h": a {source_type} source has no heat loss')
        if config.source.heat_loss is None:
            config = replace(config, source=replace(config.source, heat_loss=HEAT_LOSS))
    elif getattr(config.source, "heat_loss", None) is not None:
        raise ConfigError('source.heat_loss needs table.model = "fpv-h"')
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

[source]
type = "counterflow_zspace"         # steady flamelets in mixture-fraction space
pressure = 101325.0                 # Pa

[table]
model = "fpv"
progress_variable = { H2O = 1.0 }   # mass-fraction weights; default from the fuel's elements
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

[source]
type = "counterflow_zspace"         # steady flamelets in mixture-fraction space
pressure = 101325.0                 # Pa

[table]
model = "fpv"
progress_variable = { CO2 = 1.0, CO = 1.0, H2O = 1.0, H2 = 1.0 }
output = "ch4_fpv.h5"
species = ["OH", "CO", "CO2", "H2O"]
tolerance = 1e-2                    # largest interpolation error of the fields, relative to their range
""",
    "ch4-air-fpi": """# chemtab: an FPI table of premixed methane-air flames, with FFCM-2
[mechanism]
file = "ffcm2.yaml"                 # bundled with chemtab

[streams.fuel]
X = { CH4 = 1.0 }                   # mole fractions
T = 300.0                           # K

[streams.oxidizer]
X = { O2 = 0.21, N2 = 0.79 }
T = 300.0

[source]
type = "premixed_cantera"           # free premixed flames over the equivalence ratio
pressure = 101325.0                 # Pa

[table]
model = "fpi"
progress_variable = { CO2 = 1.0, CO = 1.0, H2O = 1.0, H2 = 1.0 }
output = "ch4_fpi.h5"
species = ["OH", "CO", "CO2", "H2O"]
tolerance = 1e-2                    # largest interpolation error of the fields, relative to their range
""",
}
