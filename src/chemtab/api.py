"""chemtab as a library: a Config -> its S-curve, its table, and the table written and checked."""

from __future__ import annotations

import hashlib
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import cantera as ct
import numpy as np

from chemtab import fpv
from chemtab.config import Config, ConfigError
from chemtab.io import mallard
from chemtab.library import default_progress_variable, from_s_curve
from chemtab.mechanism import mechanism_path
from chemtab.sources.zspace import ContinuationSettings, SCurve, ZSpaceProblem, fold_from_points, s_curve
from chemtab.store import FlameletStore
from chemtab.table import Provenance, Table


@dataclass(frozen=True)
class Result:
    """A built table with the S-curve it came from and the build's report."""

    table: Table
    curve: SCurve
    report: fpv.Report


def mechanism_file(name: str) -> Path:
    """The file a mechanism name resolves to: bundled with chemtab, a path, or in Cantera's data."""
    path = Path(mechanism_path(name))
    if path.is_file():
        return path
    for directory in ct.get_data_directories():
        candidate = Path(directory) / name
        if candidate.is_file():
            return candidate
    raise ConfigError(f"mechanism {name!r} not found (bundled, as a path or in Cantera's data)")


def _version(package: str) -> str:
    try:
        return version(package)
    except PackageNotFoundError:
        return "unknown"


def provenance(config: Config) -> Provenance:
    """chemtab's version, the time, the mechanism's checksum, dependency versions and the input."""
    file = mechanism_file(config.mechanism)
    return Provenance(
        generator="chemtab",
        version=_version("chemtab"),
        created=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        mechanism=config.mechanism,
        mechanism_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
        dependencies={p: _version(p) for p in ("cantera", "numpy", "scipy", "h5py")},
        input=config.text,
    )


def source_settings(
    config: Config, problem: ZSpaceProblem, settings: ContinuationSettings, mechanism_sha256: str
) -> dict[str, object]:
    """Everything that determines the S-curve: the flamelet store's key."""
    return {
        "source": "zspace",
        "mechanism_sha256": mechanism_sha256,
        "cantera": _version("cantera"),
        "fuel": {"X": dict(config.fuel.X), "T": config.fuel.T},
        "oxidizer": {"X": dict(config.oxidizer.X), "T": config.oxidizer.T},
        "pressure": config.pressure,
        "Z_sha256": hashlib.sha256(problem.Z.tobytes()).hexdigest(),
        "chi_start": config.chi_start,
        "past_extinction": config.past_extinction,
        "continuation": asdict(settings),
    }


def store_path(config: Config, output: str | Path | None = None) -> Path | None:
    """The flamelet store of a run: config.store's path, next to the table by default, or None."""
    if config.store is False:
        return None
    if config.store is True:
        table = Path(output or config.output)
        return table.with_name(table.stem + ".flamelets.h5")
    return Path(config.store)


def build(config: Config, store: str | Path | None = None) -> Result:
    """Solve the S-curve, all three branches, and build the fpv table; only the store is written.

    With a store, the S-curve is read from it when it is there, resumed when it was interrupted, and
    written to it as it is solved; the table is the same as without a store.
    """
    gas = ct.Solution(str(mechanism_file(config.mechanism)))
    for stream in (config.fuel, config.oxidizer):
        unknown = [s for s in stream.X if s not in gas.species_names]
        if unknown:
            raise ConfigError(f"species {unknown} are not in {config.mechanism}")
    weights = config.progress_variable or default_progress_variable(gas)
    unknown = [s for s in weights if s not in gas.species_names]
    if unknown:
        raise ConfigError(f"progress variable species {unknown} are not in {config.mechanism}")
    if config.species == "all":
        species = list(gas.species_names)
    else:
        species = list(config.species)
        unknown = [s for s in species if s not in gas.species_names]
        if unknown:
            raise ConfigError(f"table.species {unknown} are not in {config.mechanism}")
    problem = ZSpaceProblem(gas, config.fuel, config.oxidizer, config.pressure, config.n_Z)
    settings = ContinuationSettings(max_angle=config.max_angle, max_dT=config.max_dT)
    prov = provenance(config)
    checkpoint = None
    if store is not None:
        checkpoint = FlameletStore(store).curve(
            source_settings(config, problem, settings, prov.mechanism_sha256)
        )
    curve = s_curve(
        problem,
        chi_start=config.chi_start,
        past_extinction=config.past_extinction,
        settings=settings,
        checkpoint=checkpoint,
    )
    library = from_s_curve(curve, config.mechanism)
    table, report = fpv.build(
        gas, library, weights, species, prov, n_SZ=config.n_SZ, n_LAMBDA=config.n_LAMBDA
    )
    return Result(table, curve, report)


def extinction(curve: SCurve) -> tuple[float, float]:
    """chi_st (1/s) and peak temperature (K) at the extinction turning point."""
    lam, T = fold_from_points(curve.points, [float(np.max(T)) for T in curve.T])
    return float(np.exp(lam)), T


def run(config: Config, output: str | Path | None = None, store: bool = True) -> tuple[Result, list[str]]:
    """Build, write and check: the result and the check's problems (empty for a valid table).

    The flamelets go to the store config.store names (store_path) unless store is False.
    """
    result = build(config, store_path(config, output) if store else None)
    path = Path(output or config.output)
    mallard.write(result.table, path, config.precision)
    return result, mallard.check(path)
