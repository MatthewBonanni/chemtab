"""Sources of thermochemical states, by name.

A source is a frozen dataclass of its settings that the [source] section of the input names by its
type, and that solves for a StateSet:

- parse(section, fuel, oxidizer): the source from its input section (classmethod);
- solve(gas, mechanism, mechanism_sha256, store): the states, with labels and settings;
- describe(): what it solves, in a few words;
- off_table(gas, states): states between those of states, not among them, to check a table.

stores says whether it keeps its states in a store, any_pressure whether it solves at any pressure,
for a P axis, and heat_losses (when present and true) whether it solves the heat-loss levels of the
fpv-h model, labeled heat_loss. SOURCES maps each type to its class.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, ClassVar, Protocol

import cantera as ct

from chemtab.states import StateSet


class Source(Protocol):
    """What a source provides; see the module's documentation."""

    name: ClassVar[str]
    stores: ClassVar[bool]
    any_pressure: ClassVar[bool]
    pressure: float

    def solve(
        self, gas: ct.Solution, mechanism: str, mechanism_sha256: str, store: Path | None = None
    ) -> StateSet:
        """The states, reading and writing the store at that path if one is given."""
        ...

    def describe(self) -> str:
        """What the source solves, in a few words, for the command's output."""
        ...

    def off_table(self, gas: ct.Solution, states: StateSet) -> StateSet:
        """States between those of states and not among them: at least one, with their labels."""
        ...


def _sources() -> dict[str, Any]:
    from chemtab.sources.counterflow_cantera import CounterflowCanteraSource
    from chemtab.sources.counterflow_zspace import CounterflowZspaceSource
    from chemtab.sources.precomputed import PrecomputedSource

    return {
        "counterflow_zspace": CounterflowZspaceSource,
        "counterflow_cantera": CounterflowCanteraSource,
        "precomputed": PrecomputedSource,
    }


SOURCES: dict[str, Any] = _sources()
