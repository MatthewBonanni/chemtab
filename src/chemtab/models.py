"""Table models by name: each turns a StateSet into a Table on its own axes.

A model is a function build(gas, states, progress_weights, species, provenance, *, grids, tolerance,
log, start, memory_limit, monotone) -> (Table, Report), with Report carrying at least interpolation_error;
[table] model in the input names one of MODELS. fpv.build makes both fpv and fpv-h, the latter from
states labeled by heat_loss.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

from chemtab import fpv

MODELS: dict[str, Callable[..., Any]] = {"fpv": fpv.build, "fpv-h": fpv.build}
