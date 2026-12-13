"""Table models by name: each turns a StateSet into a Table on its own axes.

A model is a function build(gas, states, progress_weights, species, provenance, *, grids, tolerance,
log, start, memory_limit, monotone, fronts) -> (Table, Report), with Report carrying at least
interpolation_error; [table] model in the input names one of MODELS. fpv.build makes both fpv and
fpv-h, the latter from states labeled by heat_loss; fpi.build is the same pipeline with the progress
through premixed flames (chemtab.fpv.Ordering).
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

from chemtab import fpi, fpv

MODELS: dict[str, Callable[..., Any]] = {"fpv": fpv.build, "fpv-h": fpv.build, "fpi": fpi.build}

COLUMNWISE = frozenset({"fpi"})
"""The models whose states are column-wise, each node of Z its own solve (a premixed flame): the
off-table check compares each such column with the table on its own (chemtab.api.off_table_columns)."""
