"""Progress of long solves, reported through logging: library code reports, the chemtab command formats.

Each report is a record of the "chemtab.progress" logger whose `event` attribute names its kind and
whose `fields` attribute holds its values; its message reads alone for any other handler. Kinds:

- "state": one state solved. stage ("S-curve", "off-table" or "flames"), elapsed (s since the solve
  began), and as the source has them: branch, chi_st (1/s), T_max (K), iterations (Newton, of an
  accepted continuation step), heat_loss, phi, SL (m/s), burns.
- "grid": one iteration of a table's grid placement: iteration, nodes ({axis: count}), error (the
  largest relative error) and field (where it is).
- "phase": a stage of a build finished: name and seconds, and states (the StateSet) when the name is
  "states".
- "note": a remark between the others, such as a placement started again.
"""

from __future__ import annotations

import logging
import time
from typing import Any

LOG = logging.getLogger("chemtab.progress")


def report(event: str, message: str, *args: Any, level: int = logging.INFO, **fields: Any) -> None:
    """Log message % args at level as an event of the given kind with its fields."""
    LOG.log(level, message, *args, extra={"event": event, "fields": fields})


def phase(name: str, seconds: float, **fields: Any) -> None:
    """Report a phase finished: its name and seconds, and its fields."""
    report("phase", "%s: %.3g s", name, seconds, name=name, seconds=seconds, **fields)


class Clock:
    """Seconds since it was made."""

    def __init__(self) -> None:
        self.start = time.perf_counter()

    def __call__(self) -> float:
        """The seconds elapsed."""
        return time.perf_counter() - self.start
