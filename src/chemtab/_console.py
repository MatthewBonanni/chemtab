"""The chemtab command's terminal output, in Mallard's style: sections, aligned rows, tables and
concise warnings. Only the command formats; the library reports through logging."""

from __future__ import annotations

import os
import sys
import textwrap
from collections.abc import Sequence
from typing import TextIO

WIDTH = 92
KEY_WIDTH = 18


def duration(seconds: float) -> str:
    """Wall time: "850 ms", "4.56 s", "12m 03s", "2h 05m"."""
    if seconds < 0.9995:
        return f"{seconds * 1e3:.3g} ms"
    if seconds < 59.95:
        return f"{seconds:#.3g} s"
    total = round(seconds)
    h, m, s = total // 3600, total // 60 % 60, total % 60
    return f"{m}m {s:02d}s" if h == 0 else f"{h}h {m:02d}m"


def size(n: float) -> str:
    """Bytes in binary units: "512 B", "7.4 MiB", "3.88 GiB"."""
    for unit in ("B", "KiB", "MiB", "GiB"):
        if n < 1023.5 or unit == "GiB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.3g} {unit}"
        n /= 1024.0
    raise AssertionError


def percent(fraction: float) -> str:
    """A fraction as a percentage with two significant digits: "2.5%", "0.23%"."""
    value = 100 * fraction
    return f"{value:.0f}%" if abs(value) >= 100 else f"{value:.2g}%"


class Console:
    """Where the command writes: stdout for its report, stderr for warnings and errors, in color on a
    terminal. Quiet keeps only warnings, errors and the result."""

    def __init__(self, quiet: bool = False, out: TextIO | None = None, err: TextIO | None = None):
        self.quiet = quiet
        self.out = out or sys.stdout
        self.err = err or sys.stderr
        self.color = self.out.isatty() and "NO_COLOR" not in os.environ
        self.color_err = self.err.isatty() and "NO_COLOR" not in os.environ
        self.opened = False

    def _style(self, text: str, code: str, on: bool) -> str:
        return f"\033[{code}m{text}\033[0m" if on else text

    def line(self, text: str = "") -> None:
        """A line of the report."""
        if not self.quiet:
            print(text, file=self.out, flush=True)

    def text(self, text: str, indent: str = "  ") -> None:
        """Prose, wrapped to the width."""
        for line in textwrap.wrap(text, WIDTH, initial_indent=indent, subsequent_indent=indent + "  "):
            self.line(line)

    def result(self, text: str) -> None:
        """The command's outcome, printed even when quiet."""
        print(text, file=self.out, flush=True)

    def section(self, title: str, right: str = "") -> None:
        """ "== Title ====...==== right", after a blank line but for the first."""
        used = 4 + len(title) + (len(right) + 1 if right else 0)
        rule = "=" * max(3, WIDTH - used)
        text = self._style("== ", "2", self.color) + self._style(title, "1", self.color) + " "
        text += self._style(rule, "2", self.color) + (f" {right}" if right else "")
        if self.opened:
            self.line()
        self.opened = True
        self.line(text)

    def item(self, key: str, value: str) -> None:
        """An aligned key-value row."""
        self.line(f"  {key:<{KEY_WIDTH}} {value}")

    def items(self, rows: Sequence[tuple[str, str]]) -> None:
        """Aligned key-value rows."""
        for key, value in rows:
            self.item(key, value)

    def table(self, header: Sequence[str], rows: Sequence[Sequence[str]], right: Sequence[bool]) -> None:
        """Columns padded to their widest cell, each right-aligned where right says (numbers)."""
        widths = [max([len(h)] + [len(r[c]) for r in rows]) for c, h in enumerate(header)]
        for row in [list(header), *rows]:
            cells = [
                cell.rjust(w) if r else cell.ljust(w) for cell, w, r in zip(row, widths, right, strict=True)
            ]
            self.line(("  " + "  ".join(cells)).rstrip())

    def note(self, text: str) -> None:
        """A remark between progress rows: "  >> text", wrapped to the width."""
        lines = textwrap.wrap(text, WIDTH - 5)
        self.line("  " + self._style(">>", "36", self.color) + " " + lines[0])
        for line in lines[1:]:
            self.line("     " + line)

    def warning(self, text: str) -> None:
        """A warning on stderr: "warning: text"."""
        self.out.flush()
        print(self._style("warning:", "1;33", self.color_err) + " " + text, file=self.err, flush=True)

    def error(self, text: str) -> None:
        """An error on stderr: "error: text"."""
        self.out.flush()
        print(self._style("error:", "1;31", self.color_err) + " " + text, file=self.err, flush=True)
