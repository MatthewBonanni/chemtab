"""The machine the build runs on: the memory it can still use."""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

MEMORY_FRACTION = 0.5
"""The share of the available memory a build may use when table.memory_limit is not given."""


def _meminfo() -> int | None:
    try:
        text = Path("/proc/meminfo").read_text()
    except OSError:
        return None
    found = re.search(r"^MemAvailable:\s+(\d+) kB", text, re.M)
    return 1024 * int(found.group(1)) if found else None


def _cgroup() -> int | None:
    """What the process's cgroup (a batch job's or a container's limit) leaves of its memory limit."""
    pairs = (
        ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory.current"),
        ("/sys/fs/cgroup/memory/memory.limit_in_bytes", "/sys/fs/cgroup/memory/memory.usage_in_bytes"),
    )
    for limit, usage in pairs:
        try:
            cap = Path(limit).read_text().strip()
            used = int(Path(usage).read_text().strip())
        except (OSError, ValueError):
            continue
        if cap.isdigit() and int(cap) < 2**60:
            return max(int(cap) - used, 0)
    return None


def _vm_stat() -> int | None:
    try:
        text = subprocess.run(["vm_stat"], capture_output=True, text=True, check=True, timeout=5).stdout
    except (OSError, subprocess.SubprocessError):
        return None
    size = re.search(r"page size of (\d+) bytes", text)
    names = ("free", "inactive", "speculative")
    pages = [re.search(rf"^Pages {name}:\s+(\d+)\.", text, re.M) for name in names]
    if size is None or any(p is None for p in pages):
        return None
    return int(size.group(1)) * sum(int(p.group(1)) for p in pages if p is not None)


def _physical() -> int | None:
    try:
        return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    except (AttributeError, OSError, ValueError):
        return None


def available_memory() -> int | None:
    """The memory (bytes) the machine can give a new allocation without swapping: Linux's
    MemAvailable, bounded by the cgroup's limit, or macOS's free, inactive and speculative pages;
    the physical memory where neither is known, or None."""
    found = _vm_stat() if sys.platform == "darwin" else _meminfo()
    group = _cgroup() if sys.platform.startswith("linux") else None
    known = [m for m in (found, group) if m is not None]
    return min(known) if known else _physical()


def memory_budget() -> float:
    """The memory (bytes) a build may use when no limit is given: MEMORY_FRACTION of the available
    memory, or 8 GiB where the platform does not say."""
    available = available_memory()
    return MEMORY_FRACTION * available if available is not None else 8.0 * 2**30
