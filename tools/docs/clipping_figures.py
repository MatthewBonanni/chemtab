"""The figure of the source terms at max(Y, 0) (#53), from tools/docs/data/clipping_<case>_<label>.json
(tools/docs/clipping_data.py).

    uv run --extra dev python tools/docs/clipping_figures.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from figstyle import PAIR, save
from matplotlib.figure import Figure

DATA = Path(__file__).resolve().parent / "data"
CHI = r"$\chi_\mathrm{st}$ (1/s)"
CASES = {
    "before": "rates at $Y$, as before",
    "after": r"rates at $\max(Y, 0)$",
}
MARKERS = {"before": "o", "after": "s"}


FUELS = {"ch4": "CH$_4$ (FFCM-2)", "h2": "H$_2$/N$_2$ (h2o2.yaml)"}


def load(case: str, label: str) -> dict[str, Any]:
    return json.loads((DATA / f"clipping_{case}_{label}.json").read_text())


def clipping(P: dict[str, Any]) -> Figure:
    """Air at 1000 K: the lower branch continued from the frozen mixture at 1e5 1/s down, every
    converged flamelet's peak temperature, before and after the rates at max(Y, 0), for each fuel."""
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.6))
    for ax, (case, fuel) in zip(axes, FUELS.items(), strict=True):
        for k, (label, name) in enumerate(CASES.items()):
            d = load(case, label)
            chi, T = np.array(d["chi_st"]), np.array(d["T_max"])
            color = P[PAIR[k]]
            style: dict[str, Any] = dict(color=color, marker=MARKERS[label], lw=1.0, ls=("-", "--")[k])
            style.update(dict(mfc="none", mew=0.8, ms=5.0) if k == 0 else dict(mew=0, ms=2.6))
            turns = ", ".join(f"{t:.3g}" for t in d["turning_points"]) or "none"
            ax.plot(chi, T, label=f"{name}; turning points (1/s): {turns}", **style)
        ax.set_xscale("log")
        ax.set_xlabel(CHI)
        ax.set_ylabel(r"peak temperature $T_\mathrm{max}$ (K)")
        ax.set_title(f"{fuel}, air at 1000 K", fontsize=13)
        ax.legend(fontsize=11, loc="upper center", bbox_to_anchor=(0.5, -0.17), frameon=False)
    fig.tight_layout()
    return fig


FIGURES = {"clipping": clipping}


if __name__ == "__main__":
    for name in sys.argv[1:] or FIGURES:
        save(name, FIGURES[name])
