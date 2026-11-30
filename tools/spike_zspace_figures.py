"""Figures of docs/spike-zspace.md from the JSON data of tools/spike_zspace.py."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

CASES = ["h2", "ch4"]
COLORS = dict(zspace="#1f5fa8", shape="#d07a12", counterflow="#222222")


def load(out: Path, kind: str, name: str) -> dict[str, Any] | None:
    path = out / f"{kind}_{name}.json"
    return json.loads(path.read_text()) if path.exists() else None


def column(points: list[dict[str, Any]], key: str) -> np.ndarray:
    return np.array([p[key] for p in points])


def s_curves(out: Path) -> None:
    names = [n for n in CASES if load(out, "zspace", n)]
    fig, axes = plt.subplots(len(names), 2, figsize=(11, 4.2 * len(names)), squeeze=False)
    for row, name in zip(axes, names, strict=True):
        z = load(out, "zspace", name)
        cf = load(out, "counterflow", name)
        assert z is not None
        curves = [("zspace", z["points"], f"Z space, erfc chi(Z), {z['n_Z']} nodes", "-")]
        if "counterflow_chi_shape" in z:
            curves.append(
                ("shape", z["counterflow_chi_shape"]["points"], "Z space, counterflow's chi(Z)", "--")
            )
        for ax, key, ylabel in (
            (row[0], "T_max", "peak temperature (K)"),
            (row[1], "omega_C_st", "source of C at Z_st (kg/m³/s)"),
        ):
            for color, pts, label, ls in curves:
                ax.plot(column(pts, "chi_st"), column(pts, key), ls, color=COLORS[color], lw=1.8, label=label)
            if cf is not None:
                ax.plot(
                    column(cf["points"], "chi_st"),
                    column(cf["points"], key),
                    "o",
                    ms=3.5,
                    mfc="none",
                    color=COLORS["counterflow"],
                    label="Cantera counterflow, two-point control",
                )
            ax.set_xscale("log")
            ax.set_xlabel("chi_st (1/s)")
            ax.set_ylabel(ylabel)
            ax.set_title(z["label"], fontsize=10)
            ax.grid(alpha=0.3, which="both", lw=0.5)
        row[1].set_yscale("log")
        row[0].legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(out / "s_curves.svg")
    plt.close(fig)


def chi_profiles(out: Path) -> None:
    names = [n for n in CASES if load(out, "counterflow", n)]
    if not names:
        return
    fig, axes = plt.subplots(1, len(names), figsize=(5.5 * len(names), 4), squeeze=False)
    for ax, name in zip(axes[0], names, strict=True):
        cf = load(out, "counterflow", name)
        assert cf is not None
        Z = np.asarray(cf["Z"])
        from scipy.special import erfcinv

        def f(z: np.ndarray) -> np.ndarray:
            return np.asarray(np.exp(-2.0 * erfcinv(2.0 * z) ** 2))

        ax.plot(Z, f(Z) / f(np.array(cf["Z_st"])), color=COLORS["zspace"], lw=2.2, label="erfc profile")
        ext = cf["extinction"]["index"]
        cmap = plt.get_cmap("Greys")
        profiles = cf["profiles"]
        for k, p in enumerate(profiles):
            stable = p["index"] <= ext
            ax.plot(
                Z,
                p["chi_shape"],
                color=COLORS["shape"] if p["index"] == ext else cmap(0.35 + 0.6 * k / len(profiles)),
                lw=1.8 if p["index"] == ext else 0.9,
                ls="-" if stable else ":",
                label=f"counterflow at extinction, chi_st = {p['chi_st']:.4g} 1/s"
                if p["index"] == ext
                else None,
            )
        ax.axvline(cf["Z_st"], color="#999999", lw=0.6)
        ax.set_xlabel("Z")
        ax.set_ylabel("chi(Z) / chi_st")
        ax.set_title(f"{cf['label']}\ncounterflow chi(Z) along the S-curve (dotted: unstable)", fontsize=9)
        ax.set_ylim(0, None)
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "chi_profiles.svg")
    plt.close(fig)


def figures(out: Path) -> None:
    plt.rcParams.update({"svg.fonttype": "none", "font.size": 10, "svg.hashsalt": "chemtab"})
    s_curves(out)
    chi_profiles(out)
    print(f"wrote {out}/s_curves.svg, chi_profiles.svg")
