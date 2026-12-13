# Getting started

## Install

chemtab needs Python 3.10 or newer. Install the `chemtab` command with [uv](https://docs.astral.sh/uv/):

```bash
uv tool install chemtab
```

or install the package into a uv environment of your own, to use it from Python too:

```bash
uv pip install chemtab
```

This brings Cantera, NumPy, SciPy and h5py. For the figures in these pages, add Matplotlib with
`uv pip install "chemtab[plot]"`. The development version installs from GitHub:
`uv pip install "chemtab @ git+https://github.com/MatthewBonanni/chemtab"`.

## A first S-curve

A diluted hydrogen flame against air at 1 atm, with Cantera's `h2o2.yaml`, on 101 nodes in
mixture fraction:

```python
import cantera as ct
import numpy as np

from chemtab.mechanism import Stream
from chemtab.solvers.counterflow_zspace import CounterflowZspaceProblem, fold_from_points, s_curve

gas = ct.Solution("h2o2.yaml")
fuel = Stream({"H2": 0.5, "N2": 0.5}, 300.0)
air = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
problem = CounterflowZspaceProblem(gas, fuel, air, 101325.0, 101)

curve = s_curve(problem)
T_max = [float(T.max()) for T in curve.T]
for p, T in zip(curve.points[::12], T_max[::12]):
    print(f"branch {p.branch}  chi_st {p.chi_st:10.4g} 1/s  T_max {T:7.1f} K")

lam, T_ext = fold_from_points(curve.points, T_max)
print(f"extinction: chi_st = {np.exp(lam):.0f} 1/s, T_max = {T_ext:.0f} K")
```

Saved as `first.py` and run with `python first.py` (in the environment chemtab is installed in), it prints in a few seconds:

```text
branch 0  chi_st       0.01 1/s  T_max  2015.8 K
branch 0  chi_st       1.23 1/s  T_max  1951.8 K
branch 0  chi_st      340.8 1/s  T_max  1617.9 K
branch 0  chi_st       2606 1/s  T_max  1292.6 K
branch 0  chi_st       2754 1/s  T_max  1247.6 K
branch 1  chi_st       2714 1/s  T_max  1218.5 K
branch 1  chi_st       2230 1/s  T_max  1157.1 K
branch 1  chi_st      195.1 1/s  T_max  1023.6 K
branch 1  chi_st      3.388 1/s  T_max   989.3 K
branch 1  chi_st    0.04891 1/s  T_max   943.0 K
branch 2  chi_st      0.101 1/s  T_max   300.0 K
branch 2  chi_st      40.74 1/s  T_max   300.0 K
extinction: chi_st = 2755 1/s, T_max = 1243 K
```

Branch 0 is the burning branch; branch 1, the unstable branch, starts at the extinction turning
point; branch 2 is the extinguished branch, here the frozen mixing solution, from 0.01 1/s to past
extinction. Each `curve.points[i]` holds the mass fractions of every species at the interior nodes
of `problem.Z`, `curve.T[i]` the temperature on the whole grid. The
[user guide](guide/flamelets.md) explains the inputs and options.

![The S-curve of the first example: peak temperature against the stoichiometric scalar dissipation rate](images/first-s-curve-light.svg#gh-light-mode-only)
![The S-curve of the first example: peak temperature against the stoichiometric scalar dissipation rate](images/first-s-curve-dark.svg#gh-dark-mode-only)

The flamelets of `first.py`, plotted from `curve.points` and `curve.T`: each marker is one
flamelet, and the star is the extinction point `fold_from_points` returns.

## A first table

The `chemtab` command builds an FPV table for Mallard from a TOML input file. `init` writes a
preset, the same hydrogen flame on 201 nodes:

```bash
chemtab init h2-air     # writes chemtab.toml
chemtab run chemtab.toml
```

In about ten seconds it solves the S-curve, builds the table and checks it:

```text
solving the S-curve on 201 nodes in Z with h2o2.yaml
  burning      branch:   50 flamelets, chi_st 0.01 to 2754 1/s
  unstable     branch:   62 flamelets, chi_st 0.007896 to 2755 1/s
  extinguished branch:   31 flamelets, chi_st 0.01 to 9970 1/s
  extinction at chi_st = 2754.7 1/s, T_max = 1243.1 K
  the remap keeps 1 to 128 of 144 flamelets per (Z, SZ) column, median 121
wrote h2_fpv.h5; it passes every check of Mallard's table format
```

The [tutorial](tutorial.md) builds the methane table of `chemtab init ch4-air`, with FFCM-2, and
explains its input and output step by step; the [input reference](input.md) lists every key.

## In Mallard

Point Mallard's flamelet gas at the table:

```toml
[physics]
type = "navier_stokes"
gas = "flamelet"
table = "h2_fpv.h5"
```

Mallard's [tabulated chemistry guide](https://github.com/MatthewBonanni/mallard/blob/main/docs/guide/flamelet.md)
covers the transported \(Z\) and \(C\) and their initial and inlet values.
