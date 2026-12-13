# 1. A first S-curve

This tutorial traces the S-curve of a flame from Python, the solver chemtab's tables are built
from. It needs chemtab installed as a package ([Installation](index.md)).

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
[user guide](../guide/flamelets.md) explains the inputs and options.

![The S-curve of the first example: peak temperature against the stoichiometric scalar dissipation rate](../images/first-s-curve-light.svg#gh-light-mode-only)
![The S-curve of the first example: peak temperature against the stoichiometric scalar dissipation rate](../images/first-s-curve-dark.svg#gh-dark-mode-only)

The flamelets of `first.py`, plotted from `curve.points` and `curve.T`: each marker is one
flamelet, and the star is the extinction point `fold_from_points` returns.

Next, [2. A methane table](methane-table.md) builds a table for Mallard from a TOML input.
