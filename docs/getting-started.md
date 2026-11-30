# Getting started

## Install

chemtab needs Python 3.10 or newer. Install it into a [uv](https://docs.astral.sh/uv/)
environment:

```bash
uv venv
uv pip install "chemtab @ git+https://github.com/MatthewBonanni/chemtab"
```

This brings Cantera, NumPy, SciPy and h5py. For the figures in these pages, add Matplotlib with
`uv pip install matplotlib`.

## A first S-curve

A diluted hydrogen flame against air at 1 atm, with Cantera's `h2o2.yaml`, on 101 nodes in
mixture fraction:

```python
import cantera as ct
import numpy as np

from chemtab.mechanism import Stream
from chemtab.sources.zspace import ZSpaceProblem, fold_from_points, s_curve

gas = ct.Solution("h2o2.yaml")
fuel = Stream({"H2": 0.5, "N2": 0.5}, 300.0)
air = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
problem = ZSpaceProblem(gas, fuel, air, 101325.0, 101)

curve = s_curve(problem)
T_max = [float(T.max()) for T in curve.T]
for p, T in zip(curve.points[::10], T_max[::10]):
    print(f"branch {p.branch}  chi_st {p.chi_st:10.4g} 1/s  T_max {T:7.1f} K")

lam, T_ext = fold_from_points(curve.points, T_max)
print(f"extinction: chi_st = {np.exp(lam):.0f} 1/s, T_max = {T_ext:.0f} K")
```

Saved as `first.py` and run with `uv run python first.py`, it prints in a few seconds:

```text
branch 0  chi_st       0.01 1/s  T_max  2015.8 K
branch 0  chi_st     0.4526 1/s  T_max  1973.6 K
branch 0  chi_st      67.15 1/s  T_max  1766.3 K
branch 0  chi_st       1720 1/s  T_max  1398.5 K
branch 1  chi_st       1464 1/s  T_max  1105.6 K
branch 1  chi_st      137.7 1/s  T_max  1017.4 K
branch 1  chi_st      4.416 1/s  T_max   990.0 K
branch 1  chi_st     0.1257 1/s  T_max   968.0 K
extinction: chi_st = 2758 1/s, T_max = 1244 K
```

Branch 0 is the stable, burning branch; branch 1 starts at the extinction turning point. Each
`curve.points[i]` holds the mass fractions of every species at the interior nodes of
`problem.Z`, `curve.T[i]` the temperature on the whole grid. The
[user guide](guide/flamelets.md) explains the inputs and options.
