# Flamelets and S-curves

A steady flamelet is the structure of a laminar diffusion flame as a function of the mixture
fraction \(Z\), from the oxidizer (\(Z = 0\)) to the fuel (\(Z = 1\)), at a given scalar dissipation
rate \(\chi_{st}\) at the stoichiometric mixture fraction \(Z_{st}\). Low \(\chi_{st}\) is a slow,
nearly equilibrium flame; raising it shortens the residence time until the flame extinguishes.
The S-curve is the whole family: the stable burning branch up to the extinction turning point,
then the unstable branch back towards the mixing solution. [Theory](../theory/flamelets.md) has
the equations.

![Temperature against mixture fraction along the S-curves](../images/flamelet-profiles-light.svg#gh-light-mode-only)
![Temperature against mixture fraction along the S-curves](../images/flamelet-profiles-dark.svg#gh-dark-mode-only)

Temperature profiles along the S-curves of the [validation](../validation.md) cases, the vertical
line at \(Z_{st}\).

## The problem

`ZSpaceProblem` sets up one mechanism, two streams and a pressure:

```python
import cantera as ct
from chemtab.mechanism import Stream, mechanism_path
from chemtab.sources.zspace import ZSpaceProblem

gas = ct.Solution(mechanism_path("ffcm2.yaml"))
fuel = Stream({"CH4": 1.0}, 300.0)  # mole fractions, temperature in K
air = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
problem = ZSpaceProblem(gas, fuel, air, 101325.0, 201)
```

| Argument | Meaning | Default |
|---|---|---|
| `gas` | a Cantera `Solution`; see [Mechanisms](mechanisms.md) | |
| `fuel`, `oxidizer` | `Stream(X, T)`: mole fractions and temperature (K) | |
| `pressure` | Pa | |
| `Z` | number of nodes, or the nodes themselves (from 0 to 1, increasing) | 101 |
| `profile` | \(\chi(Z)/\chi_{st}\) as a function of `(Z, Z_st)` | `erfc_profile` |

With a node count, `z_grid` places the nodes, denser around \(Z_{st}\) and stretched over the
rich side. 101 nodes give the extinction \(\chi_{st}\) to 0.1% for the validation cases and 201
nodes to 0.02% ([grid convergence](../validation.md#grid-convergence)).

The specific enthalpy is linear in \(Z\) between the two streams, and the problem derives
\(Z_{st}\) from Bilger's mixture fraction of the stoichiometric mixture: `problem.Z_st`,
`problem.streams`.

## Tracing the S-curve

```python
from chemtab.sources.zspace import s_curve

curve = s_curve(problem)
```

`s_curve` starts from the equilibrium profile at `chi_start`, converges it with damped Newton
iterations, then follows the solutions by pseudo-arc-length continuation in \(\ln \chi_{st}\)
through every turning point. It stops when the flamelet comes within `frozen_dT` of the mixing
solution everywhere, when \(\chi_{st}\) falls back below `chi_start`, or when it passes `chi_max`.

| Option | Meaning | Default |
|---|---|---|
| `chi_start` | first \(\chi_{st}\) (1/s), and the lower limit | 0.01 |
| `chi_max` | upper limit of \(\chi_{st}\) (1/s) | 10<sup>6</sup> |
| `frozen_dT` | the continuation stops when the flamelet is this close to the mixing temperature (K) everywhere | 1 |
| `settings` | `ContinuationSettings`: step sizes and tolerances, below | |

The same defaults trace both validation cases, a 10-species hydrogen mechanism and the 96-species
FFCM-2, without tuning. `ContinuationSettings` holds the rest:

| Setting | Meaning | Default |
|---|---|---|
| `ds_initial`, `ds_min`, `ds_max` | arc-length step: first, smallest before giving up, largest | 0.1, 10<sup>-6</sup>, 0.5 |
| `weight_Y` | weight of the mass fractions' RMS against \(\ln\chi_{st}\) in the arc length | 10 |
| `max_dT` | a step that changes the temperature by more than this anywhere (K) is halved | 50 |
| `max_newton`, `fast_newton` | corrector iterations before a step is rejected; at or below which the step grows by 1.5 | 8, 3 |
| `rtol`, `atol` | convergence of every mass fraction | 10<sup>-7</sup>, 10<sup>-10</sup> |
| `max_steps` | continuation steps | 2000 |

A smaller `ds_max` resolves the turning point more finely: from 0.5 to 0.1, the hydrogen case's
extinction \(\chi_{st}\) moves by 0.1%.

## Results

`s_curve` returns an `SCurve`:

- `curve.points`: the converged flamelets in continuation order. Each `Point` has `chi_st`, the
  interior mass fractions `Y` (nodes by species) and `branch`, the number of turning points passed
  before it: 0 on the stable branch, 1 on the unstable branch.
- `curve.T`: the temperature of each flamelet on the whole grid, boundaries included.
- `curve.reason`: why the continuation stopped.
- `problem.op.full(point.Y)` adds the boundary nodes to the mass fractions.

`fold_from_points(curve.points, values)` locates the extinction turning point between the computed
points, by a parabola through the three points around the largest \(\chi_{st}\), and returns
\(\ln \chi_{st}\) and the given quantity (for example the peak temperature) there.

## Another dissipation-rate profile

`profile` replaces the erfc form of \(\chi(Z)\), for example by one measured in a counterflow flame:

```python
import numpy as np

Z_data, shape_data = ...  # chi(Z)/chi_st on a grid of your own


def measured(Z, Z_st):
    return np.interp(Z, Z_data, shape_data)


problem = ZSpaceProblem(gas, fuel, air, 101325.0, 201, profile=measured)
```

The function must return 1 at \(Z_{st}\) for `chi_st` to keep its meaning. The
[validation](../validation.md) uses this to show that the profile accounts for the differences from
counterflow flames.
