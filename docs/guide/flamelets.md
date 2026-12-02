# Flamelets and S-curves

A steady flamelet is the structure of a laminar diffusion flame as a function of the mixture
fraction \(Z\), from the oxidizer (\(Z = 0\)) to the fuel (\(Z = 1\)), at a given scalar dissipation
rate \(\chi_{st}\) at the stoichiometric mixture fraction \(Z_{st}\). Low \(\chi_{st}\) is a slow,
nearly equilibrium flame; raising it shortens the residence time until the flame extinguishes.
The S-curve is the whole family, and chemtab computes all three of its branches: the burning
branch up to the extinction turning point, the unstable branch back to low \(\chi_{st}\), and the
extinguished branch, which covers the burning branch's range of \(\chi_{st}\), or starts at the
ignition point when a preheated stream autoignites inside it, and continues past extinction. Past
the cusp where ignition and extinction merge, the S-curve is monotonic and the burning branch is
all of it. [Theory](../theory/flamelets.md) has the equations.

![Temperature against mixture fraction along the S-curves](../images/flamelet-profiles-light.svg#gh-light-mode-only)
![Temperature against mixture fraction along the S-curves](../images/flamelet-profiles-dark.svg#gh-dark-mode-only)

Temperature profiles along the S-curves of the [validation](../validation.md) cases: burning
(solid), unstable (dashed) and extinguished (dotted, on the mixing line at these 300 K streams), the
vertical line at \(Z_{st}\).

## The problem

`CounterflowZspaceProblem` sets up one mechanism, two streams and a pressure:

```python
import cantera as ct
from chemtab.mechanism import Stream, mechanism_path
from chemtab.solvers.counterflow_zspace import CounterflowZspaceProblem

gas = ct.Solution(mechanism_path("ffcm2.yaml"))
fuel = Stream({"CH4": 1.0}, 300.0)  # mole fractions, temperature in K
air = Stream({"O2": 0.21, "N2": 0.79}, 300.0)
problem = CounterflowZspaceProblem(gas, fuel, air, 101325.0, 201)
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
from chemtab.solvers.counterflow_zspace import s_curve

curve = s_curve(problem)
```

`s_curve` starts from the equilibrium profile at `chi_start`, converges it with damped Newton
iterations, then follows the solutions by pseudo-arc-length continuation in \(\ln \chi_{st}\)
through the extinction turning point and down the unstable branch. If the unstable branch turns
at an ignition point above `chi_start`, the extinguished branch is continued down from the frozen
mixture at `past_extinction` times the extinction \(\chi_{st}\) to that point. Otherwise the
unstable branch ends at `chi_start`, and the extinguished branch starts there from the mixing
solution, converged at that \(\chi_{st}\), and is continued up to `past_extinction` times the
extinction \(\chi_{st}\). A lower turning point of the unstable branch counts as the ignition point
only if no extinguished flamelet exists just below it; otherwise the unstable branch has folded back
on itself, and the continuation goes on through it
([The extinguished branch](../theory/flamelets.md#the-extinguished-branch)). If the burning
branch cools to the frozen mixture without turning, `reason` is `"monotonic"` ([Preheated streams](../theory/flamelets.md#preheated-streams)).

| Option | Meaning | Default |
|---|---|---|
| `chi_start` | first \(\chi_{st}\) (1/s), and the lower limit of every branch | 0.01 |
| `chi_max` | upper limit of \(\chi_{st}\) (1/s) | 10<sup>6</sup> |
| `past_extinction` | the extinguished branch ends beyond this multiple of the extinction \(\chi_{st}\) | 3 |
| `settings` | `ContinuationSettings`: step sizes and tolerances, below | |

The same defaults trace both validation cases, a 10-species hydrogen mechanism and the 96-species
FFCM-2, without tuning. `ContinuationSettings` holds the rest:

| Setting | Meaning | Default |
|---|---|---|
| `ds_initial`, `ds_min`, `ds_max` | arc-length step: first, smallest before giving up, largest | 0.1, 10<sup>-6</sup>, 0.5 |
| `weight_Y` | weight of the mass fractions' RMS against \(\ln\chi_{st}\) in the arc length | 10 |
| `max_dT` | a step that changes the temperature by more than this anywhere (K) is halved | 50 |
| `max_angle` | a step whose tangent turns by more than this (rad) is halved, and a step grows only if it turned by less than half of it | 0.1 |
| `max_newton`, `fast_newton` | corrector iterations before a step is rejected; at or below which the step grows by 1.5 | 8, 3 |
| `rtol`, `atol` | convergence of every mass fraction | 10<sup>-7</sup>, 10<sup>-10</sup> |
| `max_steps` | continuation steps | 2000 |

`max_angle` keeps the steps short where the S-curve turns and lets them grow where it is straight.
At the default 0.1 rad, the hydrogen case has 17 flamelets within 1% of the extinction
\(\chi_{st}\), and the methane case 14. The flamelet closest to the turning point is within
0.002% of it. Without the limit, both cases have one flamelet within 1%. For the hydrogen case,
`max_angle = 0.2` gives 6 and `max_angle = 0.05` gives 23, and the runtime grows with the flamelet
count.

![The hydrogen flame's S-curve, and its flamelets near extinction for three values of max_angle](../images/max-angle-light.svg#gh-light-mode-only)
![The hydrogen flame's S-curve, and its flamelets near extinction for three values of max_angle](../images/max-angle-dark.svg#gh-dark-mode-only)

The hydrogen case on 201 nodes: the whole S-curve at the default `max_angle` (left), and its
flamelets within 3% of the extinction \(\chi_{st}\) for three values of `max_angle`. Each marker
is a flamelet the continuation converged; the vertical line is the extinction point
`fold_from_points` locates between them.

## Results

`s_curve` returns an `SCurve`:

- `curve.points`: the converged flamelets, along the burning branch to extinction, down the
  unstable branch, then along the extinguished branch from low to high \(\chi_{st}\). Each `Point`
  has `chi_st`, the interior mass fractions `Y` (nodes by species) and `branch`: `BURNING` (0),
  `UNSTABLE` (1) or `EXTINGUISHED` (2), constants of `chemtab.solvers.counterflow_zspace`.
- `curve.branch(b)`: the points of one branch.
- `curve.T`: the temperature of each flamelet on the whole grid, boundaries included.
- `curve.reason`: why the continuation of the burning and unstable branches stopped.
- `problem.op.full(point.Y)` adds the boundary nodes to the mass fractions.

![Mass fractions of H2O, OH, and H2 against mixture fraction along the S-curve](../images/flamelet-species-light.svg#gh-light-mode-only)
![Mass fractions of H2O, OH, and H2 against mixture fraction along the S-curve](../images/flamelet-species-dark.svg#gh-dark-mode-only)

Mass fractions of the `h2-air` preset's flamelets, 6 of the burning branch (solid) and 6 of the
unstable branch (dashed), evenly spaced in \(\ln \chi_{st}\), and one of the extinguished branch
(dotted), the vertical line at \(Z_{st}\). \(Y_{H_2O}\) is the preset's progress variable. On the
extinguished branch \(Y_{H_2}\) is the mixing line and the products are zero.

`fold_from_points(curve.points, values)` locates the extinction turning point between the computed
points, by a parabola through the three points around the largest \(\chi_{st}\) of the burning
and unstable branches, and returns
\(\ln \chi_{st}\) and the given quantity (for example the peak temperature) there.

## Another dissipation-rate profile

`profile` replaces the erfc form of \(\chi(Z)\), for example by one measured in a counterflow flame:

```python
import numpy as np

Z_data, shape_data = ...  # chi(Z)/chi_st on a grid of your own


def measured(Z, Z_st):
    return np.interp(Z, Z_data, shape_data)


problem = CounterflowZspaceProblem(gas, fuel, air, 101325.0, 201, profile=measured)
```

The function must return 1 at \(Z_{st}\) for `chi_st` to keep its meaning. The
[validation](../validation.md) uses this to show that the profile accounts for the differences from
counterflow flames.
