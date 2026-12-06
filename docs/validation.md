# Validation

With unity Lewis numbers, a counterflow diffusion flame is an exact flamelet in mixture-fraction
space, with its own \(\chi(Z) = 2 D |\nabla Z|^2\), \(D = \lambda/(\rho c_p)\). Cantera's
`CounterflowDiffusionFlame` with unity-Lewis-number transport, traced along its S-curve by
two-point control, is therefore an independent reference for chemtab's solver: the two differ only
through the shape of \(\chi(Z)\), which chemtab prescribes ([Theory](theory/flamelets.md#the-scalar-dissipation-rate)).

## Cases

| Case | Fuel | Oxidizer | Mechanism | \(Z_{st}\) |
|---|---|---|---|---|
| H2/N2 | H2/N2 1:1 by mole, 300 K | air, 300 K | `h2o2.yaml`, 10 species | 0.3042 |
| CH4 | CH4, 300 K | air, 300 K | FFCM-2, 96 species | 0.0552 |

Both at 1 atm. The progress variable \(C\), plotted below, is \(Y_{H_2O}\) for
hydrogen and \(Y_{CO_2} + Y_{CO} + Y_{H_2O} + Y_{H_2}\) for methane. chemtab uses 201 nodes in
\(Z\) and the default settings for both cases; the counterflow's \(\chi_{st}\) is evaluated at
\(Z_{st}\) on its own grid.

## S-curves

![S-curves of both cases against Cantera's counterflow flames](images/s-curves-light.svg#gh-light-mode-only)
![S-curves of both cases against Cantera's counterflow flames](images/s-curves-dark.svg#gh-dark-mode-only)

Peak temperature and progress variable \(C\) at \(Z_{st}\) against \(\chi_{st}\). Each small filled
marker is one flamelet chemtab solved, with the erfc \(\chi(Z)\): burning branch (circles, solid),
unstable branch (squares, dashed) and extinguished branch (triangles, dotted). The thin lines only
join neighbors; nothing is fitted or extrapolated. The open circles are the Cantera counterflow
flames, the independent reference.

The counterflow flames cover less of the curve. Strain scaling starts the burning branch from a flame
on a fixed domain, 10 cm for H2/N2 and 2 cm for CH4, at 0.32 and 2.1 1/s, and two-point control stops
on the unstable branch near 0.47 and 0.43 1/s, where it no longer converges. Lower \(\chi_{st}\)
needs a domain wider in proportion to \(\chi_{st}^{-1/2}\), 10 times wider for each factor of 100,
with the grid to match. chemtab's flamelets below that, down to 0.01 1/s, are each solved the same way
as the rest. The reference does not compute the extinguished branch; it is chemtab's alone.

Along the burning branch, at the counterflow's \(\chi_{st}\), chemtab's peak temperature is within
20 K (1.6%, H2/N2) and 13 K (0.7%, CH4) of the counterflow's, and the source of \(C\) at \(Z_{st}\)
within 2.4% and 4.6%. On the unstable branch the last counterflow methane flamelet, at 0.51 1/s,
1326 K and \(C_{st} = 0.133\), lies on chemtab's curve, which passes 0.47 1/s at 1322 K with
\(C_{st} = 0.134\). chemtab continues the unstable branch down to \(\chi_{st} = 0.01\) 1/s.

The unstable branch reaches 0.01 1/s with no ignition turning point, so chemtab computes the
extinguished branch from the mixing solution at 0.01 1/s and continues it to three times the
extinction \(\chi_{st}\) ([Theory](theory/flamelets.md#the-extinguished-branch)). With streams at
300 K it is frozen: at 201 nodes its temperature differs from the mixing solution's by at most
3.5e-10 K (H2/N2) and 1.2e-10 K (CH4).

## Extinction

The extinction point is the turning point of \(\chi_{st}\), located for both solvers by a parabola
through the three points around the largest \(\chi_{st}\).

| | Counterflow | chemtab, erfc \(\chi(Z)\) | Difference | chemtab, counterflow's \(\chi(Z)\) | Difference |
|---|---|---|---|---|---|
| H2/N2: \(\chi_{st}\) (1/s) | 2775 | 2755 | −0.72% | 2776 | +0.03% |
| H2/N2: \(T_{max}\) (K) | 1245 | 1243 | −2.1 K | 1244 | −1.2 K |
| CH4: \(\chi_{st}\) (1/s) | 29.29 | 29.38 | +0.29% | 29.20 | −0.30% |
| CH4: \(T_{max}\) (K) | 1790 | 1791 | +0.3 K | 1790 | −0.7 K |

With the counterflow's own \(\chi(Z)\) the differences in extinction \(\chi_{st}\) fall to 0.03% and
0.3%:

![The turning point of both cases with the erfc and the counterflow's chi(Z)](images/extinction-zoom-light.svg#gh-light-mode-only)
![The turning point of both cases with the erfc and the counterflow's chi(Z)](images/extinction-zoom-dark.svg#gh-dark-mode-only)

The turning point on a linear axis: chemtab's flamelets with the erfc \(\chi(Z)\) and with the
counterflow's \(\chi(Z)\) at extinction, against the Cantera counterflow flames. What remains is that
the counterflow's profile changes along the S-curve, while a prescribed one cannot:

![Scalar dissipation rate profiles of the counterflow flames and the erfc profile](images/chi-profiles-light.svg#gh-light-mode-only)
![Scalar dissipation rate profiles of the counterflow flames and the erfc profile](images/chi-profiles-dark.svg#gh-dark-mode-only)

\(\chi(Z)/\chi_{st}\) of the counterflow flames along the S-curve and the erfc profile. The
counterflow's profile follows the erfc form near \(Z_{st}\) and departs from it with the density
elsewhere. For methane, with \(Z_{st}\) in the tail of the profile, its peak is 15 times
\(\chi_{st}\) against 12.8 for the erfc form.

A second check: each counterflow flamelet, interpolated onto chemtab's grid and converged with the
\(Z\)-space equations at its own \(\chi_{st}\) and its own \(\chi(Z)\), changes temperature by at
most 3.7 K (H2/N2, 17 flamelets on both branches) and 3.1 K (CH4, 13 flamelets), mostly the
interpolation from the counterflow's grid. Near the turning point the temperature is infinitely
sensitive to \(\chi_{st}\), and the methane flamelet 0.3% below extinction moves by 9.5 K.

## Grid convergence

The same cases on grids of 51 to 401 nodes, with the default settings:

| Nodes | H2/N2 extinction \(\chi_{st}\) (1/s) | \(T_{max}\) (K) | \(T_{max}\) at \(\chi_{st} = 1\) 1/s (K) | CH4 extinction \(\chi_{st}\) (1/s) | \(T_{max}\) (K) | \(T_{max}\) at \(\chi_{st} = 1\) 1/s (K) |
|---|---|---|---|---|---|---|
| 51 | 2757.5 | 1242.77 | 1957.13 | 29.447 | 1789.72 | 2043.89 |
| 101 | 2755.3 | 1243.04 | 1956.66 | 29.393 | 1790.49 | 2044.04 |
| 201 | 2754.7 | 1243.06 | 1956.82 | 29.379 | 1790.70 | 2044.20 |
| 401 | 2754.5 | 1243.07 | 1956.86 | 29.376 | 1790.82 | 2044.21 |

From 201 to 401 nodes the extinction \(\chi_{st}\) changes by 0.007% (H2/N2) and 0.010% (CH4), and
\(T_{max}\) by at most 0.12 K. The test suite also re-converges the hydrogen flamelets on a grid
with every cell halved, and requires the temperature to change by less than 1.5 K.

![Change of the extinction chi_st and of the peak temperature at 1 1/s from each grid to 401 nodes](images/grid-convergence-light.svg#gh-light-mode-only)
![Change of the extinction chi_st and of the peak temperature at 1 1/s from each grid to 401 nodes](images/grid-convergence-dark.svg#gh-dark-mode-only)

The table above as the change from each grid to 401 nodes: the extinction \(\chi_{st}\) (left)
converges at second order in the node spacing, and \(T_{max}\) at \(\chi_{st} = 1\) 1/s (right) is
within 0.32 K from 51 nodes on.

## The table between flamelets

An fpv table interpolates between the flamelets it was built from. Its build checks it against
every flamelet and against one more the source solves halfway in \(\ln \chi_{st}\) between every
two neighbors on the burning and unstable branches. Each is compared at its own \(Z\) and \(C\)
with the table's \(T_0\) at \(S_Z = 0\). Where \(C\) labels the state, the table must match
its temperature within 0.5% of its peak. Where \(C\) folds back, it must stay within twice the
bound no \((Z, C)\) table can beat there. When it misses, the grid is placed again, tighter
([FPV tables](guide/fpv-tables.md)).

![Flamelets solved between the ch4-air table's flamelets, and the table's error at each](images/off-table-light.svg#gh-light-mode-only)
![Flamelets solved between the ch4-air table's flamelets, and the table's error at each](images/off-table-dark.svg#gh-dark-mode-only)

The `ch4-air` preset's table (FFCM-2, counterflow zspace source), with the 118 flamelets the check
solves between its 142 (left), and each state's error by the check's own measure (right). The
extinguished branch, frozen mixing that the table holds exactly at \(\Lambda = 0\) (errors below
\(10^{-9}\)), is left out of the right panel. Where \(C\) labels the states, the largest error
is 0.23%, so the first placement passes and is kept (297 × 170 × 543 nodes). The `h2-air`
preset's first placement misses, by 0.76% at 86 1/s on the burning branch, and its grid is placed
again ([the run's output](guide/fpv-tables.md)). Most of the unstable
branch, and the burning branch's last flamelets before extinction, miss by up to 10.8% where
\(C\) folds back, within twice the 6.2% bound
([the single-valuedness limit](theory/tables.md#the-single-valuedness-limit)).

## Limits of this validation

- One pressure, 1 atm, and stream temperatures of 300 K.
- No fuel with low-temperature chemistry, so no S-curve with more than one turning point.
- The reference is a solution of the same unity-Lewis model, which tests the solver and the
  prescribed \(\chi(Z)\), not the model against experiment.

## Reproducing

```bash
uv pip install -e ".[dev]"
uv run python tools/docs/validate_counterflow_zspace.py counterflow_cantera h2 ch4  # Cantera counterflow references
uv run python tools/docs/validate_counterflow_zspace.py counterflow_zspace h2 ch4   # chemtab S-curves, grid convergence
uv run python tools/docs/validate_counterflow_zspace.py shape h2 ch4                # chemtab with the counterflow's chi(Z)
uv run python tools/docs/counterflow_zspace_figures.py                              # the S-curve and extinction figures
uv run python tools/docs/validation_figures.py                                      # grid convergence, the table between flamelets
```

The methane counterflow reference takes about an hour; the data are in `tools/docs/data/`.
