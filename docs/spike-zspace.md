# Spike: steady flamelets in mixture-fraction space (chemtab#1)

Decision 9 of [design.md](design.md): does a steady flamelet solver in `Z` with
pseudo-arclength continuation in `chi_st` trace the whole S-curve robustly, without
per-fuel tuning? **Verdict: passed.** On H2/N2-air and on methane-air with FFCM-2 the
solver traces the stable branch, the extinction turning point and the unstable branch in
one pass with identical settings, converges in `Z` to 0.01% in extinction `chi_st` by
201 nodes, and lands within 0.6% of Cantera's counterflow extinction `chi_st` and 3 K of
its extinction temperature; the residual differences are the prescribed `chi(Z)`, shown
by rerunning with the counterflow's own `chi(Z)`.

## Method

`chemtab.sources.zspace` solves the flamelet equations with unity Lewis number,

    chi(Z)/2 d2Y_k/dZ2 + omega_k / rho = 0,    Y(0) = Y_oxidizer,  Y(1) = Y_fuel,

with the specific enthalpy linear in `Z` and `chi(Z) = chi_st f(Z)/f(Z_st)`,
`f(Z) = exp(-2 [erfc^-1(2Z)]^2)`. The unknowns are all mass fractions at the interior
nodes of a fixed `Z` grid (three-point second difference on a grid clustered around
`Z_st`); `T` follows from `h(Z)` and `Y`. Cantera supplies the rates, `ddCi` and `ddT`
derivatives (third-body and falloff terms included) and the thermodynamics; the
analytic Jacobian, through `T(h, Y)` and `rho(T, Y)`, is block tridiagonal and is
factored with SuperLU together with the arclength row. The parameter is
`lambda = ln(chi_st)`; the arclength weights the state by its RMS over the nodes.

The S-curve starts at `chi_st = 0.01 1/s` from the equilibrium profile (damped Newton,
pseudo-transient steps when Newton stalls), continues through the turning point and
down the unstable branch, and stops when `chi_st` falls back below 0.01 1/s or the
flamelet is within 1 K of the mixing solution. Steps grow after fast corrector
convergence and halve on failure or when `T` moves by more than 50 K anywhere. The
extinction point is the vertex of a parabola through the three points around the
largest `chi_st`. **Every setting is the same for both fuels**; the only case input is
mechanism, streams and pressure.

The reference is Cantera's `CounterflowDiffusionFlame` with unity Lewis number
(`unity-Lewis-number` transport), traced by two-point control as in Mallard's
`tools/docs/flamelet.py`: control temperatures stepped down, every solution kept whose
`C_st` falls. Its `chi_st` is `2 D |dZ/dx|^2` at `Z_st`, `D = lambda/(rho cp)`, Bilger's
`Z`. The source of `C` is `sum_k W_k wdot_k` over `C`'s species at `Z_st`
(`C = Y_H2O` for hydrogen; `Y_CO2 + Y_CO + Y_H2O + Y_H2` for methane).

## Cases

| | Fuel | Oxidizer | Mechanism | `Z_st` |
|---|---|---|---|---|
| `h2` | H2/N2 1:1 by mole, 300 K | air, 300 K | `h2o2.yaml` (Cantera), 10 species | 0.3042 |
| `ch4` | CH4, 300 K | air, 300 K | FFCM-2, 96 species, 1054 reactions | 0.0552 |

Both at 1 atm. FFCM-2: Y. Zhang, W. Dong, L. Vandewalle, R. Xu, G.P. Smith and H. Wang,
Foundational Fuel Chemistry Model Version 2.0 (FFCM-2), 2023. Official source:
<https://web.stanford.edu/group/haiwanglab/FFCM2/docs/Download>, file
`FFCM2_model.yaml` (the optimized model in Cantera YAML; its header dates it July 2023,
the server's Last-Modified is 2024-05-16; the page gives no version number beyond
"2.0"), downloaded 2026-11-30, 210,587 bytes, sha256
`dde5fb1e2cd5f6dfacb11343ea9a6936bf91ea7cdfb9a69cbc95557afa0c3719`. It is bundled as
`src/chemtab/data/ffcm2.yaml`, unchanged below a 9-line header.

## Results

![S-curves](spike-zspace/s_curves.svg)

Peak temperature and source of `C` at `Z_st` against `chi_st`: the Z-space solver with
the erfc profile (solid), the same solver with the counterflow's own `chi(Z)` (dashed),
and the Cantera counterflow flames (circles).

Extinction (turning point of `chi_st`; for both sources the vertex of a parabola through
the three points around the largest `chi_st`), Z-space at 201 nodes:

| | Cantera counterflow | Z space, erfc `chi(Z)` | difference | Z space, counterflow's `chi(Z)` | difference |
|---|---|---|---|---|---|
| H2/N2: `chi_st` (1/s) | 2774 | 2758 | -0.60% | 2777 | +0.09% |
| H2/N2: `T_max` (K) | 1246 | 1244 | -2.6 K | 1244 | -1.9 K |
| CH4: `chi_st` (1/s) | 29.28 | 29.38 | +0.35% | 29.21 | -0.26% |
| CH4: `T_max` (K) | 1789 | 1790 | +1.0 K | 1789 | -0.2 K |

The H2/N2 counterflow reproduces the documented values (Mallard's `flamelet.md` section 2:
extinction at 2777 1/s and 1246 K, stable branch from 0.32 1/s, unstable branch back to
0.52 1/s at 986 K, `C_st` = 0.059): here 2774 1/s and 1246 K, from 0.32 1/s, back to
0.47 1/s at 985 K with `C_st` = 0.059. The Z-space unstable branch passes 0.52 1/s at
986 K with `C_st` = 0.060.

Along the stable branch, at the counterflow's `chi_st`, the Z-space peak temperature is
within 1.6% (H2/N2, 20 K) and 0.7% (CH4, 13 K) of the counterflow's, and the source of
`C` at `Z_st` within 2.4% and 4.6%. The unstable branches agree as closely: for methane
the counterflow's last flamelet (0.51 1/s, 1326 K, `C_st` = 0.133) sits on the Z-space
curve (0.47 1/s, 1322 K, `C_st` = 0.134).

The Z-space continuation goes on below the counterflow's last point, to the stopping
value 0.01 1/s (892 K for H2/N2, 1154 K for methane), where Cantera's two-point control
stalls (its `C_st` stops falling). Corrector failures were rare and recovered by halving
the step: 6 of 83 steps (H2/N2) and 5 of 91 (CH4) at 201 nodes.

### Why the two differ: the prescribed chi(Z)

With unity Lewis number the counterflow flame *is* a `Z`-space flamelet, with its own
`chi(Z)` instead of the erfc profile (the convective and diffusive terms of each species
reduce to `rho chi/2 Y''` exactly, and the enthalpy is linear in `Z`). Two checks show
that the profile accounts for the differences:

- **Each counterflow flamelet solves the Z-space equations with its own chi(Z).**
  Interpolating a stored counterflow
  state onto the 201-node `Z` grid and converging the Z-space equations at its own `chi_st`,
  with its own `chi(Z)/chi_st`, moves `T` by at most 3.7 K (H2/N2, 17 flamelets from both
  branches) and 3.1 K (CH4, 13 flamelets away from the turning point), mostly the
  interpolation from the counterflow's grid. The exception is the fold itself: at fixed
  `chi_st`, `dT/dchi_st` is unbounded there; the methane flamelet 0.3% below the
  extinction `chi_st` moves 9.5 K, and the extinction flamelet itself has no solution at
  fixed `chi_st` on the `Z` grid (whose turning point with that profile, 29.21 1/s, is
  0.2% below the counterflow's).
- **Rerunning the S-curve with the counterflow's chi(Z) at extinction moves the
  extinction point onto the counterflow's:** the extinction `chi_st` differences
  fall from -0.60% to +0.09% (H2/N2) and from +0.35% to -0.26% (CH4), and the curves
  overlap the counterflow's (dashed in the figure). What remains is that the counterflow's
  `chi(Z)` shape changes along the S-curve while a prescribed one cannot.

![chi profiles](spike-zspace/chi_profiles.svg)

The counterflow's `chi(Z)/chi_st` is close to the erfc form near `Z_st` but varies by
density away from it and along the S-curve; for methane, with `Z_st` = 0.055 in the tail of
the profile, the ratio of the peak to `chi_st` is 15 against erfc's 12.8. A single
prescribed shape cannot follow that, so the Z-space curve is a slightly different, still
consistent, one-parameter family. The design's position (section 3.5) stands: the
counterflow comparison is a consistency check within a band, not an identity.

### Z-grid convergence

Same settings, `Z` grids of 51 to 401 nodes:

| Nodes | H2/N2 extinction `chi_st` (1/s) | `T_max` (K) | `T_max` at `chi_st` = 1 (K) | CH4 extinction `chi_st` (1/s) | `T_max` (K) | `T_max` at `chi_st` = 1 (K) |
|---|---|---|---|---|---|---|
| 51 | 2760.1 | 1243.51 | 1957.13 | 29.463 | 1788.27 | 2043.89 |
| 101 | 2758.1 | 1243.69 | 1956.66 | 29.400 | 1789.63 | 2044.04 |
| 201 | 2757.5 | 1243.71 | 1956.82 | 29.385 | 1789.90 | 2044.20 |
| 401 | 2757.4 | 1243.71 | 1956.86 | 29.381 | 1789.95 | 2044.21 |

From 201 to 401 nodes the extinction `chi_st` moves by 0.004% (H2/N2) and 0.012% (CH4),
`T_max` by under 0.1 K; at 101 nodes the errors are 0.03% and 0.06%, and 51 nodes already
gives 0.1% and 0.3%. The number of continuation steps does not grow with the grid. The
extinction estimate depends on the step size near the fold as well: with the largest step
cut from 0.5 to 0.1, the H2/N2 extinction `chi_st` at 201 nodes moves by 0.1% (2757.5 to
2754.6 1/s). The test suite re-converges every stored H2/N2 flamelet (101 nodes) on a grid
with every cell halved and finds `T` moving by under 1.5 K.

### Runtime

Wall-clock times, single-threaded Python under `nice` on a shared machine whose load
average was 80 to 140 on 14 cores throughout, so they are upper bounds that vary by up to
2x between runs:

| | Z space, 101 nodes | Z space, 201 nodes | Cantera counterflow (stable from the start strain, fold, unstable) |
|---|---|---|---|
| H2/N2 (10 species) | 3.9 s | 6.1 s | 33 s |
| CH4, FFCM-2 (96 species) | 296 s | 348 to 642 s | 3,630 s |

The Z-space times cover the whole curve from 0.01 1/s; the counterflow's cover a shorter
range (from 0.32 1/s for H2/N2, 2.1 1/s for methane, down to where two-point control
stalls). For FFCM-2 the cost is the per-node Python loop over Cantera calls (state, rates,
`ddCi`, `ddT` at every node and Newton iteration, about 80 steps of 3 to 5 iterations);
batching those calls or reusing Jacobians across iterations are the obvious next savings,
not needed for the decision.

## What this does not show

- One pressure (1 atm), 300 K streams, two fuels. No low-temperature-chemistry fuel, so no
  S-curve with more than one turning point has been traced (the continuation handles any
  number, but that is untested).
- The unstable branch is followed to the stopping value 0.01 1/s; the ignition turning
  point and the lower branch were not sought.
- The grid is fixed and clustered by a rule in `Z_st` only; no adaptive grid was needed
  here, but stiffer flames (higher pressure, preheated streams) are untested.
- The counterflow reference is Cantera's own two-point continuation, not experiment; with
  unity Lewis number both solve the same model, so the comparison tests the solver and
  the `chi(Z)` assumption, not the unity-Lewis model.
- The chi(Z) reproduction check fails, as it must, at the fold itself (no fixed-`chi_st`
  solution there); the S-curve with the counterflow's profile covers that point instead.
- Runtimes are wall-clock on a heavily loaded machine.

## Reproduce

```bash
uv venv && uv pip install -e ".[dev]"
uv run python tools/spike_zspace.py counterflow h2 ch4   # Cantera references (about 1 h for ch4)
uv run python tools/spike_zspace.py zspace h2 ch4        # S-curves and grid study (about 40 min)
uv run python tools/spike_zspace.py shape h2 ch4         # S-curve with the counterflow's chi(Z)
uv run --extra dev python tools/spike_zspace.py figures  # the two SVGs from the JSON files
uv run --extra dev pytest                                 # about 10 s
```

The data behind the figures and tables are in `docs/spike-zspace/*.json`.
