# FPI tables

The `fpi` model tabulates premixed flames: at each mixture fraction \(Z\), the states through one
freely propagating flame of the streams mixed there, from the unburnt mixture to the burnt gas.
Its table has the same axes, fields and lookup as an [FPV table](fpv-tables.md): \(Z\), \(S_Z\)
and \(\Lambda = (C - C_{\min}) / (C_{\max} - C_{\min})\) at \((Z, S_Z)\). Only what
\(\Lambda\) means differs: the progress through a premixed flame at that \(Z\), not a place on an
S-curve. The source is `premixed_cantera`, Cantera's `FreeFlame`.

## From the command line

```bash
chemtab init ch4-air-fpi       # writes chemtab.toml, premixed methane and air with FFCM-2
chemtab run chemtab.toml       # solves the flames, builds, writes and checks ch4_fpi.h5
```

`run` reports the flames, the flammability limits reached and the checks:

```text
solving free premixed flames over the equivalence ratio, at 101 levels of progress, with ffcm2.yaml
  flame burns: S_L = 0.2822 m/s, T_b = 2225 K (69 s)
  phi = 0.9524
  flame burns: S_L = 0.2801 m/s, T_b = 2192 K (5 s)
  phi = 0.907
  flame burns: S_L = 0.2725 m/s, T_b = 2145 K (5 s)
  ...
  phi = 1.679
  flame rejected: S_L = 0.04882 m/s, T_b = 1788 K (15 s)
  off-table phi = 0.5239
  flame burns: S_L = 0.05498 m/s, T_b = 1528 K (9 s)
  ...
  grid 1: Z 17, SZ 9, LAMBDA 17 nodes, largest error 0.42 (Y_OH)
  grid 2: Z 59, SZ 31, LAMBDA 55 nodes, largest error 0.037 (OMEGA_C)
  grid 3: Z 87, SZ 40, LAMBDA 79 nodes, largest error 0.016 (OMEGA_C)
  grid 4: Z 96, SZ 43, LAMBDA 90 nodes, largest error 0.0095 (OMEGA_C)
  peak memory 0.69 GiB
  26 free flames, phi 0.5175 to 1.669 (Z 0.02933 to 0.0888), each at 101 levels of progress
  flame speed 0.0502 to 0.282 m/s, the fastest at phi = 1
  flammability limits reached at phi = 0.5175 and 1.669; beyond them, the limit flames mixed with the pure streams (branch mixing)
  every state kept; C adjusted to rise through each flame in 0 of 4128 columns, by at most 0% of the range of C
  interpolation error, the largest relative to each field's range:
    OMEGA_C 0.0095, HRR 0.009, Y_OH 0.0075, Y_H2 0.0043, RHO0 0.0037, GAMMA0 0.0031
    Y_CO 0.0031, Y_H2O 0.0027, KAPPA 0.0026, C_MAX 0.0026, CP 0.0024, T0 0.0024
    MU 0.0022, Y_CO2 0.0021, R 0.0005, E0 0.00032, C_MIN 1.3e-08
  not controlling the grid's placement:
    A_KAPPA_CP 0.098, T_A 0.049, A_GAMMA 0.016, A_MU 0.011
  off-table state at progress = 0.9968, Z = 0.07765, phi = 1.442: T0 within 0.34% of its peak, within 0.5%
wrote ch4_fpi.h5; it passes every check of the table format, but Mallard does not read yet
  the fpi model
```

The build took 11 minutes on one core and 0.69 GiB, most of it the 26 flames and the 25 off-table
flames between them. The table passes every check of the format; Mallard reads it once
mallard#1661 lands.

## The flames

```toml
[source]
type = "premixed_cantera"
pressure = 101325.0

[table]
model = "fpi"
```

The source mixes the two streams at each equivalence ratio \(\phi\), adiabatically, which puts the
flame at \(Z = \phi Z_{st} / (1 - Z_{st} + \phi Z_{st})\). It solves the stoichiometric flame
first, then continues in \(\phi\) outward, lean and rich, each flame from the last, in steps of
`phi_factor`, until a flame fails to converge, stops burning, or is slower than
`min_flame_speed`. It then bisects in \(\phi\) between the last flame that burns and the first
that does not, until the two lie within 1%: that side's limit is reached. An adiabatic
one-dimensional flame burns far past the limits observed in experiments, ever slower and thicker, where heat loss puts a real flame out. `min_flame_speed` (5 cm/s by default)
stands for that heat loss, so the limits reached are near the observed ones.

| Key | Meaning | Default |
|---|---|---|
| `source.pressure` | pressure (Pa) | required |
| `source.transport` | `"unity-lewis"`, `"mixture-averaged"` or `"multicomponent"` | `"unity-lewis"` |
| `source.width` | the flame's domain (m) | 0.03 |
| `source.levels` | the levels of progress each flame is resampled onto | 101 |
| `source.phi_factor` | the continuation's first step in \(\phi\), a factor | 1.05 |
| `source.min_flame_speed` | a flame slower than this (m/s) counts as beyond the limit | 0.05 |
| `source.phi_min`, `source.phi_max` | the continuation stops here even where flames still burn | 0.2, 5 |

For the `ch4-air-fpi` preset (methane and air at 300 K and 1 atm, FFCM-2), the continuation solves
26 flames, from \(\phi\) = 0.518 to 1.669 (\(Z\) = 0.0293 to 0.0888, \(Z_{st}\) = 0.0552).
Both limits are where the flame slows to 5 cm/s; the flammability limits of methane in air measured
in experiments are about 0.5 and 1.67. The fastest flame, at \(\phi\) = 1, burns at 28.2 cm/s.

![Flame speed against the equivalence ratio, and temperature against C at the levels of progress of three flames](../images/premixed-flames-light.svg#gh-light-mode-only)
![Flame speed against the equivalence ratio, and temperature against C at the levels of progress of three flames](../images/premixed-flames-dark.svg#gh-dark-mode-only)

The `ch4-air-fpi` preset's flames. Left: the flame speed of every flame the continuation solves,
and of the off-table flame between every two (squares), the limits reached dashed. Right: \(T\)
against \(C\) at the 101 levels of progress of the leanest, stoichiometric and richest flames.
The levels gather where \(T\) rises at little change of \(C\), at the stoichiometric flame's
burnt end; the richest flame's \(T\) falls slightly at its burnt end while \(C\) still rises.

### Levels of progress

Each flame is resampled onto levels of its own progress, shared by every flame, so that state
\(k\) of the source is level \(k\) of every flame. A flame's progress is the cumulative
\(|dC|\) from its unburnt end, normalized to 1 at its burnt end: where \(C\) rises it is \(C\)'s
normalized rise, and where \(C\) falls back it keeps rising, so no part of the flame is dropped.
The levels are equally spaced in the flames' mean arc length in (progress, normalized temperature).
They gather where the temperature still rises while \(C\) barely changes, at the burnt end, where
levels equally spaced in \(C\) would leave most of that rise between two of them.

Each \(Z\) column of the table is then one flame, ordered by its progress. That is the only part of
the pipeline that differs from FPV (`chemtab.fpv.Ordering`): the beta PDF in \(Z\), the remap to
\(\Lambda\), the grid's placement and the writer are the same. Where \(C\) falls back through a
flame, the remap adjusts it to rise, as at a fold of an S-curve, and `run` reports by how much.

## Outside the flammability limits

No flame exists outside the limits reached, and every state of the table is a real one. There,
each level of the limit flame is mixed with the pure stream, the oxidizer below the lean limit and
the fuel above the rich one, at constant enthalpy, to each node's \(Z\): \(Y\) and \(h\) linear
between the two, and \(T\) from them. These are the states a solver reaches when burnt gas from
the limit flame mixes into fluid too lean or too rich to burn, and their source terms are exact for
them. Their nodes are labeled branch `mixing` in `result.report.columns`; 24 nodes on each side,
uniform below the lean limit and clustered at the rich one above it. `C_MAX` falls to 0 with them
at \(Z = 0\) and \(Z = 1\), where only a stream exists.

## The off-table check

The check compares, at \(S_Z = 0\) and each state's own \(Z\) and \(C\), the table's \(T_0\) with
states it never saw, column by column, relative to each column's peak temperature:

- a flame at the geometric mean of every two neighbors' \(\phi\), at its own \(Z\), at the levels
  and halfway between them;
- every solved flame halfway between two levels;
- the mixing states halfway between the nodes outside the limits.

As for FPV, the grid is placed again while the check misses 0.5%. When it still misses, `run` names
what to change: `phi_factor` when the failing state is a flame between two solved ones, `levels`
when it lies between two levels of a solved flame.

![T0 and the source of C of the fpi table at zero variance over Z and Lambda, and the off-table error of every column](../images/fpi-table-light.svg#gh-light-mode-only)
![T0 and the source of C of the fpi table at zero variance over Z and Lambda, and the off-table error of every column](../images/fpi-table-dark.svg#gh-dark-mode-only)

The `ch4-air-fpi` preset's table, placed at 96 by 43 by 90 nodes. Left and middle: \(T_0\) and
\(\dot\omega_C\) at \(S_Z = 0\) over \((\tilde Z, \Lambda)\), \(\tilde Z\) up to 0.2 of its
range [0, 1], the flammability limits reached dashed; outside them, the limit flames mixed with the
pure streams. Right: the largest error of \(T_0\) in every column the off-table check compares,
relative to the column's peak temperature. The worst, 0.34%, is the off-table flame at
\(\phi\) = 1.44 at its burnt end; the mixing states between the nodes outside the limits miss by
at most 0.08%.

## What the table holds

Every field of an [FPV table](fpv-tables.md#what-the-table-holds), and on \((Z, S_Z)\), beta-averaged
like every other field:

| Field | On | Units | Meaning |
|---|---|---|---|
| `SL` | \(Z, S_Z\) | m/s | laminar flame speed; 0 outside the flammability limits |
| `DELTA_L` | \(Z, S_Z\) | m | thermal thickness \((T_b - T_u) / \max \lvert dT/dx \rvert\); outside the limits, the limit flame's |

The model tag is `fpi`, and `/model_data` holds `flame = "free"` and `flammability`, the limits
reached in \(Z\), besides FPV's progress variable, streams and \(Z_{st}\). `chemtab check` checks
them. Mallard does not read `fpi` tables yet (mallard#1661); `run` and `check` say so.

## From Python

```python
from chemtab import api
from chemtab.config import PRESETS, parse

result = api.build(parse(PRESETS["ch4-air-fpi"]))
flames = result.states  # levels of progress on the flames' Z, labeled by phi, SL and DELTA_L
flames.columns["SL"]  # the flame speed of each flame (m/s)
result.report.columns["branch"]  # per node of Z: 0 for a flame, -1 for mixing
```
