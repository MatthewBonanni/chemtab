# FPV tables

chemtab writes flamelet/progress-variable (FPV) tables in
[Mallard's table format](https://github.com/MatthewBonanni/mallard/blob/main/docs/design/table_format.md):
the `fpv` model with Saghafian's compressible `saghafian2015` thermodynamics, on the axes \(Z\),
\(S_Z\) (the normalized variance of \(Z\)) and \(\Lambda\) (the normalized progress variable).
[Theory](../theory/tables.md) explains each step.

## From the command line

```bash
chemtab init h2-air            # writes chemtab.toml, a diluted hydrogen flame in air
chemtab run chemtab.toml       # solves the S-curve, builds, writes and checks h2_fpv.h5
chemtab info h2_fpv.h5         # tags, axes, fields and provenance
chemtab check h2_fpv.h5        # every check of Mallard's table format
```

`chemtab init ch4-air` writes a methane flame with the bundled FFCM-2 instead. `run` reports the
flamelets as it solves them, the three branches of the S-curve and the extinction point, the grid,
the remap, the checks and the time each phase took (the rows of each flamelet are cut short here):

```text
chemtab 0.1.0
  Input              chemtab.toml
  Mechanism          h2o2.yaml: 10 species, 29 reactions

== Case ====================================================================================
  Model              fpv, on Z, SZ, LAMBDA
  Source             counterflow_zspace: the S-curve on 201 nodes in Z
  Pressure           101325 Pa
  Fuel               H2 0.5, N2 0.5; 300 K
  Oxidizer           O2 0.21, N2 0.79; 300 K
  Progress variable  H2O
  Species            OH, H2O
  Tolerance          1%
  Memory limit       8.69 GiB (half of available)
  Precision          float64
  Output             h2_fpv.h5
  Flamelet store     h2_fpv.flamelets.h5

== S-curve =================================================================================
      #  branch            chi_st     T_max  iter    elapsed
                              1/s         K
      1  burning       1.1052e-02    2014.9     3     506 ms
      2  burning       1.2840e-02    2014.0     3     530 ms
  ...
    153  extinguished  6.0471e+03     300.0     1     4.50 s
    154  extinguished  9.9699e+03     300.0     1     4.52 s

  burning      branch:   50 flamelets, chi_st 0.01 to 2754 1/s
  unstable     branch:   75 flamelets, chi_st 0.006296 to 2755 1/s
  extinguished branch:   31 flamelets, chi_st 0.01 to 9970 1/s
  extinction at chi_st = 2754.7 1/s, T_max = 1243.1 K

== Off-table states ========================================================================
      #  branch            chi_st     T_max  iter    elapsed
                              1/s         K
      1  burning       1.0513e-02    2015.2     -      11 ms
      2  burning       1.1912e-02    2014.5     -    21.3 ms
  ...
    122  unstable      1.3325e-02     903.1     -     1.96 s
    123  unstable      8.0839e-03     887.3     -     1.98 s

== Grid ====================================================================================
  iteration      Z     SZ  LAMBDA      memory    error  field
          1     17      9      17    3.52 MiB      21%  Y_OH
          2     51     16      49    24.5 MiB       3%  E0
          3     67     22      81    53.8 MiB       2%  E0
          4     70     23      84    61.3 MiB     1.2%  E0
          5     70     24      85    64.4 MiB    0.92%  E0
  >> off-table error 0.76% > 0.5%: regridding at tolerance 0.53%
          1     70     24      85    64.4 MiB    0.92%  E0
          2    114     41     148     198 MiB     0.6%  GAMMA0
          3    135     44     156     246 MiB    0.43%  GAMMA0

== Table ===================================================================================
  Nodes              135 Z x 44 SZ x 156 LAMBDA
  C adjusted         3,027 / 5,940 columns, to rise along the S-curve
  C shift            at most 0.18% of C's range
  Largest error      0.43% / 1% (GAMMA0)
  Error by field, relative to its range:
    sets the grid    GAMMA0      0.43%   E0           0.4%   KAPPA       0.36%   T0          0.32%
                     MU          0.31%   Y_OH        0.22%   OMEGA_C     0.22%   HRR         0.19%
                     CP          0.17%   RHO0        0.17%   R          0.068%   C_MAX      0.062%
                     Y_H2O      0.062%   C_MIN          0%
    reported only    T_A           92%   A_KAPPA_CP    24%   A_GAMMA       15%   A_MU        0.56%

== Off-table check ================================================================== passed
  Worst error        T0 0.33% / 0.5% of its peak
  At                 chi_st 52.3, burning

== Summary ========================================================================== 19.7 s
  Table              h2_fpv.h5, 113 MiB
  Largest error      0.43% / 1%
  Off-table check    passed, 0.33% / 0.5%
  Flamelet store     h2_fpv.flamelets.h5, 2.45 MiB
  Peak memory        421 MiB

  phase             wall time  of the total
  states               4.56 s         23.1%
  off-table states     1.98 s         10.0%
  grid and table       13.0 s         66.2%
  write               77.7 ms          0.4%
  format check        19.1 ms          0.1%
  total                19.7 s        100.0%

wrote h2_fpv.h5: Mallard table format OK
```

The table keeps every flamelet of the S-curve. Where the mean \(C\) of a \((Z, S_Z)\) column
does not rise along the S-curve, chemtab adjusts it to the nearest sequence that does and says by
how much ([Remap to Λ](../theory/tables.md#remap-to)); for `h2-air` the adjustment is at most 0.2%
of the range of \(C\).

`table.monotone_progress = false` turns the adjustment off. The table still keeps every flamelet, but
orders each column by \(C\) as it is, so where \(C\) folds back, flamelets from different parts of
the S-curve interleave and the table jumps between them; the off-table check reports those states,
and fails where \(C\) reverses. Turn it off to compare with tables built without the adjustment
(FPVgen's default interpolation interleaves the same way), to see how much a progress variable folds
before choosing it, or when \(\sum_k w_k \tilde Y_k\) must equal the table's \(C\) to rounding
everywhere.

Two numbers say how accurate the table is. The **interpolation error** of each field is the
largest difference between Mallard's multilinear lookup in \((Z, S_Z, \Lambda)\) and the
manifold the table samples, relative to the field's range. It is measured at the midpoints between
the table's nodes, and along \(\Lambda\) also at every flamelet. Between flamelets, the manifold is
linear in \(C\). Neighboring flamelets can lie much closer in \(C\) than the nodes of \(\Lambda\),
as they do on the rich side of a hydrogen flame at low pressure, where \(Y_{H_2O}\) barely changes
along the burning branch while \(T\) does. Midpoints alone then miss the error. It is measured only
where \(C\) labels the manifold, between flamelets whose \(C\) the adjustment left as it is; across
a fold the off-table check measures what the table costs. This is the error the grid adds to the
flamelets'. The **off-table check** looks up, in the table at its own \(Z\) and true \(C\),
\(S_Z = 0\), the temperature of every flamelet and of flamelets the table was not built from, one
halfway in \(\ln \chi_{st}\) between every two neighbors on the burning and unstable branches.
When a state where \(C\) labels it errs by more than 0.5% of its peak temperature, chemtab places the
grid again at a tolerance tightened in proportion, up to 4 times, and stops early when a placement
lowers the error by less than a tenth. A state where \(C\) folds back, so that another state of the
S-curve shares its \((Z, C)\) at another temperature, is the single-valuedness limit (`FPV_FOLD`),
which no grid fixes ([the single-valuedness limit](../theory/tables.md#the-single-valuedness-limit)).
A state whose \(C\) the S-curve comes back to within the same cell of \(\Lambda\) nodes, at another
temperature, is a near-tie the grid cannot tell apart: the check holds the table there to the
temperatures between the state's and those it ties with.
`run` fails if the check does not pass, and says what to change. The interpolation error is relative
to each field's range and the check to the peak temperature, so a table can meet its tolerance and
still miss the check: the `h2-air` preset at the default tolerance errs by 0.76% at
\(\chi_{st}\) = 86 1/s, and is placed once more, at 0.0053, from the first placement's nodes.

![Peak temperature of every flamelet of the ch4-air preset against the stoichiometric scalar dissipation rate](../images/ch4-s-curve-light.svg#gh-light-mode-only)
![Peak temperature of every flamelet of the ch4-air preset against the stoichiometric scalar dissipation rate](../images/ch4-s-curve-dark.svg#gh-dark-mode-only)

The flamelets of the `ch4-air` preset, methane in air with FFCM-2 on 201 nodes in \(Z\): the peak
temperature of each against \(\chi_{st}\), on all three branches. Extinction is at
\(\chi_{st}\) = 29.4 1/s and 1791 K.

## The table's grid

chemtab places each axis' nodes so that the interpolation error of every field is within
`table.tolerance`, 1% of the field's range by default (of the range of \(C\) for the bounds
`C_MIN` and `C_MAX`); the `grid` lines above are its iterations.
It starts from a coarse grid (17 nodes in \(Z\), clustered below \(2 Z_{st}\), 9 in \(S_Z\) and
17 in \(\Lambda\)), measures in each interval of each axis the error between nodes along that axis
alone, and splits every interval whose error exceeds a third of the tolerance, more where it errs
more. New \(Z\) nodes are flamelet nodes, between which the flamelets are linear; an interval
with none inside is split at the split points themselves, since at \(S_Z > 0\) the beta PDF reaches
past the flamelet nodes on either side. When 4 iterations have not lowered the error by a tenth,
`run` stops and says the error stalls. The exponents `T_A` and `A_*` are reported but not controlled: they change abruptly where the source
vanishes and would refine the grid without end.

Mass fractions control the placement only for the species `table.species` names and those of the
progress variable. With `species = "all"`, every species is stored, but only the progress variable's
control the grid: minor species such as H<sub>2</sub>O<sub>2</sub> or the C<sub>3</sub> and
C<sub>4</sub> intermediates of FFCM-2 vary steeply between neighboring flamelets in \(C\), so their
error falls slowly and would refine the grid to the memory limit. `run` reports their error with the
exponents'. A named species whose range on the flamelets is below 10<sup>-12</sup>, round-off of a
species the streams lack (helium and argon in `ch4-air`), has no range to measure the tolerance
against and does not control the grid either.

![The nodes of each axis of the h2-air table at each iteration of the grid's placement](../images/grid-placement-light.svg#gh-light-mode-only)
![The nodes of each axis of the h2-air table at each iteration of the grid's placement](../images/grid-placement-dark.svg#gh-dark-mode-only)

The nodes of the `h2-air` preset's table at each iteration above, with the node counts at the
right. \(Z\) gains nodes around \(Z_{st}\), \(S_Z\) near 0, and \(\Lambda\) toward the burning
end, where the fields change fastest.

The manifold itself is piecewise linear, between the flamelets in \(C\) and between their nodes
in \(Z\), so the error falls only as fast as the spacing, and a tighter tolerance needs more
flamelets too. For the `h2-air` preset, the first placement gives 70 × 24 × 85 nodes and the
second, after the off-table check, 135 × 44 × 156; `tolerance = 3e-3` reaches 0.27% at
151 × 47 × 253 nodes.

Between two columns of the table, the lookup is linear in \(Z\) and \(S_Z\) at a fixed
\(\Lambda\). Where a field changes steeply in \(\Lambda\) at a place that moves from column to
column, the lookup blends the two columns' steps into one between them. In methane this happens on
the unstable branch near where \(C\) starts to fold back: CO oxidizes while \(C\) barely changes,
so `Y_CO` drops by 13% of its range within 0.02 of \(\Lambda\), and the drop gets steeper and
moves faster toward the fold. At a fixed \(\Lambda\) the blend errs by a large part of the
step however fine the grid, yet it only shifts the step in \(\Lambda\). So where a field changes by
more than the tolerance (of its range) within the tolerance of \(\Lambda\), the error between
columns is measured as a shift: the distance from the lookup to the manifold's values within the
tolerance of \(\Lambda\). Along \(\Lambda\), within a column, the error is the difference as
before, at the midpoints and at every flamelet. On the `ch4-air` preset's table, every field but
`Y_CO`, `Y_CO2`, `Y_OH` and `HRR` is also within 1% at a fixed \(\Lambda\) everywhere
(`T0` 0.53%, `RHO0` 0.65%, `OMEGA_C` 0.85%); `Y_CO` differs by up to 2.3% there, inside such a
step. Measured at a fixed \(\Lambda\), the grid grew to the memory limit and stalled at 2.5%.
When the off-table check fails where \(C\) labels the states and the grid is placed again, the
error between columns is measured at a fixed \(\Lambda\) again, since the states it missed lie
there.

The table's memory does not grow with its number of fields: the build measures, writes and checks
one field at a time, and computes each field from the flamelets when it is read, so a table with
all of FFCM-2's species needs little more than one with four. It grows with the number of nodes,
about 64 bytes per node per pressure and heat-loss level (more on a short Z axis), and the placement does not measure a grid
whose estimate exceeds `table.memory_limit`, by default half the memory available when the build
starts (the cgroup's limit counts, in a batch job or container). It stops at the grid before, says
so and what to change, as when the error stalls. `run` reports the limit and the build's peak
memory.

Any axis can instead take fixed nodes, the same for every table:

```toml
[table.grids]
Z = { kind = "piecewise", nodes = 101, break = 0.2, fraction = 0.6 }
SZ = { nodes = 21 }                 # power, exponent 3
LAMBDA = { kind = "uniform", nodes = 51 }
```

| Kind | Nodes on \([0, 1]\) | Parameters (default) |
|---|---|---|
| `uniform` | equally spaced | |
| `power` | \((k / (n - 1))^p\) | `exponent` \(p\) (3) |
| `piecewise` | uniform below and above `break`, with `fraction` of the intervals below | `break` (\(2 Z_{st}\) for \(Z\), 0.5 otherwise), `fraction` (0.5) |
| `log` | 0, then geometric from `smallest` to 1 | `smallest` (\(10^{-3}\)) |

![Node positions of the four fixed grid kinds](../images/grid-kinds-light.svg#gh-light-mode-only)
![Node positions of the four fixed grid kinds](../images/grid-kinds-dark.svg#gh-dark-mode-only)

17 nodes of each kind on \([0, 1]\).

The kinds default to `piecewise` for \(Z\), `power` for \(S_Z\) and `uniform` for \(\Lambda\). The
other axes are still placed to meet the tolerance, as far as they can alone. Each axis records how
its nodes were placed in its `grid` attributes: the kind and its parameters, or `error-controlled`
with `grid_tolerance`.

## The input file

TOML with SI units. Every key below is read; any other key is an error, so a misspelled key never
passes silently.

```toml
# chemtab: an FPV table of a diluted hydrogen flame in air
[mechanism]
file = "h2o2.yaml"                  # any Cantera mechanism; bundled names resolve

[streams.fuel]
X = { H2 = 0.5, N2 = 0.5 }          # mole fractions
T = 300.0                           # K

[streams.oxidizer]
X = { O2 = 0.21, N2 = 0.79 }
T = 300.0

[source]
type = "counterflow_zspace"         # steady flamelets in mixture-fraction space
pressure = 101325.0                 # Pa

[table]
model = "fpv"
progress_variable = { H2O = 1.0 }   # mass-fraction weights; default from the fuel's elements
output = "h2_fpv.h5"
species = ["OH", "H2O"]             # mass fractions stored for output, or "all"
tolerance = 1e-2                    # largest interpolation error of the fields, relative to their range
```

| Key | Meaning | Default |
|---|---|---|
| `mechanism.file` | a Cantera mechanism: bundled with chemtab, shipped with Cantera, or a path ([Mechanisms](mechanisms.md)) | required |
| `streams.fuel.X`, `streams.oxidizer.X` | mole fractions of each stream | required |
| `streams.fuel.T`, `streams.oxidizer.T` | temperature of each stream (K) | required |
| `source.type` | where the states come from: `"counterflow_zspace"` ([Sources and models](sources-and-models.md)) | `"counterflow_zspace"` |
| `source.pressure` | pressure (Pa), or a list of pressures for a [pressure axis](#several-pressures) | required |
| `source.nodes` | nodes in \(Z\) of the flamelets, on which the table's \(Z\) nodes are placed where an interval holds one | 201 |
| `source.chi_start` | the smallest \(\chi_{st}\) of the S-curve (1/s) | 0.01 |
| `source.past_extinction` | the extinguished branch reaches this multiple of the extinction \(\chi_{st}\) | 3 |
| `source.max_angle` | largest turn of the S-curve's tangent in one continuation step (rad); smaller puts more flamelets where the curve bends, at extinction above all | 0.1 |
| `source.max_dT` | largest temperature change in one continuation step, at any node (K) | 50 |
| `source.heat_loss` | the [heat-loss levels](#heat-loss), which add the axis `H_NORM`: fractions of the adiabatic equilibrium's sensible enthalpy, from 0, increasing, below 1 | none: adiabatic |
| `source.heat_loss_method` | how a level removes enthalpy: `"prescribed"` | `"prescribed"` |
| `source.store` | the [flamelet store](#the-flamelet-store)'s path, or `false` for none | next to the table |
| `table.model` | what the table tabulates: `"fpv"` | `"fpv"` |
| `table.progress_variable` | weights of the species' mass fractions in \(C\) | `{ H2O = 1 }` without carbon, `{ CO2 = 1, CO = 1, H2O = 1, H2 = 1 }` with carbon |
| `table.output` | the table's path | required |
| `table.species` | mass fractions stored for output, a list or `"all"`; the progress variable's species are always stored; with `"all"`, only the progress variable's control the grid ([the table's grid](#the-tables-grid)) | `[]` |
| `table.precision` | `"float64"` or `"float32"` for the fields; axes stay float64 | `"float64"` |
| `table.tolerance` | largest interpolation error of each field but the exponents, relative to its range ([the table's grid](#the-tables-grid)) | 0.01 |
| `table.memory_limit` | the largest memory the build's grid may need, estimated (GiB) ([the table's grid](#the-tables-grid)) | half the available memory |
| `table.monotone_progress` | adjust \(C\) to rise along the S-curve in each \((Z, S_Z)\) column where it folds back ([Remap to Λ](../theory/tables.md#remap-to)); `false` keeps \(C\) as it is and orders each column by it | `true` |
| `table.grids.<axis>` | fixed nodes for the axis `Z`, `SZ` or `LAMBDA`: `nodes`, `kind` and its parameters | error-controlled |

The flamelets are at unity Lewis number, which the table records as its `transport`, and which is
what Mallard's flamelet gas assumes; the counterflow source can instead solve them with
[differential diffusion](sources-and-models.md#differential-diffusion).

## Several pressures

A list of increasing pressures, `pressure = [50000.0, 101325.0, 200000.0]`, solves the source at each
and adds a leading axis `P` to the table: `P`, `Z`, `SZ`, `LAMBDA`, logarithmic in \(P\), with
`C_MIN` and `C_MAX` on `(P, Z, SZ)` and no root `pressure`. The \(Z\), \(S_Z\) and
\(\Lambda\) nodes are shared: they are placed so that every pressure's table meets the tolerance.
The off-table check runs at every pressure, and once more between pressures. That check solves
the source at the geometric mean of the widest interval of \(P\) and compares the table's lookup,
linear in \(\ln P\), with it. When this check fails, the pressures are too far apart.

For the `ch4-air` preset (methane in air, FFCM-2) at 0.5, 1, 2 and 4 atm, the off-table errors at the
solved pressures are 0.39%, 0.25%, 0.50% and 0.35% of the peak temperature where \(C\) labels the
states. They reach 10.5% to 11.1% only where \(C\) folds back, within twice the 5.7% to 6.3% that no
\((Z, C)\) table can beat there, so each passes as `FPV_FOLD`
([the single-valuedness limit](../theory/tables.md#the-single-valuedness-limit)). Between pressures,
at 0.71 atm, the check measures each state against the S-curve solved there. There the largest
error, 10.6%, also lies where \(C\) folds back, within twice that S-curve's own 6.3% bound. Where
\(C\) labels the states, though, the table misses by up to 3.35%, on the unstable branch at
\(\chi_{st}\) = 0.011 1/s. On the lean side, at \(\tilde Z\) = 0.03 to 0.04, the table is exact
against each solved S-curve. Its interpolation linear in \(\ln P\) at fixed \(\Lambda\) still misses
by up to 2.9%, so the check fails: "the pressures are too far apart". Halving the interval in
\(\ln P\) (0.5 and 0.71 atm, on a fixed coarse grid) lowers the check's error where \(C\) labels
the states only from 3.1% to 2.3%.

![S-curves of the ch4-air preset at four pressures, and T0 and the source of C against LAMBDA at each](../images/pressure-axis-light.svg#gh-light-mode-only)
![S-curves of the ch4-air preset at four pressures, and T0 and the source of C against LAMBDA at each](../images/pressure-axis-dark.svg#gh-dark-mode-only)

That table: the S-curve the counterflow zspace source solves at each pressure (left), and \(T_0\)
(middle) and the source of \(C\) (right, linear below 10 and logarithmic above) against \(\Lambda\)
at the \(\tilde Z\) node nearest \(Z_{st}\) and \(S_Z = 0\). The higher the pressure, the faster
the chemistry: extinction moves from \(\chi_{st}\) = 18.8 1/s at 0.5 atm to 29.4, 42.0 and 53.9 1/s,
and the peak source of \(C\) grows about threefold per doubling.

![T0 and the source of C of the ch4-air table at three pressures on slices through its volume](../images/table-volume-pressure-light.svg#gh-light-mode-only)
![T0 and the source of C of the ch4-air table at three pressures on slices through its volume](../images/table-volume-pressure-dark.svg#gh-dark-mode-only)

The `ch4-air` preset (methane in air, FFCM-2) at 1, 2 and 4 atm, on fixed grids of 129, 33 and 101
nodes in \(\tilde Z\), \(S_Z\) and \(\Lambda\): \(T_0\) (top) and \(\dot\omega_C\) (bottom) on the
planes \(\tilde Z = Z_{st}\), \(S_Z = 0\) and \(\Lambda = 0.84\), one view per node of `P`, on one
color scale per field (that of \(\dot\omega_C\) linear below 10 kg/(m³ s) and logarithmic above). The
largest \(\dot\omega_C\) grows from 505 to 1536 and 4308 kg/(m³ s), and extinction moves from
\(\chi_{st}\) = 29.4 to 42.0 and 53.9 1/s. **\(\tilde Z\) spans [0, 1] on a square-root scale.**

The `counterflow_zspace` and `counterflow_cantera` sources take a list; `precomputed` takes one
pressure. The pressure axis is an extension of the table format that Mallard does not run yet.
`chemtab check` and `chemtab run` say so.

## Heat loss

`source.heat_loss` tabulates flamelets that have lost heat, for flames near cold walls or radiating,
on one more axis of the `fpv` table, `H_NORM`:

```toml
[source]
type = "counterflow_zspace"
heat_loss = [0.0, 0.1, 0.2, 0.3, 0.4]
```

The `counterflow_zspace` source solves an S-curve at each level \(f\) of `source.heat_loss`, with
the enthalpy lowered by a fraction \(f\) of the sensible enthalpy of the adiabatic equilibrium:

\[ h(Z) = h_\mathrm{ad}(Z) - f\, h_s(Z), \]

where \(h_\mathrm{ad}\) is linear between the streams and \(h_s(Z)\) is the enthalpy of the
adiabatic equilibrium at \(Z\) above that of its own composition at the streams' mixed temperature.
\(h_s\) is 0 at the streams, so the streams keep their enthalpy, and \(f = 1\) would cool the
equilibrium to the mixed temperature everywhere. This is the `"prescribed"` method: the levels are
given, not the outcome of a heat-loss mechanism.

Every state carries its actual enthalpy. A level holds only the states that exist at it: a defect
level has no extinguished branch and no mixing state, since unburnt gas cannot have lost heat, so
its `C_MIN` lies above the adiabatic level's. Its S-curve also stops at \(\chi_{st}\) =
`chi_start`, at the unstable branch's lower turning point, or where any node would fall below the
mechanism's lowest temperature (`gas.min_temp`, 300 K for `h2o2.yaml`).

Every level keeps every state of its S-curve, its \(C\) adjusted where it folds back, like the
adiabatic manifold's ([Remap to Λ](../theory/tables.md#remap-to)). The
[theory](../theory/heat-loss.md) derives the levels and shows them for methane.

The table's axes are `Z`, `SZ`, `H_NORM`, `LAMBDA`, after `P` on a pressure axis. `H_NORM` is a
bounds axis like `LAMBDA`: a solver locates it from the mean enthalpy \(H\) by
\(H_\mathrm{norm} = (H - H_\mathrm{MIN}) / (H_\mathrm{MAX} - H_\mathrm{MIN})\), with
`H_MIN` and `H_MAX` (J/kg) on \((Z, S_Z)\): the deepest level's and the adiabatic level's
enthalpy, the reach of the generator at each \((Z, S_Z)\). Since every level's enthalpy is
\(h_\mathrm{ad} - f h_s\), the nodes of `H_NORM` are exactly \(1 - f / f_\mathrm{max}\),
deepest first. `C_MIN` and `C_MAX` are on \((Z, S_Z, H_\mathrm{norm})\). The \(Z\),
\(S_Z\) and \(\Lambda\) nodes are shared by every level. The off-table check runs at every
level, on the burning branch of a defect level, and once more on the S-curve of the level halfway
across the widest interval of levels, which it solves. A finer grid cannot lower the error there,
linear between levels; when that check fails, the heat-loss levels are too far apart, and `run`
says so.

For the `h2-air` preset with the levels above, 0 to 0.4, extinction falls from \(\chi_{st}\) =
2755 1/s and a peak of 1243 K at the adiabatic level to 85 1/s and 1140 K at 0.4. The table has
148, 50, 5 and 191 nodes in \(Z\), \(S_Z\), \(H_\mathrm{norm}\) and \(\Lambda\), placed twice,
and its worst off-table error is 0.31% of the peak temperature, at the adiabatic level.
`chemtab run` takes 142 s on 2 threads.

The table is tagged `fpv`, with the optional axis `H_NORM` of Mallard's table format (its section
5.4); chemtab's first heat-loss tables were tagged `fpv-h`, which is retired: regenerate such a
table, from its flamelet store. Mallard reads and checks the axis, and runs take it once the solver
couples the enthalpy to the table; until then `chemtab check` and `chemtab run` say Mallard does
not run it yet.

## The flamelet store

`chemtab run` writes every flamelet it solves to a store next to the table, `h2_fpv.flamelets.h5`
for `h2_fpv.h5`, and the next run reads them from it instead of solving them again. A store holds
any number of S-curves, each under the SHA-256 of what determines it: the solver's version, the mechanism's
checksum, Cantera's version, the streams, the pressure, the \(Z\) grid, and the other `source` keys.
Changing a `table` key reuses the S-curve; changing anything that determines it solves a new one beside
it. Every change to the solver that alters the states it solves raises its version, so a store written
by an older solver is not reused.
Each continuation step is written as it is taken, so an interrupted run resumes from its last
flamelet and takes the same steps it would have taken. Builds from the same store give bitwise
equal tables.

A flamelet takes \(8 (n_Z - 2) K\) bytes for \(K\) species: the `h2-air` preset's 144 flamelets
of 10 species on 201 nodes take 2.3 MB, and 100 FFCM-2 flamelets (96 species) on 201 nodes take
15 MB. `source.store` moves the store or turns it off (`store = false`),
`chemtab run --no-store` neither reads nor writes it, and `api.build(config, store)` takes its path
(`None` for none). Delete the file to solve everything again.

## What the table holds

| Field | On | Units | Meaning |
|---|---|---|---|
| `C_MIN`, `C_MAX` | \(Z, S_Z\) | 1 | the least and largest mean progress variable at each \((Z, S_Z)\) |
| `H_MIN`, `H_MAX` | \(Z, S_Z\) | J/kg | with [heat loss](#heat-loss), the least and largest mean enthalpy at each \((Z, S_Z)\) |
| `T0`, `E0`, `R`, `GAMMA0`, `A_GAMMA` | all | K, J/kg, J/(kg K), 1, 1/K | Saghafian's thermodynamics: temperature, internal energy, gas constant, \(\gamma\) and its slope in \(T\) |
| `RHO0` | all | kg/m³ | density |
| `MU`, `KAPPA`, `CP` | all | Pa s, W/(m K), J/(kg K) | viscosity, conductivity, heat capacity |
| `OMEGA_C` | all | kg/(m³ s) | source of the progress variable |
| `HRR` | all | W/m³ | heat release rate |
| `A_MU`, `A_KAPPA_CP`, `T_A` | all | 1, 1, K | exponents of \(\mu\) and \(\kappa/c_p\) in \(T\), activation temperature of the source |
| `Y_<species>` | all | 1 | the species block |

![T0, the source of C and the mean C of the ch4-air table on its stored nodes and as looked up over Z and C](../images/table-stored-light.svg#gh-light-mode-only)
![T0, the source of C and the mean C of the ch4-air table on its stored nodes and as looked up over Z and C](../images/table-stored-dark.svg#gh-dark-mode-only)

\(T_0\), \(\dot\omega_C\) and \(\tilde C\) of the `ch4-air` preset's table at \(S_Z = 0\), built on
fixed grids of 129, 33 and 101 nodes. Left: as stored, on the rectangular \((\tilde Z, \Lambda)\)
nodes, marked by the ticks on the top and right edges, with every tenth \(\Lambda\) node as a white
line. Right: over \((\tilde Z, \tilde C)\) as `table.lookup` returns them, multilinear in
\((Z, S_Z, \Lambda)\) as Mallard looks them up, with the same \(\tilde Z\) nodes ticked and the same
\(\Lambda\) nodes at \(\tilde C = C_{\min} + \Lambda (C_{\max} - C_{\min})\); the solid line is
`C_MAX`, and `C_MIN` is 0 for these streams. The bottom right panel is \(\Lambda\) itself: the
mapping stretches each column's \([C_{\min}, C_{\max}]\) onto \([0, 1]\), so the rectangle's top row
follows `C_MAX` and the source, which peaks below it on the flamelets near extinction, keeps its
place on the lines of \(\Lambda\). **\(\tilde Z\) spans [0, 1] on a square-root scale**, dotted at
\(Z_{st}\). [Theory](../theory/tables.md#the-table-across-s_z) shows the same table at other \(S_Z\)
and in 3D.

The file also records the streams, \(Z_{st}\), the progress variable's weights and its provenance:
chemtab's version, the time, the mechanism's name and SHA-256, the versions of Cantera, NumPy,
SciPy and h5py, and the input file verbatim.

## In Mallard

```toml
[physics]
type = "navier_stokes"
gas = "flamelet"
table = "h2_fpv.h5"
```

and the transported `Z` and `C` in `[initialize]` and at the inlets; see Mallard's
[tabulated chemistry guide](https://github.com/MatthewBonanni/mallard/blob/main/docs/guide/flamelet.md).
`tools/mallard_e2e.py` checks a table in Mallard: it runs `mallard check` and one step of a strip
with \(Z = x\), burnt and fresh, and compares the `T_TABLE`, `HRR` and `C_NORM` Mallard writes with
the table's own values at each cell's \(Z\) and \(C\).

## From Python

```python
from chemtab import api
from chemtab.config import load
from chemtab.io import mallard

config = load("chemtab.toml")
result = api.build(config)  # nothing written; api.build(config, "f.h5") uses a flamelet store
table = result.table  # axes, fields and tags as NumPy arrays
T0 = table.fields["T0"].values  # (n_Z, n_SZ, n_LAMBDA)
mallard.write(table, "h2_fpv.h5")
assert mallard.check("h2_fpv.h5") == []
```

`result.states` are the flamelets the table came from (a `StateSet`, labeled by `chi_st` and
`branch`), `result.report` lists them in the order of the S-curve, the largest adjustment of \(C\)
in each \((Z, S_Z)\) column, and each field's interpolation error, and `result.off_table` is the
off-table check. `table.lookup("T0", Z, SZ, C)` looks a field up as Mallard does, with `P=` on a pressure
axis and the enthalpy `H=` on an `H_NORM` axis.
