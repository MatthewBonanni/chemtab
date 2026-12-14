# 2. A methane table

This tutorial builds chemtab's default table, a flamelet/progress-variable (FPV) table of methane
burning in air with the bundled FFCM-2 mechanism, and runs it in Mallard. It takes about 2 minutes.
Every command and file below is tested as written.

## 1. Install

Install the `chemtab` command ([Installation](index.md)):

```bash
uv tool install chemtab
```

## 2. Write the input

```bash
chemtab init ch4-air
```

writes `chemtab.toml`:

```toml
# chemtab: an FPV table of a methane flame in air, with FFCM-2
[mechanism]
file = "ffcm2.yaml"                 # bundled with chemtab

[streams.fuel]
X = { CH4 = 1.0 }                   # mole fractions
T = 300.0                           # K

[streams.oxidizer]
X = { O2 = 0.21, N2 = 0.79 }
T = 300.0

[source]
type = "counterflow_zspace"         # steady flamelets in mixture-fraction space
pressure = 101325.0                 # Pa

[table]
model = "fpv"
progress_variable = { CO2 = 1.0, CO = 1.0, H2O = 1.0, H2 = 1.0 }
output = "ch4_fpv.h5"
species = ["OH", "CO", "CO2", "H2O"]
tolerance = 1e-2                    # largest interpolation error of the fields, relative to their range
```

`chemtab init --help` lists the other presets: `h2-air`, a diluted hydrogen flame that builds in a
minute, and `ch4-air-fpi`, premixed methane flames for an [FPI table](../guide/fpi-tables.md).

## 3. The input, section by section

The [input reference](../input.md) lists every key with its type, default and meaning. Keys not given
take their defaults; a key chemtab does not know is an error.

**`[mechanism]`** names the chemistry. `ffcm2.yaml` is FFCM-2, 96 species, bundled with chemtab;
any Cantera mechanism, or a path to one, works too ([Mechanisms](../guide/mechanisms.md)).

**`[streams.fuel]` and `[streams.oxidizer]`** are the two streams the flame mixes: mole fractions
`X` and temperature `T`. The mixture fraction \(Z\) is 1 in the fuel and 0 in the oxidizer; here
the stoichiometric mixture fraction is \(Z_{st}\) = 0.055.

**`[source]`** says where the thermochemical states come from. `counterflow_zspace` is chemtab's
steady flamelet solver in mixture-fraction space: it traces the whole S-curve, from the burning
flamelets at low strain through extinction, back along the unstable branch, and the extinguished
mixing solutions ([Flamelets and S-curves](../guide/flamelets.md)). `pressure` is in Pa. The
defaults put the flamelets on 201 nodes in \(Z\) and start the S-curve at
\(\chi_{st}\) = 0.01 1/s.

**`[table]`** says what is tabulated. `model = "fpv"` is the FPV model: the fields on axes
\(Z\), its normalized variance \(S_Z\) and the normalized progress variable \(\Lambda\), integrated
over a beta PDF in \(Z\) ([FPV tables](../guide/fpv-tables.md)). `progress_variable` weights the mass
fractions that make \(C\); `species` adds mass fractions to the table besides the progress
variable's; `output` is the table's path. `tolerance` places each axis' nodes so that every field
interpolates within 1% of its range, unless the grid would need more than `memory_limit`, by
default half the memory available when the build starts.

## 4. Run it

```bash
chemtab run chemtab.toml
```

It solves the S-curve (about a minute), solves the off-table flamelets in up to 4 processes, places
the grid and builds the table (under a minute), writes it and checks it. The rows of the S-curve
and off-table sections are cut short here:

```text
chemtab 0.1.0
  Input              chemtab.toml
  Mechanism          ffcm2.yaml: 96 species, 1,054 reactions

== Case ====================================================================================
  Model              fpv, on Z, SZ, LAMBDA
  Source             counterflow_zspace: the S-curve on 201 nodes in Z
  Pressure           101325 Pa
  Fuel               CH4 1; 300 K
  Oxidizer           O2 0.21, N2 0.79; 300 K
  Progress variable  CO2 + CO + H2O + H2
  Species            OH, CO, CO2, H2O
  Tolerance          1%
  Memory limit       8.24 GiB (half of available)
  Precision          float64
  Output             ch4_fpv.h5
  Flamelet store     ch4_fpv.flamelets.h5

== S-curve =================================================================================
      #  branch            chi_st     T_max  iter    elapsed
                              1/s         K
      1  burning       1.1049e-02    2199.3     3     12.0 s
      2  burning       1.2832e-02    2195.8     3     12.3 s
  ...
    139  extinguished  6.7177e+01     300.0     1     1m 06s
    140  extinguished  1.1076e+02     300.0     1     1m 06s

  burning      branch:   38 flamelets, chi_st 0.01 to 29.38 1/s
  unstable     branch:   82 flamelets, chi_st 0.009608 to 29.38 1/s
  extinguished branch:   22 flamelets, chi_st 0.01 to 110.8 1/s
  extinction at chi_st = 29.379 1/s, T_max = 1790.7 K

== Off-table states ========================================================================
      #  branch            chi_st     T_max  iter    elapsed
                              1/s         K
      1  burning       1.0511e-02    2200.4     -     182 ms
      2  burning       1.1907e-02    2197.6     -     1.71 s
  ...
    117  unstable      1.1828e-02    1165.7     -     9.91 s
    118  unstable      1.0297e-02    1157.3     -     9.99 s

== Grid ====================================================================================
  iteration      Z     SZ  LAMBDA      memory    error  field
          1     17      9      17    3.42 MiB      37%  HRR
          2     59     28      60    52.6 MiB     6.5%  Y_CO
          3     81     39     131     140 MiB     3.8%  Y_CO
          4     97     45     247     261 MiB     2.7%  Y_CO
          5    107     46     378     376 MiB     2.1%  Y_CO
          6    110     47     504     483 MiB     1.6%  Y_CO
          7    111     50     576     574 MiB     1.7%  Y_CO
          8    114     51     625     633 MiB     1.4%  Y_CO
          9    114     51     660     661 MiB     1.1%  Y_CO
         10    115     51     675     676 MiB    0.93%  Y_CO

== Table ===================================================================================
  Nodes              115 Z x 51 SZ x 675 LAMBDA
  C adjusted         3,543 / 5,865 columns, to rise along the S-curve
  C shift            at most 8% of C's range
  Largest error      0.93% / 1% (Y_CO)
  Error by field, relative to its range:
    sets the grid    Y_CO        0.93%   Y_CO2       0.89%   Y_OH        0.53%   HRR         0.45%
                     RHO0        0.37%   Y_H2O       0.34%   CP          0.34%   OMEGA_C     0.33%
                     KAPPA       0.33%   C_MAX       0.31%   GAMMA0       0.3%   T0          0.29%
                     MU          0.27%   Y_H2        0.25%   R           0.16%   E0         0.053%
                     C_MIN          0%
    reported only    T_A          158%   A_KAPPA_CP    18%   A_GAMMA      2.1%   A_MU         0.8%

== Off-table check ================================================================== passed
  Worst error        T0 10.82% / 0.5% of its peak
  At                 unstable, chi_st 0.02916
  Cause              FPV_FOLD: C folds back
  Same (Z, C)        another state differs by 11% of peak T
  C shift            6.6% of C's range
  Best possible      6.2% for any (Z, C) table
  Where C labels     0.23%
  At C near-ties     0.10%
  Elsewhere          0.00% beyond twice that
  Accepted           C folds back on the S-curve; no (Z, C) grid resolves that (docs/theory/tables.md#the-single-valuedness-limit)

== Summary ========================================================================== 2m 04s
  Table              ch4_fpv.h5, 574 MiB
  Largest error      0.93% / 1%
  Off-table check    passed, 10.82% / 0.5%, at FPV_FOLD
  Flamelet store     ch4_fpv.flamelets.h5, 21 MiB
  Peak memory        1.11 GiB

  phase             wall time  of the total
  states               1m 06s         53.5%
  off-table states     10.1 s          8.1%
  grid and table       46.6 s         37.7%
  write                330 ms          0.3%
  format check        87.7 ms          0.1%
  total                2m 04s        100.0%

wrote ch4_fpv.h5: Mallard table format OK
```

What it says, section by section:

- **Case.** The input as chemtab read it, with the defaults it filled in.
- **S-curve.** A row per flamelet as the continuation solves it: its branch, \(\chi_{st}\), peak
  temperature, Newton iterations and the time since the solve began (cut short here). Then the
  summary: 142 flamelets on three branches, with extinction at \(\chi_{st}\) = 29.4 1/s and a
  peak temperature of 1791 K there.
- **Off-table states.** Flamelets solved halfway in \(\ln \chi_{st}\) between every two the
  table is built from, and left out of it: a held-out test set for the off-table check.
- **Grid.** A row per iteration of the placement: the nodes on each axis, the memory estimate, and
  the largest interpolation error with its field. The placement meets the tolerance at
  115 × 51 × 675 nodes, with `Y_CO` the last field to meet it. On the unstable branch, near where
  \(C\) folds back, `Y_CO` drops steeply in \(\Lambda\) at a place that moves from column to
  column; there its error between columns is measured as a shift in \(\Lambda\)
  ([the table's grid](../guide/fpv-tables.md#the-tables-grid)). Had the next grid needed more
  memory than `memory_limit`, the placement would have stopped before it and warned.
- **Table.** The nodes, how much \(C\) was adjusted to rise along the S-curve, and every field's
  interpolation error.
- **Off-table check.** chemtab looks every flamelet up in the table, the held-out ones included,
  and compares the temperature with its solution; the limit is 0.5% of the peak. Where \(C\) labels the
  states, the table finds them within 0.23% of the peak temperature. The largest miss, 10.8%, lies
  where \(C\) folds back along the S-curve, so that two flamelets share a \((Z, C)\): no FPV
  table can resolve that, and the check names it `FPV_FOLD` and passes
  ([the single-valuedness limit](../theory/tables.md#the-single-valuedness-limit)).
- **Summary.** The table, its error against the tolerance, the check, the store, the peak memory,
  and the time each phase took. `ch4_fpv.h5` passes every check of Mallard's table format, and
  `chemtab run` exits with status 0. A table that failed a check would exit with status 1 and say
  why.

Warnings go to stderr and errors too; `chemtab run -q` prints only those and the last line.

The run writes two files:

| File | Size | What |
|---|---|---|
| `ch4_fpv.h5` | 574 MiB | the table |
| `ch4_fpv.flamelets.h5` | 21 MiB | the [flamelet store](../guide/fpv-tables.md#the-flamelet-store): every flamelet solved, so a rerun with other `[table]` keys skips the solve |

The table's size follows its node count. `precision = "float32"` halves it; a looser `tolerance`, a
smaller `memory_limit` or fixed grids (`[table.grids]`, [input reference](../input.md#tablegridsaxis))
shrink it further.

## 5. Check it

```bash
chemtab check ch4_fpv.h5
chemtab info ch4_fpv.h5
```

`check` validates tables against Mallard's table format; `info` lists a table's tags, axes,
fields and provenance (the fields cut short here):

```text
$ chemtab check ch4_fpv.h5
chemtab 0.1.0
  Tables             ch4_fpv.h5

== Check ===================================================================================
  table          size  result
  ch4_fpv.h5  574 MiB  valid

1 of 1 valid

$ chemtab info ch4_fpv.h5
chemtab 0.1.0
  Table              ch4_fpv.h5

== Table ===================================================================================
  Format             mallard-table version 1
  Model              fpv
  Thermodynamics     saghafian2015
  Pressure           101325 Pa
  Transport          unity-lewis
  Z_st               0.0551664
  Progress variable  CO + CO2 + H2 + H2O
  Size               574 MiB

== Axes ====================================================================================
  axis    nodes  from  to  transform
  Z         115     0   1  identity
  SZ         51     0   1  normalized-variance
  LAMBDA    675     0   1  bounds

== Fields ==================================================================================
  field       units       on             type
  A_GAMMA     K-1         Z, SZ, LAMBDA  float64
  A_KAPPA_CP  1           Z, SZ, LAMBDA  float64
  ...
  Y_OH        1           Z, SZ, LAMBDA  float64

== Provenance ==============================================================================
  Made by            chemtab 0.1.0
  Created            2026-12-13T18:09:04Z
  Mechanism          ffcm2.yaml
  SHA-256            7f9880d863257349c38d6805fcf6f87026e4dc1fb39026b534ce03e22748294a
```

[What the table holds](../guide/fpv-tables.md#what-the-table-holds) explains every field. The table
also stores the input file verbatim, so it always says how it was made.

## 6. Use it in Mallard

Mallard's flamelet gas reads the table; it needs a Mallard build with HDF5. In the Mallard input:

```toml
[physics]
type = "navier_stokes"
gas = "flamelet"
table = "ch4_fpv.h5"        # relative to the directory the run starts in
```

Mallard then transports the mixture fraction `Z` and the progress variable `C` instead of species.
Set them where the flow starts and at its inlets: `Z = 1` is the fuel stream and `Z = 0` the air,
`C = 0` is fresh, and `C = "burnt"` in `[initialize]` takes the table's burnt value at each `Z`:

```toml
[initialize]
Z = 0.0
C = 0.0

[[boundaries]]
name = "fuel"
type = "inlet_state"
u = [1.0, 0.0]
p = 101325.0
T = 300.0
Z = 1.0
C = 0.0
```

Mallard's [tabulated chemistry guide](https://matthewbonanni.github.io/mallard/docs/guide/flamelet/)
covers the model, its LES closures and thickened flames, with a complete example; its
[input reference](https://matthewbonanni.github.io/mallard/docs/input/#physics) lists the
`[physics]` keys of the flamelet gas (`table`, `variance`, `C_Z`, `C_chi`).

## A quicker table

To try things out, this input builds a coarser table of the same flame in about a minute and a
half: its flamelets on 41 nodes in \(Z\) instead of 201, and a tolerance of 3% instead of 1%.

```toml
# chemtab: a quick, coarse FPV table of a methane flame in air, with FFCM-2
[mechanism]
file = "ffcm2.yaml"

[streams.fuel]
X = { CH4 = 1.0 }
T = 300.0

[streams.oxidizer]
X = { O2 = 0.21, N2 = 0.79 }
T = 300.0

[source]
type = "counterflow_zspace"
pressure = 101325.0
nodes = 41

[table]
model = "fpv"
progress_variable = { CO2 = 1.0, CO = 1.0, H2O = 1.0, H2 = 1.0 }
output = "ch4_quick.h5"
species = ["OH", "CO", "CO2", "H2O"]
tolerance = 3e-2
```

Saved as `quick.toml`, `chemtab run quick.toml` writes a 7.4 MB table of 46 × 24 × 44 nodes,
within 3% in every field that controls the grid, with the same extinction point to 0.4%.

## Next

- [Input reference](../input.md): every key.
- [FPV tables](../guide/fpv-tables.md): the grid, several pressures, heat loss and the store.
- [Sources and models](../guide/sources-and-models.md): Cantera's counterflow flames, flamelets from
  files, and premixed FPI tables.
- [Theory](../theory/flamelets.md): what chemtab solves and how a table is made.
