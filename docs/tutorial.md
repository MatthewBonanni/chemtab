# Tutorial: a methane flamelet table

This tutorial builds chemtab's default table, a flamelet/progress-variable (FPV) table of methane
burning in air with the bundled FFCM-2 mechanism, and runs it in Mallard. It takes about 6 minutes
on two cores. Every command and file below is tested as written.

## 1. Install

chemtab needs Python 3.10 or newer:

```bash
uv tool install chemtab     # or: pip install chemtab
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
minute, and `ch4-air-fpi`, premixed methane flames for an [FPI table](guide/fpi-tables.md).

## 3. The input, section by section

The [input reference](input.md) lists every key with its type, default and meaning. Keys not given
take their defaults; a key chemtab does not know is an error.

**`[mechanism]`** names the chemistry. `ffcm2.yaml` is FFCM-2, 96 species, bundled with chemtab;
any Cantera mechanism, or a path to one, works too ([Mechanisms](guide/mechanisms.md)).

**`[streams.fuel]` and `[streams.oxidizer]`** are the two streams the flame mixes: mole fractions
`X` and temperature `T`. The mixture fraction \(Z\) is 1 in the fuel and 0 in the oxidizer; here
the stoichiometric mixture fraction is \(Z_{st}\) = 0.055.

**`[source]`** says where the thermochemical states come from. `counterflow_zspace` is chemtab's
steady flamelet solver in mixture-fraction space: it traces the whole S-curve, from the burning
flamelets at low strain through extinction, back along the unstable branch, and the extinguished
mixing solutions ([Flamelets and S-curves](guide/flamelets.md)). `pressure` is in Pa. The
defaults put the flamelets on 201 nodes in \(Z\) and start the S-curve at
\(\chi_{st}\) = 0.01 1/s.

**`[table]`** says what is tabulated. `model = "fpv"` is the FPV model: the fields on axes
\(Z\), its normalized variance \(S_Z\) and the normalized progress variable \(\Lambda\), integrated
over a beta PDF in \(Z\) ([FPV tables](guide/fpv-tables.md)). `progress_variable` weights the mass
fractions that make \(C\); `species` adds mass fractions to the table besides the progress
variable's; `output` is the table's path. `tolerance` places each axis' nodes so that every field
interpolates within 1% of its range, unless the grid would need more than `memory_limit` (8 GiB).

## 4. Run it

```bash
chemtab run chemtab.toml
```

It solves the S-curve (about 2 minutes on two cores), places the grid and builds the table (about
4 minutes), writes it and checks it:

```text
solving the S-curve on 201 nodes in Z with ffcm2.yaml
  flamelet store ch4_fpv.flamelets.h5
  grid 1: Z 17, SZ 9, LAMBDA 17 nodes, largest error 0.42 (HRR)
  grid 2: Z 65, SZ 32, LAMBDA 60 nodes, largest error 0.064 (Y_CO)
  grid 3: Z 101, SZ 58, LAMBDA 140 nodes, largest error 0.04 (Y_CO)
  grid 4: Z 163, SZ 100, LAMBDA 288 nodes, largest error 0.028 (Y_CO)
  grid 5: Z 297, SZ 170, LAMBDA 543 nodes, largest error 0.025 (Y_CO)
  the next grid, 547 x 314 x 1055 nodes need about 11.3 GiB, above the memory limit 8 GiB: the error stays at 0.025, largest in Z 0.0476 to 0.0478 (0.018), SZ 0.000488 to 0.00057 (0.015), LAMBDA 0.591 to 0.592 (0.025)
  peak memory 1.55 GiB
  burning      branch:   38 flamelets, chi_st 0.01 to 29.38 1/s
  unstable     branch:   82 flamelets, chi_st 0.009608 to 29.38 1/s
  extinguished branch:   22 flamelets, chi_st 0.01 to 110.8 1/s
  extinction at chi_st = 29.379 1/s, T_max = 1790.7 K
  every flamelet kept; C adjusted to rise along the S-curve in 23833 of 50490 columns, by at most 7.9% of the range of C
  interpolation error, the largest relative to each field's range:
    Y_CO 0.025, Y_CO2 0.023, Y_OH 0.019, HRR 0.013, OMEGA_C 0.0084, GAMMA0 0.0064
    Y_H2 0.0063, RHO0 0.0057, T0 0.0055, MU 0.0048, KAPPA 0.0041, Y_H2O 0.004
    CP 0.0034, C_MAX 0.0021, R 0.002, E0 0.00054, C_MIN 0
  not controlling the grid's placement:
    T_A 1.6, A_KAPPA_CP 0.2, A_GAMMA 0.021, A_MU 0.008
  off-table state at chi_st = 0.02916, branch = 1: T0 within 10.82% of its peak, NOT within 0.5%
  FPV_FOLD: there C folds back; another state of the S-curve with its (Z, C) differs by 11% of its peak T, and the table's C is adjusted by 6.6% of the range of C
  no (Z, C) table can miss this S-curve by less than 6.2% somewhere; where C labels the states, within 0.23% (at near-ties of C within a LAMBDA cell, 0.10% from the temperatures they tie); elsewhere 0.00% beyond twice that
  it misses only where C folds back along the S-curve, where the table adjusts C to rise or another state of the S-curve shares the state's (Z, C) at another temperature: the single-valuedness limit of FPV (docs/theory/tables.md#the-single-valuedness-limit); no grid fixes it, another progress variable may
wrote ch4_fpv.h5; it passes every check of Mallard's table format
```

What it says:

- **The grid.** Each `grid` line is one iteration of the placement. Here the next grid would need
  more than the 8 GiB memory limit, so the placement stops at 297 × 170 × 543 nodes, with
  interpolation errors up to 2.5% (in `Y_CO`) instead of the 1% asked for. The thermodynamic and
  transport fields, which Mallard's flow depends on most, are within 0.7%.
- **The S-curve.** 142 flamelets on its three branches, with extinction at
  \(\chi_{st}\) = 29.4 1/s and a peak temperature of 1791 K there.
- **The off-table check.** chemtab solves flamelets between those the table was built from and
  looks them up in the table. Where \(C\) labels the states, the table finds them within 0.23% of
  the peak temperature. The largest miss, 10.8%, lies where \(C\) folds back along the S-curve, so
  that two flamelets share a \((Z, C)\): no FPV table can resolve that, and the check names it
  `FPV_FOLD` and passes ([the single-valuedness limit](theory/tables.md#the-single-valuedness-limit)).
- **The table.** `ch4_fpv.h5` passes every check of Mallard's table format, and `chemtab run`
  exits with status 0. A table that failed a check would exit with status 1 and say why.

The run writes two files:

| File | Size | What |
|---|---|---|
| `ch4_fpv.h5` | 4.2 GB | the table |
| `ch4_fpv.flamelets.h5` | 22 MB | the [flamelet store](guide/fpv-tables.md#the-flamelet-store): every flamelet solved, so a rerun with other `[table]` keys skips the solve |

The table's size follows its node count. `precision = "float32"` halves it; a looser `tolerance`, a
smaller `memory_limit` or fixed grids (`[table.grids]`, [input reference](input.md#tablegridsaxis))
shrink it further.

## 5. Check it

```bash
chemtab check ch4_fpv.h5
chemtab info ch4_fpv.h5
```

`check` validates a table against Mallard's table format; `info` lists its axes, fields and
provenance:

```text
ch4_fpv.h5: valid
ch4_fpv.h5: mallard-table version 1, model fpv, thermodynamics saghafian2015, pressure 101325.0 Pa
  axis LAMBDA: 543 nodes, 0 to 1, bounds
  axis SZ: 170 nodes, 0 to 1, normalized-variance
  axis Z: 297 nodes, 0 to 1, identity
  field A_GAMMA (K-1) on (Z, SZ, LAMBDA), float64
  ...
  field Y_OH (1) on (Z, SZ, LAMBDA), float64
  transport unity-lewis, Z_st 0.05516641392519539
  progress variable: {'CO': np.float64(1.0), 'CO2': np.float64(1.0), 'H2': np.float64(1.0), 'H2O': np.float64(1.0)}
  made by chemtab 0.1.0 on 2026-12-13T15:56:55Z
  mechanism ffcm2.yaml, sha256 7f9880d863257349c38d6805fcf6f87026e4dc1fb39026b534ce03e22748294a
```

[What the table holds](guide/fpv-tables.md#what-the-table-holds) explains every field. The table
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

- [Input reference](input.md): every key.
- [FPV tables](guide/fpv-tables.md): the grid, several pressures, heat loss and the store.
- [Sources and models](guide/sources-and-models.md): Cantera's counterflow flames, flamelets from
  files, and premixed FPI tables.
- [Theory](theory/flamelets.md): what chemtab solves and how a table is made.
