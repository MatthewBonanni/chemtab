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
three branches of the S-curve, the extinction point, the remap and the checks:

```text
solving the S-curve of h2o2.yaml on 201 nodes in Z
  flamelet store h2_fpv.flamelets.h5
  burning      branch:   50 flamelets, chi_st 0.01 to 2754 1/s
  unstable     branch:   62 flamelets, chi_st 0.007896 to 2755 1/s
  extinguished branch:   31 flamelets, chi_st 0.01 to 9970 1/s
  extinction at chi_st = 2754.7 1/s, T_max = 1243.1 K
  the remap keeps 1 to 127 of 144 flamelets per (Z, SZ) column, median 119
  interpolation error, the largest relative to each field's range:
    T_A 0.5, A_KAPPA_CP 0.18, A_GAMMA 0.14, Y_OH 0.065, E0 0.033, T0 0.031
    GAMMA0 0.03, MU 0.027, OMEGA_C 0.027, KAPPA 0.023, HRR 0.023, A_MU 0.019
    CP 0.011, RHO0 0.0087, R 0.0062, Y_H2O 0.0048, C_MAX 0.0048, C_MIN 0
  off-table flamelet at chi_st = 1497 1/s: T0 within 0.41% of its peak, within 0.5%
wrote h2_fpv.h5; it passes every check of Mallard's table format
```

The remap keeps, in each \((Z, S_Z)\) column, the flamelets whose mean \(C\) exceeds every one
before it. The extinguished branch and the mixing solution all sit at \(C = 0\) for these 300 K
streams, so they collapse to one; at \(S_Z = 1\) every flamelet has the same mean and one is kept.

Two numbers say how accurate the table is. The **interpolation error** of each field is the
largest difference, at the midpoints between the table's nodes, between Mallard's multilinear
lookup in \((Z, S_Z, \Lambda)\) and the manifold the table samples, relative to the field's range;
it is the error the grid adds to the flamelets'. The **off-table check** solves a burning flamelet
that the table was not built from, halfway across the widest step in peak temperature along the
burning branch, and looks up its temperature in the table at its own \(Z\) and \(C\), \(S_Z = 0\);
`run` fails if it errs by more than 0.5% of the flamelet's peak temperature. Here the exponents, `T_A` and the
`A_` fields, err most.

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

[model]
type = "fpv"
pressure = 101325.0                 # Pa
progress_variable = { H2O = 1.0 }   # mass-fraction weights; default from the fuel's elements

[table]
output = "h2_fpv.h5"
species = ["OH", "H2O"]             # mass fractions stored for output, or "all"
nodes = { SZ = 11, LAMBDA = 51 }
```

| Key | Meaning | Default |
|---|---|---|
| `mechanism.file` | a Cantera mechanism: bundled with chemtab, shipped with Cantera, or a path ([Mechanisms](mechanisms.md)) | required |
| `streams.fuel.X`, `streams.oxidizer.X` | mole fractions of each stream | required |
| `streams.fuel.T`, `streams.oxidizer.T` | temperature of each stream (K) | required |
| `model.type` | `"fpv"` | `"fpv"` |
| `model.pressure` | pressure (Pa) | required |
| `model.progress_variable` | weights of the species' mass fractions in \(C\) | `{ H2O = 1 }` without carbon, `{ CO2 = 1, CO = 1, H2O = 1, H2 = 1 }` with carbon |
| `table.output` | the table's path | required |
| `table.species` | mass fractions stored for output, a list or `"all"`; the progress variable's species are always stored | `[]` |
| `table.precision` | `"float64"` or `"float32"` for the fields; axes stay float64 | `"float64"` |
| `table.nodes.SZ` | nodes in \(S_Z\), \((k/(n-1))^3\) from 0 to 1 | 11 |
| `table.nodes.LAMBDA` | nodes in \(\Lambda\), uniform from 0 to 1 | 51 |
| `flamelets.nodes` | nodes in \(Z\) of the flamelets, which are the table's \(Z\) axis | 201 |
| `flamelets.chi_start` | the smallest \(\chi_{st}\) of the S-curve (1/s) | 0.01 |
| `flamelets.past_extinction` | the extinguished branch reaches this multiple of the extinction \(\chi_{st}\) | 3 |
| `flamelets.max_angle` | largest turn of the S-curve's tangent in one continuation step (rad); smaller puts more flamelets where the curve bends, at extinction above all | 0.1 |
| `flamelets.max_dT` | largest temperature change in one continuation step, at any node (K) | 50 |
| `flamelets.store` | the [flamelet store](#the-flamelet-store)'s path, or `false` for none | next to the table |

The flamelets are at unity Lewis number, which the table records as its `transport`, and which is
what Mallard's flamelet gas assumes.

## The flamelet store

`chemtab run` writes every flamelet it solves to a store next to the table, `h2_fpv.flamelets.h5`
for `h2_fpv.h5`, and the next run reads them from it instead of solving them again. A store holds
any number of S-curves, each under the SHA-256 of what determines it: the mechanism's checksum,
Cantera's version, the streams, the pressure, the \(Z\) grid, and the `flamelets` keys. Changing a
`table` key reuses the S-curve; changing anything that determines it solves a new one beside it.
Each continuation step is written as it is taken, so an interrupted run resumes from its last
flamelet and takes the same steps it would have taken. Builds from the same store give bitwise
equal tables.

A flamelet takes \(8 (n_Z - 2) K\) bytes for \(K\) species: the `h2-air` preset's 144 flamelets
of 10 species on 201 nodes take 2.3 MB, and 100 FFCM-2 flamelets (96 species) on 201 nodes take
15 MB. `flamelets.store` moves the store or turns it off (`store = false`),
`chemtab run --no-store` neither reads nor writes it, and `api.build(config, store)` takes its path
(`None` for none). Delete the file to solve everything again.

## What the table holds

| Field | On | Units | Meaning |
|---|---|---|---|
| `C_MIN`, `C_MAX` | \(Z, S_Z\) | 1 | the least and largest mean progress variable at each \((Z, S_Z)\) |
| `T0`, `E0`, `R`, `GAMMA0`, `A_GAMMA` | all | K, J/kg, J/(kg K), 1, 1/K | Saghafian's thermodynamics: temperature, internal energy, gas constant, \(\gamma\) and its slope in \(T\) |
| `RHO0` | all | kg/m³ | density |
| `MU`, `KAPPA`, `CP` | all | Pa s, W/(m K), J/(kg K) | viscosity, conductivity, heat capacity |
| `OMEGA_C` | all | kg/(m³ s) | source of the progress variable |
| `HRR` | all | W/m³ | heat release rate |
| `A_MU`, `A_KAPPA_CP`, `T_A` | all | 1, 1, K | exponents of \(\mu\) and \(\kappa/c_p\) in \(T\), activation temperature of the source |
| `Y_<species>` | all | 1 | the species block |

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

`result.curve` is the S-curve the table came from, `result.report` lists the flamelets in the
order of their label, how many each \((Z, S_Z)\) column dropped, and each field's interpolation
error, and `result.off_table` is the off-table check. `table.lookup("T0", Z, SZ, C)` looks a field
up as Mallard does.
