---
template: home.html
title: chemtab
hide:
  - navigation
  - toc
---

chemtab builds chemistry tables for CFD in [Mallard](https://github.com/MatthewBonanni/mallard)'s table format,
from two components:

- **Models** define a table: its variables, its fields, and how they follow from thermochemical states.
- **Sources** supply those states: chemtab's own solvers, third-party solvers such as
  [Cantera](https://cantera.org), or precomputed data.

The models and sources below are a first set; more of both are coming.

**Models** (`[table] model`):

- `fpv`: flamelet/progress-variable, with presumed PDFs; with `[source] heat_loss`, flamelets that
  have lost heat, on a normalized-enthalpy axis `H_NORM`.
- `fpi`: flame-prolongation of ILDM, the progress through premixed flames at each mixture fraction, on
  FPV's axes.

**Sources** (`[source] type`):

- `counterflow_zspace`: chemtab's steady flamelet solver in mixture-fraction space. It traces the whole S-curve
  (burning, unstable, and extinguished branches) by arc-length continuation.
- `counterflow_cantera`: Cantera's counterflow diffusion flame solver, traced along the same three
  branches.
- `precomputed`: flamelets read from files in chemtab's flamelet store, FlameMaster, Cantera, CSV, or
  HDF5 format.
- `premixed_cantera`: Cantera's freely propagating premixed flames over the equivalence ratio, out to
  the flammability limits they reach.

Every source runs with any Cantera mechanism.

**Compatibility:**

| Model | `counterflow_zspace` | `counterflow_cantera` | `precomputed` | `premixed_cantera` |
|---|---|---|---|---|
| `fpv` | yes | yes | yes | no |
| `fpv` with heat loss | yes | no | no | no |
| `fpi` | no | no | no | yes |

See [Sources and models](guide/sources-and-models.md).

![Peak temperature and progress variable against the stoichiometric scalar dissipation rate for hydrogen and methane flames](images/s-curves-light.svg#gh-light-mode-only)
![Peak temperature and progress variable against the stoichiometric scalar dissipation rate for hydrogen and methane flames](images/s-curves-dark.svg#gh-dark-mode-only)

The S-curves of a diluted hydrogen flame and a methane flame with FFCM-2. Each small filled marker
is a flamelet chemtab solved, on the burning, unstable and extinguished branches; the open circles
are Cantera's counterflow flames, for validation. See [Validation](validation.md).

- [Get started](getting-started/index.md): install chemtab and build a first table; then the
  tutorials, [a first S-curve](getting-started/first-s-curve.md) from Python and
  [a methane table](getting-started/methane-table.md) with FFCM-2, every section of its input,
  its output, and the table in Mallard.
- [Input reference](input.md): every key of the input file, its type, default and meaning.
- [User guide](guide/mechanisms.md): mechanisms, streams, the flamelet solver and its options, and
  FPV tables: the input file, the fields and Mallard.
- [Theory](theory/models.md): the FPV and FPI models and how a table is assembled, the flamelet
  equations, the scalar dissipation rate profile, the continuation, the presumed PDF and remap that
  make a table, pressure and heat loss.
- [Validation](validation.md): extinction and both branches against Cantera's counterflow flames,
  and grid convergence.
- [API reference](api.md): every public class and function.
