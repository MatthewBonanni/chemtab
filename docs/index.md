# chemtab

chemtab builds chemistry tables for CFD in [Mallard](https://github.com/MatthewBonanni/mallard)'s table format.
Each table comes from a model and a source: the model defines the table, its variables and fields,
and the source computes the thermochemical states it is built from. A source can be one of chemtab's own solvers or a
third-party solver such as [Cantera](https://cantera.org).

The models and sources below are a first set; more of both are coming.

**Models** (`[table] model`):

- `fpv`: flamelet/progress-variable, with presumed PDFs.

**Sources** (`[source] type`):

- `zspace`: chemtab's steady flamelet solver in mixture-fraction space. It traces the whole S-curve
  (burning, unstable, and extinguished branches) by arc-length continuation.
- `cantera_counterflow`: Cantera's counterflow diffusion flame solver, traced along the same three
  branches.

Every source runs with any Cantera mechanism.

**Compatibility:**

| Model | `zspace` | `cantera_counterflow` |
|---|---|---|
| `fpv` | yes | yes |

See [Sources and models](guide/sources-and-models.md).

![Peak temperature and progress variable against the stoichiometric scalar dissipation rate for hydrogen and methane flames](images/s-curves-light.svg#gh-light-mode-only)
![Peak temperature and progress variable against the stoichiometric scalar dissipation rate for hydrogen and methane flames](images/s-curves-dark.svg#gh-dark-mode-only)

The S-curves of a diluted hydrogen flame and a methane flame with FFCM-2. Each small filled marker
is a flamelet chemtab solved, on the burning, unstable and extinguished branches; the open circles
are Cantera's counterflow flames, for validation. See [Validation](validation.md).

- [Getting started](getting-started.md): install chemtab, trace a first S-curve and build a first
  table.
- [User guide](guide/mechanisms.md): mechanisms, streams, the flamelet solver and its options, and
  FPV tables: the input file, the fields and Mallard.
- [Theory](theory/flamelets.md): the flamelet equations, the scalar dissipation rate profile, the
  continuation, and the presumed PDF and remap that make a table.
- [Validation](validation.md): extinction and both branches against Cantera's counterflow flames,
  and grid convergence.
- [API reference](api.md): every public class and function.
