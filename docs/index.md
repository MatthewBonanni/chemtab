# chemtab

chemtab computes the thermochemical states behind tabulated-chemistry combustion models and
builds the tables, in [Mallard](https://github.com/MatthewBonanni/mallard)'s table format, with one
command. It keeps the **sources** of those states apart from the **models** that tabulate them, so
any source can feed any model:

- **Models:** flamelet/progress-variable (FPV), with presumed PDFs.
- **Sources:** a steady flamelet solver in mixture-fraction space, which traces the whole S-curve
  with pseudo-arc-length continuation and the same settings for every fuel: burning, from
  near-equilibrium to the extinction turning point; unstable; and extinguished, over the same range
  of dissipation rates. And Cantera's counterflow flames, traced along the same three branches.
- **Mechanisms:** any [Cantera](https://cantera.org) mechanism.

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
