# Sources and models

A table is built in two independent steps. A **source** solves thermochemical states: the steady
flamelets of an S-curve, for instance. A **model** tabulates them on its own axes: FPV on
\((Z, S_Z, \Lambda)\). The input names one of each, and either can change without the other.

![Inputs feed one of three sources, whose states the fpv model turns into a table](../images/pipeline-light.svg#gh-light-mode-only)
![Inputs feed one of three sources, whose states the fpv model turns into a table](../images/pipeline-dark.svg#gh-dark-mode-only)

The two steps of a build. The input's mechanism, streams, and pressure go to one source; its
states, on the nodes of \(Z\) and labeled by \(\chi_{st}\) and branch, go to the model, which
writes the table.

```toml
[source]
type = "counterflow_zspace"       # chemtab.sources.SOURCES
pressure = 101325.0

[table]
model = "fpv"         # chemtab.models.MODELS
```

| Section | Holds |
|---|---|
| `[mechanism]` | the Cantera mechanism, shared by the source and the model |
| `[streams]` | the fuel and the oxidizer |
| `[source]` | `type`, the pressure, the source's own settings and its store |
| `[table]` | `model`, the progress variable, the grids, the output and the species stored |

## Sources

| `type` | States | Labels |
|---|---|---|
| `"counterflow_zspace"` | steady flamelets in \(Z\) over the whole S-curve ([Flamelets and S-curves](flamelets.md)), at each [heat-loss level](fpv-tables.md#heat-loss) of `source.heat_loss` | `chi_st` (1/s), `branch`, `heat_loss` with levels |
| `"counterflow_cantera"` | Cantera's counterflow diffusion flames over the S-curve, mapped onto \(Z\) | `chi_st` (1/s), `branch` |
| `"precomputed"` | flamelets read from files, mapped onto \(Z\) | `chi_st` (1/s), `branch` |
| `"premixed_cantera"` | Cantera's free premixed flames over \(\phi\), each a node in \(Z\), for the [fpi model](fpi-tables.md) | `progress` per state; `phi`, `SL`, `DELTA_L` per node |

A source returns a `StateSet` (`chemtab.states`): \(n\) states on the nodes of one coordinate,
their temperature \((n, n_\mathrm{nodes})\) and full mass fractions
\((n, n_\mathrm{nodes}, K)\), one pressure (or a label `P` per state), named labels per state, the two streams when it is
non-premixed, and the settings that determine it, which are its store's key.

![The counterflow zspace source's S-curve for the h2-air preset and its table's T0 and source of C](../images/source-counterflow-zspace-light.svg#gh-light-mode-only)
![The counterflow zspace source's S-curve for the h2-air preset and its table's T0 and source of C](../images/source-counterflow-zspace-dark.svg#gh-dark-mode-only)

Each source's figure below has the same three panels, built by `chemtab.api.build` from an input
file with the `h2-air` preset's streams and `progress_variable = { H2O = 1.0 }`. Left: every state
the source returns, on its three branches. Middle and right: \(T_0\) and the source of \(C\) of the
fpv table built from those states, looked up at \(S_Z = 0\) over \(\tilde Z\) and \(\tilde C\)
between `C_MIN` and `C_MAX`, the dotted line at \(Z_{st}\). Here, the counterflow zspace source.

With a preheated stream, the counterflow zspace source's S-curve can be shorter, and `chemtab run`
says how ([Preheated streams](../theory/flamelets.md#preheated-streams)):

```text
  autoignition: no extinguished flamelet below the ignition point, chi_st = 295.5 1/s
  monotonic S-curve: no extinction or ignition, the mixture autoignites at every chi_st
```

The first means the ignition point lies inside the range, and below it only the burning branch
exists. That is the `h2-air` preset's fuel with air at 1000 K. The second is past the cusp where
ignition and extinction merge: air at 2000 K. The table builds either way, with the inert mixing
solution at \(\Lambda = 0\).

### The counterflow source

`type = "counterflow_cantera"` solves Cantera's `CounterflowDiffusionFlame` in physical space,
with unity-Lewis-number transport unless `transport` says otherwise. It traces the S-curve in three steps:

1. The burning branch, by strain scaling: the inlet mass fluxes and the velocity profiles are scaled
   by `strain_factor` per step, until a step lowers the peak temperature by 100 K.
2. The turning point and the unstable branch, by Cantera's two-point control.
3. The extinguished branch, from the streams mixed. It is strained in steps of 2 in \(\chi_{st}\),
   from the burning branch's smallest \(\chi_{st}\) to `past_extinction` times the extinction
   value.

Each flame is mapped onto \(Z\) by Bilger's mixture fraction and interpolated onto `nodes`
clustered at \(Z_{st}\), as in the `counterflow_zspace` source. Its \(\chi_{st}\) is
\(2 D |dZ/dx|^2\) at \(Z_{st}\), with \(D = \lambda/(\rho c_p)\). The FPV model takes these
states just as it takes those of `counterflow_zspace`.

| Key | Meaning | Default |
|---|---|---|
| `source.pressure` | pressure (Pa), or a list of pressures for a [pressure axis](fpv-tables.md#several-pressures) | required |
| `source.nodes` | nodes in \(Z\) the flames are mapped onto | 201 |
| `source.transport` | `"unity-lewis"`, `"mixture-averaged"` or `"multicomponent"` | `"unity-lewis"` |
| `source.width` | the least domain (m); wider where the Péclet number needs it | 0.1 |
| `source.mdot` | the fuel inlet's mass flux of the first flame (kg/(m² s)); the oxidizer's is set for equal momentum | 0.01 |
| `source.strain_factor` | the inlet fluxes' factor per step of the burning branch | 1.4 |
| `source.past_extinction` | the extinguished branch reaches this multiple of the extinction \(\chi_{st}\) | 3 |
| `source.max_flames` | of the burning and unstable branches | 400 |

The counterflow source keeps no store. The first flame must burn: `mdot` sets its strain, and the
lower it is, the lower the burning branch's \(\chi_{st}\) reaches. The domain follows the strain.
Its Péclet number, \(\dot m L / (\rho D)\) with the largest \(\rho D\) of the streams' species, is
kept at least 100:

- The first flame's domain is widened to it.
- Along the burning branch, the domain is cut back to it whenever it is twice as wide.
- Down the unstable branch, the domain is widened to twice it whenever it falls short.

The mixing layer is about \(L / \sqrt{Pe}\) thick. Below \(Pe \approx 25\) it reaches the inlets,
the streams diffuse out through them, and \(Z\) at the inlets misses 0 and 1. A flame whose \(Z\)
misses 0 or 1 at its inlets by more than \(10^{-3}\) is an error. The `h2-air` preset's streams work
with the defaults. For methane in air, the
[validation](../validation.md) cases use `width = 0.02` and `mdot = 0.2`.

![Inlet leak against the Péclet number, and the domain width and Péclet number along the S-curve](../images/peclet-light.svg#gh-light-mode-only)
![Inlet leak against the Péclet number, and the domain width and Péclet number along the S-curve](../images/peclet-dark.svg#gh-dark-mode-only)

The `h2-air` preset's streams with the defaults. Left: the first flame (`mdot` = 0.01 kg/(m² s))
solved on domains of fixed Péclet number; below \(Pe \approx 25\) its \(Z\) at the inlets misses
0 or 1 by more than \(10^{-3}\), and at 100 by \(10^{-8}\). Middle and right: the domain and its
Péclet number at every flame of the S-curve. The first flames' domain is widened to \(Pe = 100\);
once the strain has made it twice as wide as that, it is cut back, here to 145 mm, after which
the 100 mm floor of `width` keeps \(Pe\) growing with the strain. A cut takes the new inlets'
mass flux from the flow, so the next flame's \(Pe\) dips below 100. The extinguished branch keeps the
first flame's domain.

![The counterflow cantera source's S-curve for the h2-air preset and its table's T0 and source of C](../images/source-counterflow-cantera-light.svg#gh-light-mode-only)
![The counterflow cantera source's S-curve for the h2-air preset and its table's T0 and source of C](../images/source-counterflow-cantera-dark.svg#gh-dark-mode-only)

The counterflow cantera source at unity Lewis number, for the `h2-air` preset with the defaults.
Its table differs little from the counterflow zspace source's above.

### Differential diffusion

With `transport = "mixture-averaged"` or `"multicomponent"`, each species diffuses at its own rate,
which the Z-space equations at unity Lewis number cannot represent. Enthalpy is then no longer
linear in \(Z\), and the table records the transport model in its `transport` tag. For the
diluted hydrogen flame, whose fuel's Lewis number is well below 1, the extinction turning point is
hotter and comes at a smaller \(\chi_{st}\) (`tests/test_counterflow_cantera.py`). Mallard reads such a table but
warns, because its flamelet gas transports \(Z\), \(C\) and enthalpy at unity Lewis number
(`W-TABLE-TRANSPORT`).

![S-curves of the diluted hydrogen flame at unity Lewis number and mixture-averaged, and temperature profiles at 89 1/s](../images/differential-diffusion-light.svg#gh-light-mode-only)
![S-curves of the diluted hydrogen flame at unity Lewis number and mixture-averaged, and temperature profiles at 89 1/s](../images/differential-diffusion-dark.svg#gh-dark-mode-only)

The counterflow cantera source for the `h2-air` preset, at unity Lewis number and
mixture-averaged, all three branches of each. Mixture-averaged, the extinction point moves from
2775 1/s and 1245 K to 2363 1/s and 1315 K, and the slowest flame burns at 2325 K, above the
2000 K of unity Lewis number. Right: the burning flame of each nearest 100 1/s, both at 89 1/s, the vertical line
at \(Z_{st}\); mixture-averaged, it peaks 194 K hotter and on the lean side, at \(Z\) = 0.29
against 0.31.

![The mixture-averaged counterflow cantera source's S-curve for the h2-air preset and its table's T0 and source of C](../images/source-counterflow-cantera-mixture-averaged-light.svg#gh-light-mode-only)
![The mixture-averaged counterflow cantera source's S-curve for the h2-air preset and its table's T0 and source of C](../images/source-counterflow-cantera-mixture-averaged-dark.svg#gh-dark-mode-only)

The counterflow cantera source with `transport = "mixture-averaged"`. The hotter burning branch
raises `C_MAX`, and the source of \(C\) peaks on the lean side of \(Z_{st}\).

Such a table fails the off-table check. On the rich side \(Y_{H_2O}\) barely changes along the
mixture-averaged burning branch while \(T\) falls toward extinction, so \(C\) does not label the
slowest flames there and the table returns a faster flame's temperature, 6.9% of the peak too low
([the single-valuedness limit](../theory/tables.md#the-single-valuedness-limit)). `run` writes
the table and says no grid fixes it; another progress variable may.

### Coverage and cost

For the `h2-air` preset on 201 nodes in \(Z\), on 2 threads:

| | `counterflow_zspace` | `counterflow_cantera` |
|---|---|---|
| burning branch, \(\chi_{st}\) (1/s) | 0.01 to 2754 | 0.070 to 2773 |
| unstable branch, \(\chi_{st}\) (1/s) | down to 0.0079, where \(C\) reaches 0 | down to 0.53, where two-point control stops |
| extinguished branch, \(\chi_{st}\) (1/s) | 0.01 to 9970 | 0.028 to 15120 |
| flamelets | 143 | 81 |
| `chemtab run` | 24 s | 56 s |

The two disagree in two ways. First, the counterflow's \(\chi(Z)\) is its own rather than the
erfc profile. Second, its burning branch starts at the strain `mdot` sets, so its largest \(C\) is
lower. Within the \(\chi_{st}\) both cover, each table looks up the other's
burning and unstable flamelets to within 1% of their peak temperature (`tests/test_counterflow_cantera.py`).

![S-curves of the h2-air preset from the counterflow zspace and counterflow cantera sources](../images/source-s-curves-light.svg#gh-light-mode-only)
![S-curves of the h2-air preset from the counterflow zspace and counterflow cantera sources](../images/source-s-curves-dark.svg#gh-dark-mode-only)

The `h2-air` preset's S-curve from both sources: every state each source returns, on its three
branches. The counterflow cantera source's flames (open markers) lie on the counterflow zspace
source's flamelets (filled) where both exist; the counterflow zspace source alone continues the
burning and unstable branches to 0.01 1/s.

For methane, FFCM-2's 96 species make every counterflow solve costly: the validation's counterflow
S-curve takes about an hour, against minutes in \(Z\). The counterflow Z-space solver is the default for
that reason. The counterflow source is for when the physical-space flame is itself the reference.

![C_MAX and the most burning T0 against Z in the table of every source](../images/source-tables-light.svg#gh-light-mode-only)
![C_MAX and the most burning T0 against Z in the table of every source](../images/source-tables-dark.svg#gh-dark-mode-only)

`C_MAX` (left) and \(T_0\) at \(\Lambda = 1\) (right) at \(S_Z = 0\) in the table of every source
above, the vertical line at \(Z_{st}\). The tables of the counterflow zspace, counterflow cantera
and precomputed sources at unity Lewis number overlie each other; mixture-averaged transport
raises both on the lean side and lowers them on the rich side.

### The precomputed source

`type = "precomputed"` reads flamelets instead of solving them:

```toml
[source]
type = "precomputed"
format = "flamemaster"      # "store", "flamemaster", "cantera", "csv" or "hdf5"
path = "flamelets/*.kg"     # a file, or a glob pattern of files
pressure = 101325.0
```

| `format` | Reads |
|---|---|
| `"store"` | one finished S-curve of chemtab's [flamelet store](fpv-tables.md#the-flamelet-store), without solving; `nodes` must be the store's own |
| `"flamemaster"` | FlameMaster's ASCII files, one flamelet each: `chi_st` in the header, then after `body` each variable's name (`Z`, `temperature`, `massfraction-<species>`) followed by its values |
| `"cantera"` | solutions of Cantera's `CounterflowDiffusionFlame` saved to HDF5, each entry one flamelet; \(\chi_{st}\) as the counterflow source computes it |
| `"csv"` | one flamelet per file: `# chi_st = ...` and optionally `# branch = ...`, then a header row `Z, T, <species>...` |
| `"hdf5"` | one flamelet per group: datasets `Z`, `T` and `Y_<species>`, attributes `chi_st` and optionally `branch` |

Each flamelet is mapped onto `nodes` in \(Z\), clustered at \(Z_{st}\), with the `[streams]` at
\(Z = 0\) and 1. A species the mechanism lacks is an error unless its mass fraction is zero.

Branches not given are inferred from peak temperatures. Flamelets below a quarter of the way from
the streams to the hottest flamelet are extinguished. Of the rest, those hotter than the flamelet of
the largest \(\chi_{st}\) are burning, and the others are unstable. Near the turning point this can
mislabel a flamelet, so give `branch` where it is known.

![Branches the precomputed source infers for flamelets read without them](../images/precomputed-branches-light.svg#gh-light-mode-only)
![Branches the precomputed source infers for flamelets read without them](../images/precomputed-branches-dark.svg#gh-dark-mode-only)

The `h2-air` preset's flamelets written to HDF5 without `branch` and read back by the precomputed
source. The dashed lines are the two thresholds of the rule. The source labels the flamelet of the
largest \(\chi_{st}\) burning, where the counterflow zspace source had it unstable (circled), and
holds out the burning flamelet at 1302 1/s (diamond), the one whose neighbors differ most in peak
temperature.

The FPV model checks what it needs from every source: at least 2 burning flamelets, an unstable one,
and an extinguished branch over the burning branch's \(\chi_{st}\) range. It names what is missing.
The counterflow sources solve the off-table check's flamelets between every two neighbors, on the
burning and unstable branches in \(Z\) and on the burning branch in physical space.
`counterflow_zspace` solves each from the mean of its neighbors, in up to 4 processes when solving
them one after another would take longer than starting the processes; the flamelets are the same
either way. A source that
cannot solve new flamelets holds one out for the off-table check: the burning flamelet whose
neighbors differ most in peak temperature.

![The precomputed source's S-curve, read from FlameMaster files, and its table's T0 and source of C](../images/source-precomputed-light.svg#gh-light-mode-only)
![The precomputed source's S-curve, read from FlameMaster files, and its table's T0 and source of C](../images/source-precomputed-dark.svg#gh-dark-mode-only)

The precomputed source reading the counterflow cantera source's flames at unity Lewis number,
written as FlameMaster files without `branch`. It infers their branches, holds out one burning
flamelet for the off-table check, and builds a table that matches the counterflow cantera
source's.

## Models

| `model` | Axes | Takes |
|---|---|---|
| `"fpv"` | \(Z, S_Z, \Lambda\) | non-premixed states on \(Z\) with their streams ([FPV tables](fpv-tables.md)) |
| `"fpv"` with heat loss | \(Z, S_Z, H_\mathrm{norm}, \Lambda\) | the same at several heat-loss levels, from a source that solves them: `counterflow_zspace` with `source.heat_loss` ([Heat loss](fpv-tables.md#heat-loss)) |
| `"fpi"` | \(Z, S_Z, \Lambda\) | premixed flames, one per node of \(Z\), from `premixed_cantera` ([FPI tables](fpi-tables.md)) |

## Adding a source

A source is a frozen dataclass of its settings in `chemtab/sources/`, registered by its `type` in
`chemtab.sources.SOURCES`, with

- `name`, its `type`, `stores`, whether it keeps a store, `any_pressure`, whether it takes a list
  of pressures, and optionally `heat_losses`, whether it solves the heat-loss levels of `source.heat_loss`,
  and `premixed`, whether its states are premixed flames for `fpi`;
- `parse(section, fuel, oxidizer)`, a classmethod that reads its keys from the `[source]` section
  through `chemtab.config.Reader`, so that an unused key is an error;
- `solve(gas, mechanism, mechanism_sha256, store)`, its states, read from and written to the store
  at that path when one is given;
- `off_table(gas, states)`, states between its states and not among them, which the table's
  off-table check compares with the table;
- `describe()`, what it solves in a few words, for `chemtab run`'s output.

A source for a model that needs streams passes them in its `StateSet`. A source on another of
Cantera's solvers (a free or burner-stabilized premixed flame, a reactor) subclasses
`chemtab.sources.cantera.CanteraSource`. That class supplies the copy of the mechanism with its transport,
the streams, and the mapping of a flame onto \(Z\), so the subclass only traces its flames.

## Adding a model

A model is a function in `chemtab.models.MODELS`,
`build(gas, states, progress_weights, species, provenance, *, grids, tolerance, log)`, that returns
the `Table` and a report with at least each field's `interpolation_error`. It refuses states it
cannot tabulate, with a `ValueError` that says why.

A model of states in \(Z\) whose columns rise in \(C\) along some order reuses FPV's pipeline
with its own `chemtab.fpv.Ordering`: what it misses in the states, the states that close the
manifold where the source has none, the order of the states along which \(C\) rises, and the
optional fields and model data it adds. `fpv` orders the S-curve and closes it with the mixing
solution; `fpi` orders each flame by its progress and closes it by mixing outside the
flammability limits.
