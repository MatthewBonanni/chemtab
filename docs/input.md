# Input reference

Every key of chemtab's TOML input. Units are SI. chemtab reads every key it is given, and any other
key is an error, so a misspelled key never passes silently. `chemtab init` writes a complete input
([Tutorial](getting-started/methane-table.md)); the [user guide](guide/sources-and-models.md) explains what the keys do.

An input has four sections:

```toml
[mechanism]          # the Cantera mechanism
[streams.fuel]       # the fuel stream
[streams.oxidizer]   # the oxidizer stream
[source]             # where the states come from: type, pressure and the source's own settings
[table]              # the model, the progress variable, the grids and the output
```

*Applies to* names the `source.type` or `table.model` a key is read with; `all` means every input.

## `[mechanism]`

| Key | Type | Default | Applies to | Meaning |
|---|---|---|---|---|
| `mechanism.file` | string | required | all | A Cantera YAML mechanism: a name bundled with chemtab (`ffcm2.yaml`), one shipped with Cantera (`h2o2.yaml`, `gri30.yaml`), or a path. [Mechanisms](guide/mechanisms.md) |

## `[streams.fuel]` and `[streams.oxidizer]`

| Key | Type | Default | Applies to | Meaning |
|---|---|---|---|---|
| `streams.fuel.X`, `streams.oxidizer.X` | table of species to numbers | required | all | Mole fractions of the stream, non-negative, at least one positive; normalized to sum to 1. The mixture fraction is 1 in the fuel and 0 in the oxidizer |
| `streams.fuel.T`, `streams.oxidizer.T` | number (K) | required | all | Temperature of the stream, positive |

## `[source]`

Keys every source reads:

| Key | Type | Default | Applies to | Meaning |
|---|---|---|---|---|
| `source.type` | string | `"counterflow_zspace"` | all | Where the states come from: `"counterflow_zspace"`, `"counterflow_cantera"`, `"precomputed"` or `"premixed_cantera"`. The model must take it ([compatibility](guide/sources-and-models.md)) |
| `source.pressure` | number (Pa), or a list of numbers | required | all | Pressure of the states. A list of at least 2 increasing pressures adds a pressure axis to the table (`counterflow_zspace`, `counterflow_cantera`, `premixed_cantera`; [Several pressures](guide/fpv-tables.md#several-pressures)) |
| `source.store` | boolean or string | `true` | all | The [flamelet store](guide/fpv-tables.md#the-flamelet-store) of `counterflow_zspace`, the only source that keeps one: `true` writes it next to the table (`<output stem>.flamelets.h5`), a string is its path, `false` keeps none |

### `counterflow_zspace`

chemtab's steady flamelets in mixture-fraction space, over the whole S-curve
([Flamelets and S-curves](guide/flamelets.md)).

| Key | Type | Default | Applies to | Meaning |
|---|---|---|---|---|
| `source.nodes` | integer, at least 11 | 201 | counterflow_zspace, counterflow_cantera, precomputed | Nodes in \(Z\) of the flamelets. The table's \(Z\) nodes are placed on them where an interval holds one. For `precomputed`, the grid the flamelets are mapped onto (`format = "store"`: the store's own) |
| `source.chi_start` | number (1/s) | 0.01 | counterflow_zspace | The smallest \(\chi_{st}\) of the S-curve |
| `source.past_extinction` | number, above 1 | 3 | counterflow_zspace, counterflow_cantera | The extinguished branch reaches this multiple of the extinction \(\chi_{st}\) |
| `source.max_angle` | number (rad) | 0.1 | counterflow_zspace | Largest turn of the S-curve's tangent in one continuation step; smaller puts more flamelets where the curve bends |
| `source.max_dT` | number (K) | 50 | counterflow_zspace | Largest temperature change at any node in one continuation step |
| `source.heat_loss` | list of numbers | none: adiabatic | counterflow_zspace | The [heat-loss levels](guide/fpv-tables.md#heat-loss), which add the axis `H_NORM` to the table: fractions of the adiabatic equilibrium's sensible enthalpy, at least 2, from 0, increasing, below 1, such as `[0.0, 0.1, 0.2, 0.3, 0.4]` |
| `source.heat_loss_method` | string | `"prescribed"` | counterflow_zspace | How a heat-loss level removes enthalpy: `"prescribed"` |

### `counterflow_cantera`

Cantera's counterflow diffusion flames over the S-curve, mapped onto \(Z\)
([The counterflow source](guide/sources-and-models.md#the-counterflow-source)). Also reads
`source.nodes` and `source.past_extinction` above.

| Key | Type | Default | Applies to | Meaning |
|---|---|---|---|---|
| `source.transport` | string | `"unity-lewis"` | counterflow_cantera, premixed_cantera | `"unity-lewis"`, `"mixture-averaged"` or `"multicomponent"`. Mallard reads unity-Lewis tables silently and warns on the others |
| `source.width` | number (m) | 0.1 (counterflow), 0.03 (premixed) | counterflow_cantera, premixed_cantera | The counterflow flame's least domain, widened where the Péclet number needs it; the premixed flame's domain |
| `source.mdot` | number (kg/(m² s)) | 0.01 | counterflow_cantera | The fuel inlet's mass flux of the first flame; the oxidizer's is set for equal momentum |
| `source.strain_factor` | number, above 1 | 1.4 | counterflow_cantera | Factor of the inlet fluxes per step along the burning branch |
| `source.max_flames` | integer, at least 3 | 400 | counterflow_cantera | Most flames of the burning and unstable branches |

### `precomputed`

Flamelets read from files ([The precomputed source](guide/sources-and-models.md#the-precomputed-source)).
Also reads `source.nodes` above.

| Key | Type | Default | Applies to | Meaning |
|---|---|---|---|---|
| `source.format` | string | required | precomputed | `"store"`, `"flamemaster"`, `"cantera"`, `"csv"` or `"hdf5"` |
| `source.path` | string | required | precomputed | The file or directory of the flamelets |

### `premixed_cantera`

Cantera's free premixed flames over the equivalence ratio, for the `fpi` model
([FPI tables](guide/fpi-tables.md)). Also reads `source.transport` and `source.width` above.

| Key | Type | Default | Applies to | Meaning |
|---|---|---|---|---|
| `source.levels` | integer, at least 3 | 101 | premixed_cantera | Levels of progress each flame is resampled onto |
| `source.phi_factor` | number | 1.05 | premixed_cantera | The continuation's first step in \(\phi\), a factor above 1 |
| `source.min_flame_speed` | number (m/s) | 0.05 | premixed_cantera | A flame slower than this counts as beyond the flammability limit |
| `source.phi_min`, `source.phi_max` | number | 0.2, 5 | premixed_cantera | The continuation stops here even where flames still burn; they must bracket 1 |

## `[table]`

| Key | Type | Default | Applies to | Meaning |
|---|---|---|---|---|
| `table.output` | string | required | all | The table's path |
| `table.model` | string | `"fpv"` | all | What the table tabulates: `"fpv"` (with [heat loss](guide/fpv-tables.md#heat-loss) when `source.heat_loss` lists levels) or `"fpi"` (`premixed_cantera` only). `"fpv-h"` is retired |
| `table.progress_variable` | table of species to numbers | `{ H2O = 1 }` without carbon, `{ CO2 = 1, CO = 1, H2O = 1, H2 = 1 }` with carbon | all | Weights of the species' mass fractions in the progress variable \(C\), non-negative |
| `table.species` | list of strings, or `"all"` | `[]` | all | Mass fractions stored for output; the progress variable's are always stored. With `"all"`, only the progress variable's control the grid ([the table's grid](guide/fpv-tables.md#the-tables-grid)) |
| `table.precision` | string | `"float64"` | all | `"float64"` or `"float32"` for the fields; the axes stay float64 |
| `table.tolerance` | number | 0.01 | all | Largest interpolation error of each field but the exponents, relative to its range, to which the grid is placed |
| `table.memory_limit` | number (GiB) | half the memory available when the build starts | all | Largest estimated memory of the build; the grid's placement stops before a grid that would need more, and says what to change |
| `table.monotone_progress` | boolean | `true` | all | Adjust \(C\) to rise along the S-curve (`fpi`: through each flame) where it folds back; `false` keeps \(C\) and orders each column by it ([Remap to Λ](theory/tables.md#remap-to)) |

### `[table.grids.<axis>]`

Fixed nodes for an axis, `Z`, `SZ` or `LAMBDA`, instead of nodes placed to meet `table.tolerance`
([the table's grid](guide/fpv-tables.md#the-tables-grid)). An axis not given here is placed.

| Key | Type | Default | Applies to | Meaning |
|---|---|---|---|---|
| `table.grids.<axis>.nodes` | integer, at least 2 | required | all | Number of nodes |
| `table.grids.<axis>.kind` | string | `"piecewise"` for `Z`, `"power"` for `SZ`, `"uniform"` for `LAMBDA` | all | `"uniform"`, `"power"`, `"piecewise"` or `"log"` |
| `table.grids.<axis>.exponent` | number | 3 | all | (`power`) Nodes at \((k / (n - 1))^p\) |
| `table.grids.<axis>.break` | number | \(\min(2 Z_{st}, 0.5)\) for `Z`, 0.5 otherwise | all | (`piecewise`) Where the uniform spacing changes |
| `table.grids.<axis>.fraction` | number | 0.5 | all | (`piecewise`) Fraction of the intervals below `break` |
| `table.grids.<axis>.smallest` | number | 0.001 | all | (`log`) The first node after 0, geometric from there to 1 |
