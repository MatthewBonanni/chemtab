# Sources and models

A table is built in two independent steps. A **source** solves thermochemical states: the steady
flamelets of an S-curve, for instance. A **model** tabulates them on its own axes: FPV on
\((Z, S_Z, \Lambda)\). The input names one of each, and either can change without the other.

```toml
[source]
type = "zspace"       # chemtab.sources.SOURCES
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
| `"zspace"` | steady flamelets in \(Z\) over the whole S-curve ([Flamelets and S-curves](flamelets.md)) | `chi_st` (1/s), `branch` |

A source returns a `StateSet` (`chemtab.states`): \(n\) states on the nodes of one coordinate,
their temperature \((n, n_\mathrm{nodes})\) and full mass fractions
\((n, n_\mathrm{nodes}, K)\), one pressure, named labels per state, the two streams when it is
non-premixed, and the settings that determine it, which are its store's key.

## Models

| `model` | Axes | Takes |
|---|---|---|
| `"fpv"` | \(Z, S_Z, \Lambda\) | non-premixed states on \(Z\) with their streams ([FPV tables](fpv-tables.md)) |

## Adding a source

A source is a frozen dataclass of its settings in `chemtab/sources/`, registered by its `type` in
`chemtab.sources.SOURCES`, with

- `name`, its `type`;
- `parse(section, fuel, oxidizer)`, a classmethod that reads its keys from the `[source]` section
  through `chemtab.config.Reader`, so that an unused key is an error;
- `solve(gas, mechanism, mechanism_sha256, store)`, its states, read from and written to the store
  at that path when one is given;
- `off_table(gas, states)`, one state between two of its states and not among them, which the
  table's off-table check compares with the table;
- `describe()`, what it solves in a few words, for `chemtab run`'s output.

A source for a model that needs streams passes them in its `StateSet`.

## Adding a model

A model is a function in `chemtab.models.MODELS`,
`build(gas, states, progress_weights, species, provenance, *, grids, tolerance, log)`, that returns
the `Table` and a report with at least each field's `interpolation_error`. It refuses states it
cannot tabulate, with a `ValueError` that says why.
