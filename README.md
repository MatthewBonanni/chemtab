# chemtab

chemtab builds chemistry tables for CFD in [Mallard](https://github.com/MatthewBonanni/mallard)'s table format,
from two components:

- **Models** define a table: its variables, its fields, and how they follow from thermochemical states.
- **Sources** supply those states: chemtab's own solvers, third-party solvers such as
  [Cantera](https://cantera.org), or precomputed data.

The models and sources below are a first set; more of both are coming.

**Models** (`[table] model`):

- `fpv`: flamelet/progress-variable, with presumed PDFs.
- `fpv-h`: FPV with heat loss, on a normalized-enthalpy axis.

**Sources** (`[source] type`):

- `counterflow_zspace`: chemtab's steady flamelet solver in mixture-fraction space. It traces the whole S-curve
  (burning, unstable, and extinguished branches) by arc-length continuation.
- `counterflow_cantera`: Cantera's counterflow diffusion flame solver, traced along the same three
  branches.
- `precomputed`: flamelets read from files in chemtab's flamelet store, FlameMaster, Cantera, CSV, or
  HDF5 format.

Every source runs with any Cantera mechanism.

**Compatibility:**

| Model | `counterflow_zspace` | `counterflow_cantera` | `precomputed` |
|---|---|---|---|
| `fpv` | yes | yes | yes |
| `fpv-h` | yes | no | no |

Documentation: <https://matthewbonanni.github.io/chemtab/>, built from
[`docs/`](docs/index.md).

## What it makes

![Peak temperature of every flamelet of the ch4-air preset against the stoichiometric scalar dissipation rate](docs/images/ch4-s-curve-light.svg#gh-light-mode-only)
![Peak temperature of every flamelet of the ch4-air preset against the stoichiometric scalar dissipation rate](docs/images/ch4-s-curve-dark.svg#gh-dark-mode-only)

The flamelets of the `ch4-air` preset (methane in air, FFCM-2): burning, unstable, and extinguished
branches of one S-curve ([FPV tables](https://matthewbonanni.github.io/chemtab/guide/fpv-tables/)).

![T0 and the source of C of the ch4-air table on slices through its volume](docs/images/table-volume-light.svg#gh-light-mode-only)
![T0 and the source of C of the ch4-air table on slices through its volume](docs/images/table-volume-dark.svg#gh-dark-mode-only)

Its table's temperature and progress-variable source on slices through the volume
(Z̃, S<sub>Z</sub>, Λ) ([From flamelets to a table](https://matthewbonanni.github.io/chemtab/theory/tables/)).

![T0, the source of C and the mean C of the ch4-air table over Z and LAMBDA at five S_Z](docs/images/table-sz-maps-light.svg#gh-light-mode-only)
![T0, the source of C and the mean C of the ch4-air table over Z and LAMBDA at five S_Z](docs/images/table-sz-maps-dark.svg#gh-dark-mode-only)

The same table over (Z̃, Λ) as the variance S<sub>Z</sub> grows to 1, where every flamelet
becomes the mixing line ([The table across S_Z](https://matthewbonanni.github.io/chemtab/theory/tables/#the-table-across-s_z)).

## Install

```bash
uv venv
uv pip install "chemtab @ git+https://github.com/MatthewBonanni/chemtab"
```

## A first table

```bash
uv run chemtab init h2-air         # writes chemtab.toml, a diluted hydrogen flame in air
uv run chemtab run chemtab.toml    # solves the S-curve, writes and checks h2_fpv.h5
```

## Development

```bash
uv venv
uv pip install -e ".[dev]"
uv run pytest                      # tests, docstring coverage and a strict docs build
uv run ruff check . && uv run mypy
uv run mkdocs serve                # the documentation at http://127.0.0.1:8000
```

Figures in the documentation are light/dark SVG pairs drawn by `tools/docs/*.py`.

## Acknowledgments

chemtab is inspired by [FPVgen](https://github.com/IhmeGroup/FPVgen) (written by Matthew Bonanni at FX Lab (Ihme
Group), Stanford University), which generates FPV tables from Cantera
counterflow flames.

## License

Apache License 2.0; see [LICENSE](LICENSE).
