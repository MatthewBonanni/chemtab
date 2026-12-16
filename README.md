<picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/MatthewBonanni/chemtab/main/docs/images/chemtab_dark.png"><img src="https://raw.githubusercontent.com/MatthewBonanni/chemtab/main/docs/images/chemtab_light.png" alt="chemtab" width="100%"></picture>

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

Documentation: <https://matthewbonanni.github.io/chemtab/>, built from
[`docs/`](https://github.com/MatthewBonanni/chemtab/tree/main/docs).

## What it makes

<p align="center">
<picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/MatthewBonanni/chemtab/main/docs/images/readme-hero-dark.svg"><img src="https://raw.githubusercontent.com/MatthewBonanni/chemtab/main/docs/images/readme-hero-light.svg" alt="A dozen methane flamelets, their path through the stored (Z, Lambda) table, and through the (Z, C) plane it is looked up in" width="100%"></picture>
</p>
<p align="center"><sub>A dozen methane flamelets (FFCM-2), each colored by its Λ at Z<sub>st</sub>, traced into the table's stored (Z̃, Λ) rectangle and the (Z̃, C̃) plane a solver looks it up in (<a href="https://matthewbonanni.github.io/chemtab/guide/fpv-tables/#what-the-table-holds">FPV tables</a>).</sub></p>

<table>
<tr>
<td width="50%" align="center"><picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/MatthewBonanni/chemtab/main/docs/images/readme-s-curve-dark.svg"><img src="https://raw.githubusercontent.com/MatthewBonanni/chemtab/main/docs/images/readme-s-curve-light.svg" alt="The S-curve of the ch4-air preset with three of its flamelets"></picture></td>
<td width="50%" align="center"><picture><source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/MatthewBonanni/chemtab/main/docs/images/readme-variance-dark.svg"><img src="https://raw.githubusercontent.com/MatthewBonanni/chemtab/main/docs/images/readme-variance-light.svg" alt="T0 at Lambda = 1 against Z for growing S_Z, over the beta PDF"></picture></td>
</tr>
<tr>
<td align="center"><sub>Every branch of the S-curve, solved by arc-length continuation (<a href="https://matthewbonanni.github.io/chemtab/theory/flamelets/">Theory</a>).</sub></td>
<td align="center"><sub>The β-PDF spreads the flame until, at S<sub>Z</sub> = 1, the table is the mixing line (<a href="https://matthewbonanni.github.io/chemtab/theory/tables/#the-table-across-s_z">Tables</a>).</sub></td>
</tr>
</table>

New to chemtab? [Get started](https://matthewbonanni.github.io/chemtab/getting-started/): the
[methane tutorial](https://matthewbonanni.github.io/chemtab/getting-started/methane-table/) builds the
default methane table step by step, and the
[input reference](https://matthewbonanni.github.io/chemtab/input/) lists every key of the input file.

## Install

chemtab needs Python 3.10 or newer. As a command-line tool, with [uv](https://docs.astral.sh/uv/):

```bash
uv tool install chemtab
```

or, to use it from Python, into a uv environment of your own:

```bash
uv pip install chemtab
```

`uv pip install "chemtab[plot]"` adds Matplotlib for the figures of the documentation's examples.

## A first table

```bash
chemtab init h2-air         # writes chemtab.toml, a diluted hydrogen flame in air
chemtab run chemtab.toml    # solves the S-curve, writes and checks h2_fpv.h5
```

## Development

```bash
uv venv
uv pip install -e ".[dev]"
uv run pytest                      # tests, docstring coverage and a strict docs build
uv run ruff check . && uv run mypy
uv run mkdocs serve                # the documentation at http://127.0.0.1:8000
```

## Acknowledgments

chemtab is inspired by [FPVgen](https://github.com/IhmeGroup/FPVgen) (written by Matthew Bonanni at FX Lab (Ihme
Group), Stanford University), which generates FPV tables from Cantera
counterflow flames.

## License

Apache License 2.0; see [LICENSE](https://github.com/MatthewBonanni/chemtab/blob/main/LICENSE).
