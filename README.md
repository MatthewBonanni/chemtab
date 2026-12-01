# chemtab

chemtab builds chemistry tables for CFD in [Mallard](https://github.com/MatthewBonanni/mallard)'s table format.

- **Models** (`[table] model`):
  - `fpv`: flamelet/progress-variable, with presumed PDFs.
- **Sources** (`[source] type`):
  - `zspace`: chemtab's steady flamelet solver in mixture-fraction space. It traces the whole
    S-curve (burning, unstable, and extinguished branches) by arc-length continuation.
  - `cantera_counterflow`: [Cantera](https://cantera.org)'s counterflow diffusion flame solver,
    traced along the same three branches.
- **Mechanisms:** any Cantera mechanism.

Documentation: <https://matthewbonanni.github.io/chemtab/>, built from
[`docs/`](docs/index.md).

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
