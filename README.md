# chemtab

A chemistry table generator for CFD. chemtab computes the thermochemical
states of a combustion model (steady flamelets for flamelet/progress-variable
(FPV) tables first, then FGM, heat loss, pressure and more), integrates
presumed PDFs, places the table's nodes to meet an interpolation tolerance, and
writes the table in [Mallard](https://github.com/MatthewBonanni/mallard)'s
format.

**Status: early development.** The agreed design is in
[docs/design.md](docs/design.md). Implemented so far: the steady flamelet
solver in mixture-fraction space with arclength continuation
(`chemtab.sources.zspace`), validated in [docs/spike-zspace.md](docs/spike-zspace.md).

## Development

```bash
uv venv
uv pip install -e ".[dev]"
uv run pytest
uv run ruff check . && uv run mypy
```

## Planned use

```bash
uv pip install chemtab
chemtab init h2-air        # writes chemtab.toml for a sample case
chemtab run chemtab.toml   # solves the flamelets and writes the table
```

Python users get the same thing from `chemtab.build(config)`, which returns the
table as NumPy arrays with named axes.

## Acknowledgments

chemtab is inspired by [FPVgen](https://github.com/IhmeGroup/FPVgen) (written by Matthew Bonanni at FX Lab (Ihme
Group), Stanford University), which generates FPV tables from Cantera
counterflow flames.

## Bundled mechanisms

`ffcm2.yaml`: FFCM-2, the Foundational Fuel Chemistry Model Version 2.0
(Y. Zhang, W. Dong, L. Vandewalle, R. Xu, G.P. Smith and H. Wang, 2023,
<https://web.stanford.edu/group/haiwanglab/FFCM2>), unchanged except for a
header naming its source. `chemtab.mechanism.mechanism_path("ffcm2.yaml")`
resolves it; Cantera's own mechanisms resolve by name as usual.

## License

Apache License 2.0; see [LICENSE](LICENSE).
