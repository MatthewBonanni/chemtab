# chemtab

Chemistry tables for CFD. chemtab solves the steady flamelet equations in
mixture-fraction space with any [Cantera](https://cantera.org) mechanism and
traces the whole S-curve, stable branch, extinction and unstable branch, in one
pass of arc-length continuation. It is written to produce tables for
[Mallard](https://github.com/MatthewBonanni/mallard).

Documentation: <https://matthewbonanni.github.io/chemtab/>, built from
[`docs/`](docs/index.md).

## Install

```bash
uv venv
uv pip install "chemtab @ git+https://github.com/MatthewBonanni/chemtab"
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

## Bundled mechanisms

`ffcm2.yaml`: FFCM-2, the Foundational Fuel Chemistry Model Version 2.0
(Y. Zhang, W. Dong, L. Vandewalle, R. Xu, G.P. Smith and H. Wang, 2023,
<https://web.stanford.edu/group/haiwanglab/FFCM2>), unchanged except for a
header naming its source. `chemtab.mechanism.mechanism_path("ffcm2.yaml")`
resolves it; Cantera's own mechanisms resolve by name as usual.

## Acknowledgments

chemtab is inspired by [FPVgen](https://github.com/IhmeGroup/FPVgen) (written by Matthew Bonanni at FX Lab (Ihme
Group), Stanford University), which generates FPV tables from Cantera
counterflow flames.

## License

Apache License 2.0; see [LICENSE](LICENSE).
