# Mechanisms

chemtab takes the chemistry, thermodynamics and transport of a flame from a Cantera mechanism
(a YAML file). Any mechanism Cantera reads works: one bundled with chemtab, one shipped with
Cantera, or a file of your own.

| Name | Mechanism | Species | Reactions | Source | Use |
|---|---|---|---|---|---|
| `ffcm2.yaml` | FFCM-2 | 96 | 1054 | bundled with chemtab | methane and C0 to C4 fuels |
| `gri30.yaml` | GRI-Mech 3.0 | 53 | 325 | shipped with Cantera | natural gas; widely used reference |
| `h2o2.yaml` | hydrogen-oxygen subset of GRI-Mech 3.0 with N2 | 10 | 29 | shipped with Cantera | hydrogen |

FFCM-2 is chemtab's choice for methane: it is a recent model for fuels up to C4, optimized
against experimental data. `h2o2.yaml` is the choice for hydrogen.

![The S-curve of methane in air with FFCM-2 and with GRI-Mech 3.0](../images/mechanisms-light.svg#gh-light-mode-only)
![The S-curve of methane in air with FFCM-2 and with GRI-Mech 3.0](../images/mechanisms-dark.svg#gh-dark-mode-only)

The `ch4-air` preset's S-curve, solved by the counterflow zspace source with FFCM-2 and with
GRI-Mech 3.0, all three branches of each. GRI-Mech 3.0 extinguishes at 28.6 1/s and 1797 K,
FFCM-2 at 29.4 1/s and 1791 K, and GRI-Mech 3.0 burns a few tens of kelvins hotter along the
burning branch. The unstable branches part more: at their lowest \(\chi_{st}\), near 0.01 1/s,
GRI-Mech 3.0's peaks at 979 K and FFCM-2's at 1146 K. A table depends on its mechanism, which is why it records the mechanism's name
and checksum.

## Resolving a name

`chemtab.mechanism.mechanism_path` returns the path of a mechanism bundled with chemtab and any
other name unchanged, so Cantera's own data directories and your files resolve as usual:

```python
import cantera as ct
from chemtab.mechanism import mechanism_path

gas = ct.Solution(mechanism_path("ffcm2.yaml"))  # bundled with chemtab
gas = ct.Solution(mechanism_path("gri30.yaml"))  # shipped with Cantera
gas = ct.Solution(mechanism_path("my_mech.yaml"))  # a file of your own
```

## Bundled mechanisms

The bundled mechanisms are the files in `src/chemtab/mechanisms/`, and `chemtab.mechanism.BUNDLED`
lists them with their citations:

```python
from chemtab.mechanism import BUNDLED

for m in BUNDLED.values():
    print(f"{m.file}: {m.title} ({m.scope}). {m.citation}, {m.url}")
```

Each file is the authors' Cantera YAML unchanged below a header that names its source, download
date and checksum; removing the header restores the original byte for byte.

To bundle another mechanism, with its authors' permission to redistribute it:

1. Add the Cantera YAML file to `src/chemtab/mechanisms/`, with that header.
2. Add its entry, a `BundledMechanism` with title, scope, citation and URL, to `BUNDLED` in
   `src/chemtab/mechanism.py`.
3. Add its row to the table above.

The test suite fails if a file has no entry, an entry has no file, or Cantera cannot load a
bundled mechanism.

## Citing a mechanism

Results computed with a mechanism should cite it:

- **FFCM-2:** Y. Zhang, W. Dong, L. Vandewalle, R. Xu, G. P. Smith and H. Wang, Foundational Fuel
  Chemistry Model Version 2.0 (FFCM-2), 2023, <https://web.stanford.edu/group/haiwanglab/FFCM2>.
- **GRI-Mech 3.0** and its hydrogen subset `h2o2.yaml`: G. P. Smith, D. M. Golden, M. Frenklach,
  N. W. Moriarty, B. Eiteneer, M. Goldenberg, C. T. Bowman, R. K. Hanson, S. Song,
  W. C. Gardiner Jr., V. V. Lissianski and Z. Qin, GRI-Mech 3.0,
  <http://combustion.berkeley.edu/gri-mech/>.
- **Cantera,** which evaluates the rates and properties: D. G. Goodwin, H. K. Moffat,
  I. Schoegl, R. L. Speth and B. W. Weber, Cantera: An object-oriented software toolkit for
  chemical kinetics, thermodynamics, and transport processes, <https://www.cantera.org>, with the
  version you used.
