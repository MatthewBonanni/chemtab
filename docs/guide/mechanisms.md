# Mechanisms

chemtab takes the chemistry, thermodynamics and transport of a flame from a Cantera mechanism
(a YAML file). Any mechanism Cantera reads works; three are available without a download.

| Name | Mechanism | Species | Reactions | Use |
|---|---|---|---|---|
| `ffcm2.yaml` | FFCM-2, bundled with chemtab | 96 | 1054 | methane and C0 to C4 fuels |
| `gri30.yaml` | GRI-Mech 3.0, shipped with Cantera | 53 | 325 | natural gas; widely used reference |
| `h2o2.yaml` | hydrogen-oxygen subset of GRI-Mech 3.0 with N2, shipped with Cantera | 10 | 29 | hydrogen |

FFCM-2 is chemtab's choice for methane: it is a recent model for fuels up to C4, optimized
against experimental data. `h2o2.yaml` is the choice for hydrogen.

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

The bundled `ffcm2.yaml` is the authors' Cantera file unchanged below a header that names its
source, download date and checksum; removing the header restores the original byte for byte.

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
