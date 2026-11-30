from importlib.resources import files

import cantera as ct

from chemtab.mechanism import BUNDLED, mechanism_path


def test_bundled_mechanisms_listed_and_loadable():
    """Every file in chemtab/mechanisms has a BUNDLED entry with a citation, and every entry loads."""
    shipped = {p.name for p in files("chemtab").joinpath("mechanisms").iterdir() if p.name.endswith(".yaml")}
    assert shipped == set(BUNDLED)
    for name, m in BUNDLED.items():
        assert m.citation and m.url.startswith("https://")
        assert ct.Solution(mechanism_path(name)).n_species > 0
