"""Fixed grid kinds and splitting intervals."""

from __future__ import annotations

import numpy as np
import pytest

from chemtab.grids import Grid, split


@pytest.mark.parametrize(
    "grid, expected",
    [
        (Grid("uniform", 5), [0.0, 0.25, 0.5, 0.75, 1.0]),
        (Grid("power", 3, {"exponent": 3.0}), [0.0, 0.125, 1.0]),
        (Grid("piecewise", 5, {"break": 0.1, "fraction": 0.5}), [0.0, 0.05, 0.1, 0.55, 1.0]),
        (Grid("log", 4, {"smallest": 0.01}), [0.0, 0.01, 0.1, 1.0]),
    ],
)
def test_grid_kinds(grid: Grid, expected: list[float]) -> None:
    np.testing.assert_allclose(grid.nodes(), expected, rtol=1e-12)


def test_grid_refuses_wrong_parameters() -> None:
    with pytest.raises(ValueError, match="takes"):
        Grid("power", 5)
    with pytest.raises(ValueError, match="break"):
        Grid("piecewise", 5, {"break": 1.5, "fraction": 0.5}).nodes()


def test_split_divides_each_interval() -> None:
    x = np.array([0.0, 1.0, 3.0])
    np.testing.assert_allclose(split(x, np.array([4, 1])), [0.0, 0.25, 0.5, 0.75, 1.0, 3.0])
