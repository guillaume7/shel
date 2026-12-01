"""Circular island bathymetry.

Modes:
- ``matlab_land`` (default): set island cells to negative land sentinel
- ``shoal``: legacy shallower-water island
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ..base import BathymetryIC
from ..factory import BATHYMETRY_REGISTRY


class IslandBathymetry(BathymetryIC):
    def __init__(
        self,
        depth0: float = 1000.0,
        raise_height: float = 900.0,
        radius_frac: float = 0.1,
        x0: float | None = None,
        y0: float | None = None,
        mode: str = "matlab_land",
        land_value: float = -1.0,
    ):
        self.depth0 = depth0
        self.raise_height = raise_height
        self.radius_frac = radius_frac
        self.x0 = x0
        self.y0 = y0
        self.mode = mode
        self.land_value = land_value

    def build(self, grid, **params) -> NDArray:
        X = grid.x_t
        Y = grid.y_t
        x0 = self.x0 if self.x0 is not None else X.mean()
        y0 = self.y0 if self.y0 is not None else Y.mean()
        l_x = X.max() - X.min()
        l_y = Y.max() - Y.min()
        R = self.radius_frac * min(l_x, l_y)
        r = np.sqrt((X - x0) ** 2 + (Y - y0) ** 2)

        mode = str(params.get("mode", self.mode)).lower()
        if mode == "shoal":
            island = np.where(r <= R, self.raise_height, 0.0)
            return np.full(X.shape, self.depth0) - island

        d = np.full(X.shape, self.depth0)
        d[r <= R] = float(params.get("land_value", self.land_value))
        return d


BATHYMETRY_REGISTRY["island"] = IslandBathymetry
