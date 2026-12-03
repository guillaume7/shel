"""Step shelf bathymetry IC.

Supports two modes:
- ``matlab_slanted`` (default): parity with MATLAB ``makestep``
- ``vertical``: legacy vertical split retained for backward compatibility
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ..base import BathymetryIC
from ..factory import BATHYMETRY_REGISTRY


class StepBathymetry(BathymetryIC):
    def __init__(
        self,
        depth_shallow: float = 100.0,
        depth_deep: float = 1000.0,
        x_frac: float = 0.3,
        mode: str = "matlab_slanted",
    ):
        self.depth_shallow = depth_shallow
        self.depth_deep = depth_deep
        self.x_frac = x_frac
        self.mode = mode

    def build(self, grid, **params) -> NDArray:
        mode = str(params.get("mode", self.mode)).lower()

        if mode == "vertical":
            nx = grid.nx
            cutoff = int(self.x_frac * nx)
            d = np.full((grid.ny, grid.nx), self.depth_deep)
            d[:, :cutoff] = self.depth_shallow
            return d

        # MATLAB parity mode (makestep):
        # if j < 0.9*i + j0, bath(i,j) = depth
        # MATLAB indices are 1-based with i along x and j along y.
        ny, nx = grid.ny, grid.nx
        j0 = ny / 5.0
        x_idx_1b = np.arange(1, nx + 1)[None, :]  # i
        y_idx_1b = np.arange(1, ny + 1)[:, None]  # j
        shallow_mask = y_idx_1b < (0.9 * x_idx_1b + j0)

        d = np.full((ny, nx), self.depth_deep)
        d[shallow_mask] = self.depth_shallow
        return d


BATHYMETRY_REGISTRY["step"] = StepBathymetry
