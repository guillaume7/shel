"""Cylindrical obstruction (zero depth inside radius yields land)."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ..base import BathymetryIC
from ..factory import BATHYMETRY_REGISTRY


class CylinderBathymetry(BathymetryIC):
    def __init__(
        self,
        depth0: float = 1000.0,
        radius_frac: float = 0.1,
        x0: float | None = None,
        y0: float | None = None,
    ):
        self.depth0 = depth0
        self.radius_frac = radius_frac
        self.x0 = x0
        self.y0 = y0

    def build(self, grid, **params) -> NDArray:
        X = grid.x_t
        Y = grid.y_t
        x0 = self.x0 if self.x0 is not None else X.mean()
        y0 = self.y0 if self.y0 is not None else Y.mean()
        L = min(X.max() - X.min(), Y.max() - Y.min())
        R = self.radius_frac * L
        r = np.sqrt((X - x0) ** 2 + (Y - y0) ** 2)
        d = np.full(X.shape, self.depth0)
        d[r <= R] = -1.0  # negative -> land mask later
        return d


BATHYMETRY_REGISTRY["cylinder"] = CylinderBathymetry


class SeamountBathymetry(BathymetryIC):
    """Cylindrical seamount: reduced depth inside radius (stays positive, like MATLAB cylindermap
    used in the Taylor column test case: d = d0 - cylindermap(zeros, 0.3*d0, sx, sy, x0, y0))."""

    def __init__(
        self,
        depth0: float = 1000.0,
        height_frac: float = 0.3,
        radius_frac: float = 0.15,
        sx_frac: float | None = None,
        sy_frac: float | None = None,
        x0: float | None = None,
        y0: float | None = None,
    ):
        self.depth0 = depth0
        self.height_frac = height_frac
        # sx_frac / sy_frac override the uniform radius_frac for elliptic mounts
        self.sx_frac = sx_frac if sx_frac is not None else radius_frac
        self.sy_frac = sy_frac if sy_frac is not None else radius_frac
        self.x0 = x0
        self.y0 = y0

    def build(self, grid, **params) -> NDArray:
        X = grid.x_t
        Y = grid.y_t
        x0 = self.x0 if self.x0 is not None else X.mean()
        y0 = self.y0 if self.y0 is not None else Y.mean()
        Lx = X.max() - X.min()
        Ly = Y.max() - Y.min()
        sx = self.sx_frac * Lx
        sy = self.sy_frac * Ly
        # Sharp elliptic cylinder (MATLAB cylindermap logic)
        inside = ((X - x0) ** 2 / sx ** 2 + (Y - y0) ** 2 / sy ** 2) < 1.0
        d = np.full(X.shape, self.depth0)
        d[inside] = self.depth0 * (1.0 - self.height_frac)
        return d


BATHYMETRY_REGISTRY["seamount"] = SeamountBathymetry
