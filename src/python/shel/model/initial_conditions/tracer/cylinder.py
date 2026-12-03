"""Cylindrical / elliptical tracer distribution matching MATLAB ``cylindermap.m``."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ..base import TracerIC
from ..factory import TRACER_REGISTRY


class CylinderTracer(TracerIC):
    """Uniform tracer value ``c0`` inside an ellipse ``((x-xc)/rx)^2 + ((y-yc)/ry)^2 < 1``.

    Matches MATLAB ``fillfields.m:257`` + ``cylindermap.m``:
      ``Tr = cylindermap(zeros(M,N), c0, TrR, TrR, M*dx*0.5 - TrXo, N*dy*0.5 - TrYo)``
    """

    def __init__(
        self,
        c0: float = 1.0,
        radius: float | None = None,
        rx: float | None = None,
        ry: float | None = None,
        x_center: float | None = None,
        y_center: float | None = None,
        x_offset: float = 0.0,
        y_offset: float = 0.0,
    ):
        self.c0 = float(c0)
        self.rx = float(rx if rx is not None else (radius if radius is not None else 1.0))
        self.ry = float(ry if ry is not None else (radius if radius is not None else self.rx))
        self.x_center = x_center
        self.y_center = y_center
        self.x_offset = float(x_offset)
        self.y_offset = float(y_offset)

    def build(self, grid, **params) -> NDArray:
        X = grid.x_t
        Y = grid.y_t
        xc = (
            float(self.x_center)
            if self.x_center is not None
            else grid.x_origin + grid.nx * grid.dx * 0.5 - self.x_offset
        )
        yc = (
            float(self.y_center)
            if self.y_center is not None
            else grid.y_origin + grid.ny * grid.dy * 0.5 - self.y_offset
        )
        out = np.zeros_like(X, dtype=float)
        inside = ((X - xc) ** 2) / (self.rx**2) + ((Y - yc) ** 2) / (self.ry**2) < 1.0
        out[inside] = self.c0
        return out


TRACER_REGISTRY["cylinder"] = CylinderTracer
