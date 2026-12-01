"""Uniform velocity initial condition: constant u and v on staggered grids."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ..base import VelocityIC
from ..factory import VELOCITY_REGISTRY


class UniformVelocity(VelocityIC):
    def __init__(self, u: float = 0.0, v: float = 0.0):
        self.u = float(u)
        self.v = float(v)

    def build(self, grid, **params) -> tuple[NDArray, NDArray]:
        u_field = np.full((grid.ny, grid.nx + 1), self.u, dtype=float)
        v_field = np.full((grid.ny + 1, grid.nx), self.v, dtype=float)
        return u_field, v_field


VELOCITY_REGISTRY["uniform"] = UniformVelocity
