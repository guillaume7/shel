"""Geostrophic velocity initial condition (MATLAB parity, Option A).

Mimics the original MATLAB parametric construction rather than computing
finite-difference pressure gradients. In the MATLAB code the geostrophic
"ugeo" and "vgeo" fields are proportional to the displacement from the
domain centre times the elevation field:

    u_T(i,j) =  g/f * (j - j_c) * eta(i,j) / sigma_y^2
    v_T(i,j) = -g/f * (i - i_c) * eta(i,j) / sigma_x^2

with sigma_x = sigma_y = 1 (index units) and i_c, j_c the central T-cell
indices (integer). These T-grid velocities are then interpolated to the
staggered U and V grids. We replicate that logic here for parity and to
keep tests simple. This is a *parametric* geostrophic field, not the
diagnostic one obtained from numerical derivatives of eta.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray

from ..base import VelocityIC
from ..factory import VELOCITY_REGISTRY


class GeostrophicVelocity(VelocityIC):
    def __init__(self, gravity: float = 9.81, sigma_x: float = 1.0, sigma_y: float = 1.0):
        self.g = gravity
        self.sigma_x = sigma_x
        self.sigma_y = sigma_y

    def build(self, grid, **params) -> tuple[NDArray, NDArray]:
        eta = params.get("eta")
        coriolis = params.get("coriolis")
        if eta is None or coriolis is None:
            raise ValueError("GeostrophicVelocity requires 'eta' and 'coriolis'")
        ny, nx = eta.shape
        u = np.zeros((ny, nx + 1))
        v = np.zeros((ny + 1, nx))
        f_safe = np.where(coriolis == 0.0, 1e-12, coriolis)
        # Index grids (T grid indexing)
        j_idx = np.arange(ny).reshape(ny, 1)
        i_idx = np.arange(nx).reshape(1, nx)
        
        # Geostrophic evaluation occurs exactly at analytical T-cell coordinates
        # and assumes bump center at exactly (nx*dx/2, ny*dy/2).
        # We compute relative physical distance:
        X_T_dist = (i_idx + 0.5 - nx / 2) * grid.dx
        Y_T_dist = (j_idx + 0.5 - ny / 2) * grid.dy
        
        ug = (self.g / f_safe) * (2 * Y_T_dist / (self.sigma_y**2)) * eta  # (ny, nx)
        vg = -(self.g / f_safe) * (2 * X_T_dist / (self.sigma_x**2)) * eta  # (ny, nx)
        # Interpolate T -> U (average adjacent T columns)
        u[:, 1:-1] = 0.5 * (ug[:, :-1] + ug[:, 1:])
        # Interpolate T -> V (average adjacent T rows)
        v[1:-1, :] = 0.5 * (vg[:-1, :] + vg[1:, :])
        return u, v


VELOCITY_REGISTRY["geostrophic"] = GeostrophicVelocity
