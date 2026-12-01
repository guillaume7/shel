"""Viscous diffusion tendency for U and V on a C-grid (conservative form).

Matches MATLAB ``ComputeSpaceU_CS`` diffusion:

    ν * d/dx [ H_old * d(u_old)/dx ] + ν * d/dy [ H_old * d(u_old)/dy ]

Evaluated at the **previous** time level (u_old, H_old) for leapfrog stability.
Returns the tendency contribution to the conservative (Hu) equation.
"""

from __future__ import annotations

import numpy as np

Array = np.ndarray


def viscous_tendency(
    U_old: Array,
    V_old: Array,
    H_old: Array,
    nu: float,
    dx: float,
    dy: float,
    *,
    mask_u: Array | None = None,
    mask_v: Array | None = None,
) -> tuple[Array, Array]:
    """Compute ν ∇·(H_old ∇ u_old) on U and V grids (conservative form).

    Parameters
    ----------
    U_old : (ny, nx+1)  velocity at previous time level
    V_old : (ny+1, nx)  velocity at previous time level
    H_old : (ny, nx)    water-column height at previous time level
    nu    : kinematic viscosity
    dx, dy : grid spacings
    mask_u : optional (ny, nx+1) staggered U face mask
    mask_v : optional (ny+1, nx) staggered V face mask
    """
    dU = _conservative_laplacian_u(U_old, H_old, nu, dx, dy, mask_u=mask_u)
    dV = _conservative_laplacian_v(V_old, H_old, nu, dx, dy, mask_v=mask_v)
    return dU, dV


def _conservative_laplacian_u(
    U: Array,
    H: Array,
    nu: float,
    dx: float,
    dy: float,
    *,
    mask_u: Array | None = None,
) -> Array:
    """Conservative Laplacian for U field (ny, nx+1).

    Matches MATLAB ``ComputeSpaceU_CS.m`` lines 76-84:
        + (
            + Nu * mask_u(3:M+1, 2:N-1) .* H_old(2:M,   2:N-1) .* (u_old(3:M+1, 2:N-1) - u_old(2:M,   2:N-1)) / dx
            - Nu * mask_u(1:M-1, 2:N-1) .* H_old(1:M-1, 2:N-1) .* (u_old(2:M,   2:N-1) - u_old(1:M-1, 2:N-1)) / dx
          ) / dx
        + (
            + Nu / dy * mask_u(2:M, 3:N)   .* H_old(2:M, 2:N-1) .* (u_old(2:M, 3:N)   - u_old(2:M, 2:N-1))
            - Nu / dy * mask_u(2:M, 1:N-2) .* H_old(2:M, 1:N-2) .* (u_old(2:M, 2:N-1) - u_old(2:M, 1:N-2))
          ) / dy

    Python (row=y, col=x): U is (ny, nx+1), H is (ny, nx).
    Interior U columns: 1..nx-1. Interior U rows: 1..ny-2.
    """
    ny, nxp1 = U.shape
    nx = nxp1 - 1
    mu = np.ones_like(U, dtype=float) if mask_u is None else np.asarray(mask_u, dtype=float)

    # Diffusion along x (columns 1..nx-1)
    sl = slice(1, nx)
    diff_x = np.zeros_like(U, dtype=float)
    if nx > 1:
        diff_x[:, sl] = (
            nu * mu[:, 2:nxp1] * H[:, 1:nx] * (U[:, 2:nxp1] - U[:, 1:nx]) / dx
            - nu * mu[:, 0 : nx - 1] * H[:, 0 : nx - 1] * (U[:, 1:nx] - U[:, 0 : nx - 1]) / dx
        ) / dx

    # Diffusion along y (rows 1..ny-2, columns 1..nx-1)
    diff_y = np.zeros_like(U, dtype=float)
    if ny > 2 and nx > 1:
        diff_y[1 : ny - 1, sl] = (
            (nu / dy)
            * mu[2:ny, sl]
            * H[1 : ny - 1, sl]
            * (U[2:ny, sl] - U[1 : ny - 1, sl])
            - (nu / dy)
            * mu[0 : ny - 2, sl]
            * H[0 : ny - 2, sl]
            * (U[1 : ny - 1, sl] - U[0 : ny - 2, sl])
        ) / dy

    return diff_x + diff_y


def _conservative_laplacian_v(
    V: Array,
    H: Array,
    nu: float,
    dx: float,
    dy: float,
    *,
    mask_v: Array | None = None,
) -> Array:
    """Conservative Laplacian for V field (ny+1, nx).

    Exact transpose mirror of ``_conservative_laplacian_u``, matching
    MATLAB ``ComputeLeapfrog.m`` calling ``ComputeSpaceU_CS`` on transposed arrays.
    """
    mv_t = None if mask_v is None else np.asarray(mask_v, dtype=float).T
    return _conservative_laplacian_u(V.T, H.T, nu, dy, dx, mask_u=mv_t).T


__all__ = ["viscous_tendency"]
