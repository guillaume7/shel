"""Grid mask construction utilities (Phase 2).

Faithful Python port of MATLAB mask logic in `model_handles.m` lines ~335-374.

Conventions (Arakawa C-grid):
    T cells (scalar points eta,H,tracers,bathymetry): shape (ny, nx)
    U faces (zonal velocity u): shape (ny, nx+1)
    V faces (meridional velocity v): shape (ny+1, nx)
    Q/F corners / vorticity points: shape (ny+1, nx+1) (future)

Land/Water Encoding:
    1 -> water
    0 -> land (masked / removed)

Functions herein are *pure*: they do not mutate the provided mask arrays.
"""

from __future__ import annotations

from typing import Tuple

import numpy as np
from numpy.typing import NDArray

__all__ = [
    "build_staggered_masks",
    "apply_noslip_flux_masks",
    "build_corner_mask",
    "build_all_masks",
    "mask_velocities",
]


def build_staggered_masks(
    mask_t: NDArray[np.integer],
) -> Tuple[NDArray[np.int_], NDArray[np.int_]]:
    """Build U and V staggered masks from T-cell land mask.

    Replicates the MATLAB loops:
        if mask(i,j) == 0:
            mask_u(i,j) = mask_u(i+1,j) = 0
            mask_v(i,j) = mask_v(i,j+1) = 0

    Vectorized approach:
        For each land T cell, zero the adjacent U/V faces that touch it.

    Parameters
    ----------
    mask_t : (ny, nx) int array
        T-cell mask (1 water, 0 land).

    Returns
    -------
    mask_u : (ny, nx+1) int array
    mask_v : (ny+1, nx) int array
    """
    ny, nx = mask_t.shape
    mask_u = np.ones((ny, nx + 1), dtype=int)
    mask_v = np.ones((ny + 1, nx), dtype=int)

    # Land cell indices
    land = np.where(mask_t == 0)
    if land[0].size == 0:
        return mask_u, mask_v

    i_t = land[0]
    j_t = land[1]

    # U faces: (ny, nx+1). Land cell at (i,j) affects (i,j) and (i,j+1) in MATLAB 1-based.
    # In 0-based Python: affects (i,j) and (i,j+1) provided j+1 <= nx.
    mask_u[i_t, j_t] = 0
    inside = (
        j_t + 1 <= nx
    )  # j_t max is nx-1 so j_t+1 <= nx always True, but keep explicit.
    mask_u[i_t[inside], j_t[inside] + 1] = 0

    # V faces: (ny+1, nx). Land cell at (i,j) affects (i,j) and (i+1,j) in MATLAB 1-based.
    mask_v[i_t, j_t] = 0
    inside_i = i_t + 1 <= ny  # V has ny+1 rows (0..ny), so i_t+1 <= ny always includes top face
    mask_v[i_t[inside_i] + 1, j_t[inside_i]] = 0

    return mask_u, mask_v


def apply_noslip_flux_masks(
    mask_t: NDArray[np.integer], mask_u: NDArray[np.int_], mask_v: NDArray[np.int_]
) -> Tuple[NDArray[np.int_], NDArray[np.int_]]:
    """Derive noslip flux masks (mask_u, mask_v) from T mask per MATLAB logic.

    MATLAB (``fillfields.m:218-231``; 1-based ``(i=x, j=y)``):
        mask_u(i,j) = mask(i  ,j+1) * mask(i  ,j-1) * mask(i-1,j+1) * mask(i-1,j-1)  # i=2:M, j=2:N-1
        mask_v(i,j) = mask(i+1,  j) * mask(i+1,j-1) * mask(i-1,  j) * mask(i-1,j-1)  # i=2:M-1, j=2:N

    In Python 0-based ``(r=y, c=x)``:
        mu[r, c] = mask_t[r+1, c] * mask_t[r-1, c] * mask_t[r+1, c-1] * mask_t[r-1, c-1]  # r=1..ny-2, c=1..nx-1
        mv[r, c] = mask_t[r, c+1] * mask_t[r-1, c+1] * mask_t[r, c-1] * mask_t[r-1, c-1]  # r=1..ny-1, c=1..nx-2

    We recompute new arrays (do not mutate inputs) limited to interior indices.
    """
    ny, nx = mask_t.shape
    mu = mask_u.copy()
    mv = mask_v.copy()

    if ny > 2 and nx > 1:
        r_idx = np.arange(1, ny - 1)
        c_idx = np.arange(1, nx)
        R, C = np.meshgrid(r_idx, c_idx, indexing="ij")
        mu[R, C] *= (
            mask_t[R + 1, C]
            * mask_t[R - 1, C]
            * mask_t[R + 1, C - 1]
            * mask_t[R - 1, C - 1]
        )

    if ny > 1 and nx > 2:
        r_idx_v = np.arange(1, ny)
        c_idx_v = np.arange(1, nx - 1)
        R, C = np.meshgrid(r_idx_v, c_idx_v, indexing="ij")
        mv[R, C] *= (
            mask_t[R, C + 1]
            * mask_t[R - 1, C + 1]
            * mask_t[R, C - 1]
            * mask_t[R - 1, C - 1]
        )

    return mu, mv


def build_corner_mask(mask_t: NDArray[np.integer]) -> NDArray[np.int_]:
    """Build corner (Q) mask as product of adjacent T cells.

    A corner (i,j) in Q grid touches up to 4 T cells:
        (i-1,j-1), (i-1,j), (i,j-1), (i,j) in Python 0-based indexing.
    For boundary corners fewer cells exist; we treat missing outside-domain
    cells as water (factor 1) so that edge corners reflect the interior
    water presence without artificially zeroing.
    """
    ny, nx = mask_t.shape
    mq = np.ones((ny + 1, nx + 1), dtype=int)
    # Interior corners depend on 4 adjacent T cells
    mq[1:ny, 1:nx] = (
        mask_t[0 : ny - 1, 0 : nx - 1]
        * mask_t[0 : ny - 1, 1:nx]
        * mask_t[1:ny, 0 : nx - 1]
        * mask_t[1:ny, 1:nx]
    )
    # Edges: use available adjacent T cells (already 1 by default elsewhere)
    # Top edge (i=0): depends on first row of T cells horizontally
    mq[0, 1:nx] = mask_t[0, 0 : nx - 1] * mask_t[0, 1:nx]
    # Bottom edge (i=ny): last row
    mq[ny, 1:nx] = mask_t[ny - 1, 0 : nx - 1] * mask_t[ny - 1, 1:nx]
    # Left edge (j=0)
    mq[1:ny, 0] = mask_t[0 : ny - 1, 0] * mask_t[1:ny, 0]
    # Right edge (j=nx)
    mq[1:ny, nx] = mask_t[0 : ny - 1, nx - 1] * mask_t[1:ny, nx - 1]
    # Corners remain 1 if any adjacent T is water; if all adjacent (1 or 2) T cells are 0 set to 0
    mq[0, 0] = mask_t[0, 0]
    mq[0, nx] = mask_t[0, nx - 1]
    mq[ny, 0] = mask_t[ny - 1, 0]
    mq[ny, nx] = mask_t[ny - 1, nx - 1]
    return mq


def build_all_masks(
    mask_t: NDArray[np.integer], noslip: bool = False
) -> Tuple[NDArray[np.int_], NDArray[np.int_], NDArray[np.int_]]:
    """Convenience wrapper: construct U/V/Q masks with optional noslip processing.

    Returns
    -------
    mask_u, mask_v, mask_q
    """
    mu, mv = build_staggered_masks(mask_t)
    if noslip:
        mu, mv = apply_noslip_flux_masks(mask_t, mu, mv)
    mq = build_corner_mask(mask_t)
    return mu, mv, mq


def mask_velocities(
    u: NDArray, v: NDArray, mask_u: NDArray, mask_v: NDArray
) -> Tuple[NDArray, NDArray]:
    """Apply staggered masks to velocity components (pure function).

    Parameters
    ----------
    u : (ny, nx+1) array
    v : (ny+1, nx) array
    mask_u : (ny, nx+1) int array
    mask_v : (ny+1, nx) int array

    Returns
    -------
    u_masked, v_masked : arrays with land / noslip faces zeroed.
    """
    return u * mask_u, v * mask_v
