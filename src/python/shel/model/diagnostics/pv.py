"""Potential vorticity diagnostic field utilities.

Implements MATLAB-style potential vorticity workflow from
``computePotentialVorticity_w.m``:

1. Build corner-grid vorticity ``curl_w``.
2. Add Coriolis term.
3. Apply corner/edge/interior depth denominator rules on W-grid.
4. Interpolate W-grid PV to T-grid with 4-corner averaging and T-mask.
"""

from __future__ import annotations

from typing import Dict

import numpy as np
from numpy.typing import NDArray

from ..grid import Grid  # type: ignore
from .fields import FieldDiagnostics


def _coriolis_to_w_grid(f: NDArray, ny: int, nx: int) -> NDArray:
    """Map T-grid coriolis (ny,nx) to W-grid (ny+1,nx+1) by local averaging."""
    f_arr = np.asarray(f)
    if f_arr.ndim == 0:
        return np.full((ny + 1, nx + 1), float(f_arr))

    out = np.zeros((ny + 1, nx + 1), dtype=f_arr.dtype)
    out[1:ny, 1:nx] = 0.25 * (
        f_arr[0 : ny - 1, 0 : nx - 1]
        + f_arr[1:ny, 0 : nx - 1]
        + f_arr[0 : ny - 1, 1:nx]
        + f_arr[1:ny, 1:nx]
    )
    out[0, 0] = f_arr[0, 0]
    out[0, nx] = f_arr[0, nx - 1]
    out[ny, 0] = f_arr[ny - 1, 0]
    out[ny, nx] = f_arr[ny - 1, nx - 1]
    out[1:ny, 0] = 0.5 * (f_arr[0 : ny - 1, 0] + f_arr[1:ny, 0])
    out[1:ny, nx] = 0.5 * (f_arr[0 : ny - 1, nx - 1] + f_arr[1:ny, nx - 1])
    out[0, 1:nx] = 0.5 * (f_arr[0, 0 : nx - 1] + f_arr[0, 1:nx])
    out[ny, 1:nx] = 0.5 * (f_arr[ny - 1, 0 : nx - 1] + f_arr[ny - 1, 1:nx])
    return out


def _safe_div(num: NDArray, den: NDArray) -> NDArray:
    den_safe = np.where(np.abs(den) < 1e-12, 1e-12, den)
    return num / den_safe


def potential_vorticity(
    u: NDArray, v: NDArray, H: NDArray, f: NDArray, grid: Grid
) -> NDArray:
    """Compute MATLAB-style barotropic potential vorticity on T cells.

    Parameters
    ----------
    u, v : ndarray
        Velocity components on C-grid (U and V staggering).
    H : ndarray (ny, nx)
        Total depth (bathymetry + surface elevation).
    f : ndarray (ny, nx)
        Coriolis parameter on T cells.
    grid : Grid
        Grid instance (for dimensions & spacing).

    Returns
    -------
    ndarray (ny, nx)
        Potential vorticity field ( (ζ+f)/H ).
    """
    ny, nx = grid.ny, grid.nx

    intermediates = FieldDiagnostics.intermediates(u, v, grid)
    curl_w = intermediates["curl_w"]  # (ny+1, nx+1)

    q_w = curl_w + _coriolis_to_w_grid(np.asarray(f), ny, nx)

    if ny > 1 and nx > 1:
        q_w[1:ny, 1:nx] = _safe_div(
            4.0 * q_w[1:ny, 1:nx],
            H[1:ny, 1:nx] + H[0 : ny - 1, 1:nx] + H[0 : ny - 1, 0 : nx - 1] + H[1:ny, 0 : nx - 1],
        )

    q_w[0, 0] = _safe_div(np.array(q_w[0, 0]), np.array(H[0, 0]))
    q_w[0, nx] = _safe_div(np.array(q_w[0, nx]), np.array(H[0, nx - 1]))
    q_w[ny, 0] = _safe_div(np.array(q_w[ny, 0]), np.array(H[ny - 1, 0]))
    # MATLAB computePotentialVorticity_w.m:35 divides NE corner (M+1, N+1) by
    # H(M, 1) — transposed from MATLAB (x, y) to Python (y, x), that is H[0, nx - 1].
    q_w[ny, nx] = _safe_div(np.array(q_w[ny, nx]), np.array(H[0, nx - 1]))

    if ny > 1:
        q_w[1:ny, 0] = _safe_div(2.0 * q_w[1:ny, 0], H[1:ny, 0] + H[0 : ny - 1, 0])
        q_w[1:ny, nx] = _safe_div(
            2.0 * q_w[1:ny, nx], H[0 : ny - 1, nx - 1] + H[1:ny, nx - 1]
        )
    if nx > 1:
        q_w[0, 1:nx] = _safe_div(2.0 * q_w[0, 1:nx], H[0, 1:nx] + H[0, 0 : nx - 1])
        q_w[ny, 1:nx] = _safe_div(
            2.0 * q_w[ny, 1:nx], H[ny - 1, 1:nx] + H[ny - 1, 0 : nx - 1]
        )

    if hasattr(grid, "mask") and grid.mask is not None:
        mask_t = (grid.mask == 0).astype(H.dtype)
    else:
        mask_t = np.ones((ny, nx), dtype=H.dtype)

    q_t = 0.25 * mask_t * (
        q_w[0:ny, 0:nx] + q_w[1 : ny + 1, 0:nx] + q_w[1 : ny + 1, 1 : nx + 1] + q_w[0:ny, 1 : nx + 1]
    )
    return q_t


def as_dict(
    u: NDArray, v: NDArray, H: NDArray, f: NDArray, grid: Grid
) -> Dict[str, NDArray]:
    return {"potential_vorticity": potential_vorticity(u, v, H, f, grid)}


__all__ = ["potential_vorticity", "as_dict"]
