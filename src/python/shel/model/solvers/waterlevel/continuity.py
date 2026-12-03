"""Continuity / free-surface update on the C-grid.

Discrete continuity in flux form for barotropic SWE:

        ∂η/∂t = -div( H * U, H * V ) |_T

Provides:
    - ``continuity_rhs``: computes -div(HU, HV) at T points
    - ``update_free_surface``: one Euler step  eta_new = eta - dt * div

Staggering:
    - H, eta on T (ny, nx)
    - U on U faces (ny, nx+1), V on V faces (ny+1, nx)
"""

from __future__ import annotations

import numpy as np

from ..common import avg_x_t_to_u, avg_y_t_to_v, div_uv_to_t

Array = np.ndarray


def continuity_rhs(
    H: Array,
    U: Array,
    V: Array,
    dx: float,
    dy: float,
    *,
    mask_t: Array | None = None,
    interior_only: bool = False,
    open_sides: set[str] | frozenset[str] | None = None,
) -> Array:
    """Compute the continuity tendency -div(H*U, H*V) at T points.

    This is the RHS of deta/dt = -div(flux). The caller performs
    the time stepping (Euler or leapfrog).

    When ``interior_only=True`` (or all four sides are in ``open_sides``),
    matches MATLAB ``ComputeContinuity.m`` / ``ComputeContinuityU.m`` exactly:
    the outer 1-cell T-ring has ``RHSeta == 0`` and interior fluxes are
    multiplied by neighbor T-cell masks. When a subset of sides is in
    ``open_sides``, only those open boundary T-strips have ``RHSeta == 0``
    so closed/freeslip all-water walls still conserve volume.
    """
    if interior_only or (
        open_sides is not None
        and {"west", "east", "south", "north"}.issubset(open_sides)
    ):
        ny, nx = H.shape
        out = np.zeros((ny, nx), dtype=float)
        if ny > 2 and nx > 2:
            mt = (
                np.ones((ny, nx), dtype=float)
                if mask_t is None
                else np.asarray(mask_t, dtype=float)
            )
            flux_e = (
                mt[1:-1, 2:]
                * 0.5
                * (H[1:-1, 2:] + H[1:-1, 1:-1])
                * U[1:-1, 2:-1]
            )
            flux_w = (
                mt[1:-1, :-2]
                * 0.5
                * (H[1:-1, 1:-1] + H[1:-1, :-2])
                * U[1:-1, 1:-2]
            )
            div_x = (flux_e - flux_w) / dx

            flux_n = (
                mt[2:, 1:-1]
                * 0.5
                * (H[2:, 1:-1] + H[1:-1, 1:-1])
                * V[2:-1, 1:-1]
            )
            flux_s = (
                mt[:-2, 1:-1]
                * 0.5
                * (H[1:-1, 1:-1] + H[:-2, 1:-1])
                * V[1:-2, 1:-1]
            )
            div_y = (flux_n - flux_s) / dy

            out[1:-1, 1:-1] = -mt[1:-1, 1:-1] * (div_x + div_y)
        return out

    H_u = avg_x_t_to_u(H)
    H_v = avg_y_t_to_v(H)
    Hu = H_u * U
    Hv = H_v * V
    rhs = -div_uv_to_t(Hu, Hv, dx, dy)
    if mask_t is not None:
        rhs = rhs * np.asarray(mask_t, dtype=float)
    if open_sides:
        if "west" in open_sides:
            rhs[:, 0] = 0.0
        if "east" in open_sides:
            rhs[:, -1] = 0.0
        if "south" in open_sides:
            rhs[0, :] = 0.0
        if "north" in open_sides:
            rhs[-1, :] = 0.0
    return rhs


def update_free_surface(
    eta: Array, H: Array, U: Array, V: Array, dt: float, dx: float, dy: float
) -> Array:
    """Advance eta by one explicit Euler step using flux divergence.

    Kept for backward compatibility. Equivalent to:
        eta_new = eta + dt * continuity_rhs(H, U, V, dx, dy)
    """
    return eta + dt * continuity_rhs(H, U, V, dx, dy)


__all__ = ["continuity_rhs", "update_free_surface"]
