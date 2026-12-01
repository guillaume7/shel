"""Tracer advection-diffusion solver utilities.

MATLAB parity targets:
- ``ComputeFaceFluxT_UP``
- ``ComputeSpaceT_UP_U``
- ``ComputeTracer_FT``

Arrays follow Python C-grid orientation:
- T/H/C: (ny, nx)
- U: (ny, nx+1)
- V: (ny+1, nx)
"""

from __future__ import annotations

from typing import Any, Mapping

import numpy as np

from ..common.stepper import apply_tracer_bc_per_side, resolve_bc_sides_from_config

Array = np.ndarray


def compute_face_flux_t_up(
    h_m: Array,
    tr_up: Array,
    tr_um: Array,
    tr_dif: Array,
    dx: float,
    diffusivity: float,
) -> Array:
    """Compute face fluxes for upwind tracer advection-diffusion.

    MATLAB counterpart: ``ComputeFaceFluxT_UP``.
    """
    return h_m * (tr_up - tr_um + diffusivity / dx * tr_dif) / dx


def compute_space_t_up_u(
    h: Array,
    u: Array,
    mask_u: Array,
    tracer: Array,
    diffusivity: float,
    dx: float,
    nullgrad: bool = False,
) -> Array:
    """Compute tracer RHS contribution along U faces.

    MATLAB counterpart: ``ComputeSpaceT_UP_U``.
    """
    ny, nx = h.shape
    h_m = np.zeros((ny, nx + 1), dtype=h.dtype)
    tr_um = np.zeros((ny, nx + 1), dtype=tracer.dtype)
    tr_up = np.zeros((ny, nx + 1), dtype=tracer.dtype)
    tr_dif = np.zeros((ny, nx + 1), dtype=tracer.dtype)

    tr_um[:, 0:nx] = 0.5 * (np.abs(u[:, 0:nx]) - u[:, 0:nx]) * tracer
    tr_up[:, 1 : nx + 1] = 0.5 * (np.abs(u[:, 1 : nx + 1]) + u[:, 1 : nx + 1]) * tracer
    tr_dif[:, 1:nx] = tracer[:, 0 : nx - 1] - tracer[:, 1:nx]
    h_m[:, 1:nx] = 0.5 * (h[:, 0 : nx - 1] + h[:, 1:nx])

    if nullgrad:
        tr_um[:, nx] = 0.5 * (np.abs(u[:, nx]) - u[:, nx]) * tracer[:, nx - 1]
        tr_up[:, 0] = 0.5 * (np.abs(u[:, 0]) + u[:, 0]) * tracer[:, 0]
        tr_dif[:, 0] = 0.0
        tr_dif[:, nx] = 0.0
    else:
        tr_um[:, nx] = 0.0
        tr_up[:, 0] = 0.0
        tr_dif[:, 0] = -tracer[:, 0]
        tr_dif[:, nx] = tracer[:, nx - 1]

    h_m[:, 0] = h[:, 0]
    h_m[:, nx] = h[:, nx - 1]

    flux_u = compute_face_flux_t_up(h_m, tr_up, tr_um, tr_dif, dx, diffusivity)
    return mask_u[:, 0:nx] * flux_u[:, 0:nx] - mask_u[:, 1 : nx + 1] * flux_u[:, 1 : nx + 1]


def tracer_tendency(
    tracer: Array,
    h: Array,
    u: Array,
    v: Array,
    mask_t: Array,
    mask_u: Array,
    mask_v: Array,
    diffusivity: float,
    dx: float,
    dy: float,
) -> Array:
    """Compute full tracer RHS on T grid.

    MATLAB counterpart: ``ComputeSpaceT_UP_U`` combined U+V directions.
    """
    rhs_u = compute_space_t_up_u(h, u, mask_u, tracer, diffusivity, dx)
    rhs_v = compute_space_t_up_u(
        h.T,
        v.T,
        mask_v.T,
        tracer.T,
        diffusivity,
        dy,
    ).T
    return mask_t * (rhs_u + rhs_v)


def compute_tracer_ft(
    tracer: Array,
    h: Array,
    h_new: Array,
    u: Array,
    v: Array,
    mask_t: Array,
    mask_u: Array,
    mask_v: Array,
    diffusivity: float,
    dx: float,
    dy: float,
    dt: float,
) -> tuple[Array, float]:
    """Forward-in-time tracer update with adaptive tracer dt.

    MATLAB counterpart: ``ComputeTracer_FT``.
    Returns (tracer_new, dttr).
    """
    rhs_t = tracer_tendency(
        tracer,
        h,
        u,
        v,
        mask_t,
        mask_u,
        mask_v,
        diffusivity,
        dx,
        dy,
    )

    min_rhs = float(np.min(rhs_t))
    if min_rhs < 0.0:
        idx = np.unravel_index(np.argmin(rhs_t), rhs_t.shape)
        numerator = abs(-h[idx] * tracer[idx] / min_rhs)
        ratio = numerator / dt if dt > 0 else 1.0
        dttr_factor = int(np.floor(ratio))
        dttr_factor = min(max(dttr_factor, 1), 1000)
    else:
        dttr_factor = 1000
    dttr = dttr_factor * dt

    safe_h_new = np.where(np.abs(h_new) < 1e-12, 1e-12, h_new)
    tracer_new = mask_t * (h * tracer + dttr * rhs_t) / safe_h_new
    return tracer_new, float(dttr)


def tracer_step_minimal(
    c: Array,
    u: Array,
    v: Array,
    *,
    dt: float,
    dx: float,
    dy: float,
    config: Mapping[str, Any] | None = None,
) -> Array:
    """Apply tracer BCs only (compatibility helper)."""
    c_new = np.array(c, copy=True)
    bc_sides = resolve_bc_sides_from_config(config)
    apply_tracer_bc_per_side(
        c_new, bc_sides=bc_sides, C_old=c, U=u, V=v, dt=dt, dx=dx, dy=dy
    )
    return c_new


__all__ = [
    "compute_face_flux_t_up",
    "compute_space_t_up_u",
    "tracer_tendency",
    "compute_tracer_ft",
    "tracer_step_minimal",
]
