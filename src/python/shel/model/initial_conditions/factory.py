"""Initial condition factory (Phase 1 skeleton).

Provides registry-based creation of category-specific initial condition
strategies. Concrete classes self-register in later phases.
"""

from __future__ import annotations

from typing import Any, Dict, Type

import numpy as np

from ..grid.masks import build_staggered_masks
from .base import BathymetryIC, ElevationIC, TracerIC, VelocityIC

BATHYMETRY_REGISTRY: Dict[str, Type[BathymetryIC]] = {}
ELEVATION_REGISTRY: Dict[str, Type[ElevationIC]] = {}
VELOCITY_REGISTRY: Dict[str, Type[VelocityIC]] = {}
TRACER_REGISTRY: Dict[str, Type[TracerIC]] = {}


def _resolve_geostrophic_level_flag(cfg: Dict[str, Any], vel_cfg: Dict[str, Any]) -> bool:
    vel_params = vel_cfg.get("params", {}) if isinstance(vel_cfg, dict) else {}
    flag_candidates = [
        vel_cfg.get("make_geostrophic_level_from_u"),
        vel_cfg.get("make_level_from_u"),
        vel_params.get("make_geostrophic_level_from_u")
        if isinstance(vel_params, dict)
        else None,
        vel_params.get("make_level_from_u") if isinstance(vel_params, dict) else None,
        cfg.get("make_geostrophic_level_from_u") if isinstance(cfg, dict) else None,
        (
            cfg.get("initial_conditions", {}).get("make_geostrophic_level_from_u")
            if isinstance(cfg, dict) and isinstance(cfg.get("initial_conditions"), dict)
            else None
        ),
    ]
    for candidate in flag_candidates:
        if candidate is not None:
            return bool(candidate)
    return False


def _make_geostrophic_level_from_u(
    eta: np.ndarray,
    u: np.ndarray,
    mask_t: np.ndarray,
    mask_u: np.ndarray,
    dy: float,
    coriolis: np.ndarray,
    gravity: float,
) -> np.ndarray:
    """MATLAB-like level reconstruction from U for Taylor-style initialization.

    Mirrors ``makeGeostLevelFromU`` logic from MATLAB reference files.
    """
    eta_new = np.array(eta, copy=True)
    ny, nx = eta_new.shape

    if ny == 0 or nx == 0:
        return eta_new

    safe_gravity = gravity if abs(gravity) > 1e-14 else 9.81

    for j in range(1, ny):
        for i in range(nx):
            m0 = float(mask_u[j, i])
            m1 = float(mask_u[j, i + 1])
            m2 = float(mask_u[j - 1, i])
            m3 = float(mask_u[j - 1, i + 1])

            denom = m0 + m1 + m2 + m3
            if denom <= 0.0:
                eta_new[j, i] = 0.0
                continue

            u_avg = (
                m0 * u[j, i]
                + m1 * u[j, i + 1]
                + m2 * u[j - 1, i]
                + m3 * u[j - 1, i + 1]
            ) / denom

            eta_new[j, i] = (
                eta_new[j - 1, i] * float(mask_t[j - 1, i])
                - dy * float(coriolis[j, i]) / safe_gravity * u_avg
            )
            eta_new[j, i] = eta_new[j, i] * float(mask_t[j, i])

    return eta_new


def create_bathymetry(name: str, **kwargs) -> BathymetryIC:
    try:
        return BATHYMETRY_REGISTRY[name.lower()](**kwargs)
    except KeyError as exc:
        raise ValueError(f"Unknown bathymetry IC '{name}'") from exc


def create_elevation(name: str, **kwargs) -> ElevationIC:
    try:
        return ELEVATION_REGISTRY[name.lower()](**kwargs)
    except KeyError as exc:
        raise ValueError(f"Unknown elevation IC '{name}'") from exc


def create_velocity(name: str, **kwargs) -> VelocityIC:
    try:
        return VELOCITY_REGISTRY[name.lower()](**kwargs)
    except KeyError as exc:
        raise ValueError(f"Unknown velocity IC '{name}'") from exc


def create_tracer(name: str, **kwargs) -> TracerIC:
    try:
        return TRACER_REGISTRY[name.lower()](**kwargs)
    except KeyError as exc:
        raise ValueError(f"Unknown tracer IC '{name}'") from exc


__all__ = [
    "create_bathymetry",
    "create_elevation",
    "create_velocity",
    "create_tracer",
    "BATHYMETRY_REGISTRY",
    "ELEVATION_REGISTRY",
    "VELOCITY_REGISTRY",
    "TRACER_REGISTRY",
    "build_initial_state",
]


def build_initial_state(cfg: Dict[str, Any], grid):
    """Composite initial state builder.

    Parameters
    ----------
    cfg : dict
        Configuration dictionary with optional sections:
          bathymetry: {name: str, params: {...}}
          elevation: {name: str, params: {...}}
          velocity: {name: str, params: {...}}  (may depend on elevation, coriolis)
          tracers: [ {name: str, key: str (optional), params: {...}}, ... ]
          coriolis: {type: 'constant', value: float} (future: beta-plane / map)
    grid : Grid
        Grid instance.

    Returns
    -------
    dict
        Keys: H (total depth), h (bathymetry), eta (free surface), u, v, coriolis,
        plus tracer_<i> or tracer:<key> entries for tracers.
    """
    state: Dict[str, Any] = {}

    # Bathymetry (static depth below datum)
    bathy_cfg = cfg.get("bathymetry", {"name": "bump", "params": {}})
    b_name = bathy_cfg.get("name", "bump")
    b_params = bathy_cfg.get("params", {})
    h = create_bathymetry(b_name, **b_params).build(grid)
    state["h"] = h

    # Elevation (free-surface displacement)
    elev_cfg = cfg.get("elevation", {"name": "flat", "params": {}})
    e_name = elev_cfg.get("name", "flat")
    e_params = elev_cfg.get("params", {})
    eta = create_elevation(e_name, **e_params).build(grid)
    state["eta"] = eta

    # Total depth H = h + eta (assuming h already positive depth; if h represents bathymetric depth)
    H = h + eta
    state["H"] = H

    # Coriolis parameter (allow constant for now)
    coriolis_cfg = cfg.get("coriolis", {"type": "constant", "value": 1e-4})
    if coriolis_cfg.get("type", "constant") == "constant":
        f_val = float(coriolis_cfg.get("value", 1e-4))
        coriolis = np.full_like(eta, f_val, dtype=float)
    else:
        raise ValueError("Unsupported coriolis type")
    state["coriolis"] = coriolis

    # Velocity (may need eta & coriolis)
    vel_cfg = cfg.get("velocity", None)
    if vel_cfg is not None:
        v_name = vel_cfg.get("name", "solid_body")
        v_params = vel_cfg.get("params", {})
        v_params_ic = {
            key: value
            for key, value in v_params.items()
            if key not in {"make_geostrophic_level_from_u", "make_level_from_u"}
        }
        # Build with dependent fields if requested
        if v_name.lower() == "geostrophic":
            u, v = create_velocity(v_name, **v_params_ic).build(
                grid, eta=eta, coriolis=coriolis
            )
        else:
            u, v = create_velocity(v_name, **v_params_ic).build(grid)
    else:
        # default zero velocity
        ny, nx = eta.shape
        u = np.zeros((ny, nx + 1))
        v = np.zeros((ny + 1, nx))
    state["u"], state["v"] = u, v

    # Optional MATLAB-like geostrophic level reconstruction from U field
    if _resolve_geostrophic_level_flag(cfg, vel_cfg or {}):
        mask_t = (h > 0.0).astype(int)
        mask_u, _ = build_staggered_masks(mask_t)
        gravity = float(cfg.get("model", {}).get("gravity", 9.81))
        eta = _make_geostrophic_level_from_u(
            eta=eta,
            u=u,
            mask_t=mask_t,
            mask_u=mask_u,
            dy=float(grid.dy),
            coriolis=coriolis,
            gravity=gravity,
        )
        state["eta"] = eta
        state["H"] = h + eta
        H = state["H"]

    # Tracers list
    tracer_list = cfg.get("tracers", [])
    for idx, t_spec in enumerate(tracer_list):
        t_name = t_spec.get("name")
        if t_name is None:
            raise ValueError("Tracer spec missing 'name'")
        t_params = t_spec.get("params", {})
        field = create_tracer(t_name, **t_params).build(grid)
        key = t_spec.get("key") or f"tracer_{idx}"
        state[key] = field

    # Basic validation
    ny, nx = eta.shape
    assert h.shape == (ny, nx)
    assert H.shape == (ny, nx)
    assert u.shape == (ny, nx + 1)
    assert v.shape == (ny + 1, nx)
    # Conservation check placeholder: mass = sum(H) * dx*dy (caller can compute)
    return state
