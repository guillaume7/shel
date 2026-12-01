"""
Leapfrog + Asselin filter integrator (conservative form).

Matches MATLAB ``ComputeLeapfrog``:
    1. Compute RHS at time level n from (eta_n, U_n, V_n)
    2. Advance from n-1 using 2*dt (centered leapfrog)
    3. Apply Asselin filter to middle level n

Depends on:
- explicit_step: conservative flux-form step (accepts eta_old, U_old, etc.)
- asselin_filter: Robert–Asselin filter
"""

from __future__ import annotations

from typing import Any, Mapping

import numpy as np

from ..common.ministep import explicit_step
from ..common.stepper import (
    _OPEN_BC_NAMES,
    apply_eta_bc_per_side,
    apply_momentum_bc_per_side,
    apply_sponge_layer,
    resolve_bc_sides_from_config,
    resolve_bc_type_from_config,
)
from .asselin import asselin_filter

Array = np.ndarray


def leapfrog_stepper(
    eta_nm1: Array,
    eta_n: Array,
    H: Array,
    U_nm1: Array,
    U_n: Array,
    V_nm1: Array,
    V_n: Array,
    *,
    dt: float,
    dx: float,
    dy: float,
    g: float = 9.81,
    r: float = 0.0,
    nu_visc: float = 0.0,
    enable_advection: bool = True,
    f: Array | None = None,
    enable_coriolis: bool = False,
    bc_type: str = "closed",
    asselin_nu: float = 0.1,
    d: Array | None = None,
    mask_u: Array | None = None,
    mask_v: Array | None = None,
    H_old: Array | None = None,
    friction_mode: str = "linear",
    lb: float = 0.01,
    karman: float = 0.4,
    wind_stress_scheme: str = "none",
    uwind: float = 0.0,
    vwind: float = 0.0,
    rho0: float = 1000.0,
    rho_air: float = 1.225,
):
    """Advance one leapfrog step: centered in time (2*dt) with Asselin filter.

    Parameters
    ----------
    eta_nm1, U_nm1, V_nm1 : arrays at time level n-1
    eta_n, U_n, V_n       : arrays at time level n (used for RHS evaluation)
    H                     : water-column height at level n
    dt                    : physical time step (the step internally uses 2*dt)
    d                     : bathymetry depth (constant); inferred from H-eta if None
    H_old                 : water-column height at level n-1; inferred from eta_nm1+d if None

    Returns
    -------
    (eta_np1, U_np1, V_np1, eta_n_f, U_n_f, V_n_f)
    """
    if d is None:
        d = H - eta_n
    if H_old is None:
        H_old = eta_nm1 + d

    # Conservative step: RHS evaluated at n, advance from n-1 with 2*dt
    eta_np1, U_np1, V_np1, H_np1 = explicit_step(
        eta_n,  # current level (for RHS evaluation)
        H,  # current H
        U_n,
        V_n,
        dt=2.0 * dt,  # leapfrog: advance over 2*dt
        dx=dx,
        dy=dy,
        g=g,
        r=r,
        nu=nu_visc,
        enable_advection=enable_advection,
        f=f,
        enable_coriolis=enable_coriolis,
        bc_type=bc_type,
        d=d,
        mask_u=mask_u,
        mask_v=mask_v,
        eta_old=eta_nm1,
        H_old=H_old,
        U_old=U_nm1,
        V_old=V_nm1,
        friction_mode=friction_mode,
        lb=lb,
        karman=karman,
        wind_stress_scheme=wind_stress_scheme,
        uwind=uwind,
        vwind=vwind,
        rho0=rho0,
        rho_air=rho_air,
    )
    # Apply Robert–Asselin filter to middle state (n)
    eta_n_f = asselin_filter(eta_nm1, eta_n, eta_np1, asselin_nu)
    U_n_f = asselin_filter(U_nm1, U_n, U_np1, asselin_nu)
    V_n_f = asselin_filter(V_nm1, V_n, V_np1, asselin_nu)
    return eta_np1, U_np1, V_np1, eta_n_f, U_n_f, V_n_f


__all__ = ["leapfrog_stepper", "leapfrog_step_with_config"]


def leapfrog_step_with_config(
    eta_nm1: Array,
    eta_n: Array,
    H: Array,
    U_nm1: Array,
    U_n: Array,
    V_nm1: Array,
    V_n: Array,
    *,
    dt: float,
    dx: float,
    dy: float,
    g: float = 9.81,
    r: float = 0.0,
    nu_visc: float = 0.0,
    enable_advection: bool = True,
    f: Array | None = None,
    enable_coriolis: bool = False,
    config: Mapping[str, Any] | None = None,
    asselin_nu: float = 0.1,
    d: Array | None = None,
    mask_u: Array | None = None,
    mask_v: Array | None = None,
    H_old: Array | None = None,
):
    """Leapfrog stepper with config-aware BC and sponge (DRY with stepper.py)."""
    bc_sides_cfg = resolve_bc_sides_from_config(config)
    if any(v in _OPEN_BC_NAMES for v in bc_sides_cfg.values()):
        bc_type = "radiative"
    else:
        bc_type = resolve_bc_type_from_config(config)
    if d is None:
        d = H - eta_n
    if H_old is None:
        H_old = eta_nm1 + d

    model_cfg = config.get("model", {}) if isinstance(config, dict) else {}
    friction_mode = str(model_cfg.get("bottom_stress_scheme", "linear"))
    lb = float(model_cfg.get("bottom_roughness_length", model_cfg.get("lb", 0.01)))
    karman = float(model_cfg.get("karman_constant", model_cfg.get("karman", 0.4)))
    wind_stress_scheme = str(model_cfg.get("wind_stress_scheme", "none"))
    uwind = float(model_cfg.get("uwind", config.get("uwind", 0.0) if isinstance(config, dict) else 0.0))
    vwind = float(model_cfg.get("vwind", config.get("vwind", 0.0) if isinstance(config, dict) else 0.0))
    rho0 = float(model_cfg.get("rho0", config.get("rho0", 1000.0) if isinstance(config, dict) else 1000.0))
    rho_air = float(model_cfg.get("rho_air", config.get("rho_air", 1.225) if isinstance(config, dict) else 1.225))
    ob_numerics = str(
        model_cfg.get(
            "open_boundary_numerics",
            config.get("open_boundary_numerics", "legacy") if isinstance(config, dict) else "legacy",
        )
    )
    ob_radiative_tangential = bool(
        model_cfg.get(
            "open_boundary_radiative_tangential",
            config.get("open_boundary_radiative_tangential", False)
            if isinstance(config, dict)
            else False,
        )
    )

    # Conservative step with 2*dt
    eta_np1, U_np1, V_np1, H_np1 = explicit_step(
        eta_n,
        H,
        U_n,
        V_n,
        dt=2.0 * dt,
        dx=dx,
        dy=dy,
        g=g,
        r=r,
        nu=nu_visc,
        enable_advection=enable_advection,
        f=f,
        enable_coriolis=enable_coriolis,
        bc_type=bc_type,
        d=d,
        mask_u=mask_u,
        mask_v=mask_v,
        continuity_open_sides=(
            frozenset(s for s, b in bc_sides_cfg.items() if b in _OPEN_BC_NAMES)
            if ob_numerics.lower() == "matlab"
            else None
        ),
        eta_old=eta_nm1,
        H_old=H_old,
        U_old=U_nm1,
        V_old=V_nm1,
        friction_mode=friction_mode,
        lb=lb,
        karman=karman,
        wind_stress_scheme=wind_stress_scheme,
        uwind=uwind,
        vwind=vwind,
        rho0=rho0,
        rho_air=rho_air,
    )

    # Apply per-side BCs in MATLAB ComputeOB_U order:
    # 1. Water-level BC -> 2. Refresh H_np1 = eta_np1 + d (unmasked) -> 3. Momentum BC
    eta_ext_map = None
    eta_relax = 1.0
    mom_relax = 1.0
    if isinstance(config, dict):
        eta_ext_map = config.get("boundary_eta_ext")
        try:
            eta_relax = float(config.get("boundary_eta_relax", 1.0))
        except Exception:
            eta_relax = 1.0
        try:
            mom_relax = float(config.get("boundary_momentum_relax", 1.0))
        except Exception:
            mom_relax = 1.0
    bc_sides = resolve_bc_sides_from_config(config)
    apply_eta_bc_per_side(
        eta_np1,
        bc_sides=bc_sides,
        eta_old=eta_nm1,
        H=H_old,
        g=g,
        dt=2.0 * dt,
        dx=dx,
        dy=dy,
        eta_ext_map=eta_ext_map if isinstance(eta_ext_map, dict) else None,
        eta_relax=eta_relax,
        ob_numerics=ob_numerics,
        mask_u=mask_u,
        mask_v=mask_v,
    )
    H_np1 = eta_np1 + d
    apply_momentum_bc_per_side(
        U_np1,
        V_np1,
        bc_sides=bc_sides,
        U_old=U_nm1,
        V_old=V_nm1,
        eta_old=eta_nm1,
        eta_new=eta_np1,
        H=H_old,
        H_old=H_old,
        H_new=H_np1,
        g=g,
        dt=2.0 * dt,
        dx=dx,
        dy=dy,
        eta_ext_map=eta_ext_map if isinstance(eta_ext_map, dict) else None,
        mom_relax=mom_relax,
        ob_numerics=ob_numerics,
        ob_radiative_tangential=ob_radiative_tangential,
        mask_u=mask_u,
        mask_v=mask_v,
    )

    # Sponge post-step
    apply_sponge_layer(
        eta_np1,
        U_np1,
        V_np1,
        bc_sides=bc_sides,
        eta_ext_map=eta_ext_map if isinstance(eta_ext_map, dict) else None,
        config=config,
    )

    # Asselin filter middle state
    eta_n_f = asselin_filter(eta_nm1, eta_n, eta_np1, asselin_nu)
    U_n_f = asselin_filter(U_nm1, U_n, U_np1, asselin_nu)
    V_n_f = asselin_filter(V_nm1, V_n, V_np1, asselin_nu)
    return eta_np1, U_np1, V_np1, eta_n_f, U_n_f, V_n_f
