"""
Config-aware convenience stepper for the explicit ministep.

Resolves boundary-condition type from a configuration mapping and forwards
to `explicit_step`.
"""

from __future__ import annotations

from typing import Any, Dict, Mapping

import numpy as np
from shel.model.boundary_conditions import get_bc
from shel.model.boundary_conditions.registry import get_tracer_bc

from .ministep import explicit_step

Array = np.ndarray


def resolve_bc_type_from_config(config: Mapping[str, Any] | None) -> str:
    """Resolve a uniform bc_type from a config mapping.

    Supported returns: "closed", "freeslip". If boundaries differ or
    unsupported types are found, default to "closed" conservatively.
    """
    if not config:
        return "closed"
    bc_cfg = config.get("boundary_conditions") if isinstance(config, dict) else None
    if not isinstance(bc_cfg, dict):
        return "closed"
    sides = [bc_cfg.get(k) for k in ("west", "east", "south", "north")]
    sides_norm = [str(s).lower() for s in sides if s is not None]
    if not sides_norm:
        return "closed"
    uniq = set(sides_norm)
    if len(uniq) == 1 and list(uniq)[0] in ("closed", "freeslip"):
        return list(uniq)[0]
    # Mixed or unsupported -> fallback to closed for safety
    return "closed"


_OPEN_BC_NAMES = frozenset(
    {
        "radiative",
        "flather",
        "neumann",
        "gwe_flather",
        "radiative_flather",
        "gwe_neumann",
        "radiative_neumann",
    }
)
_VALID_BC_NAMES = frozenset({"closed", "freeslip"}) | _OPEN_BC_NAMES


def _normalize_bc_name(val: Any) -> str:
    s = str(val).strip().lower()
    if s == "radiation":
        return "radiative"
    return s if s in _VALID_BC_NAMES else "closed"


def resolve_bc_sides_from_config(config: Mapping[str, Any] | None) -> Dict[str, str]:
    """Return a per-side BC mapping: {west,east,south,north} -> type.

    Supported types: "closed", "freeslip", "radiative" (alias "radiation"),
    "flather", "neumann", "gwe_flather" (alias "radiative_flather"),
    "gwe_neumann" (alias "radiative_neumann"). Also supports nested
    ``{"waterlevel": {...}, "momentum": {...}}`` configs from the Web UI.
    Unknown entries default to "closed". Missing config returns all-closed.
    """
    sides = {"west": "closed", "east": "closed", "south": "closed", "north": "closed"}
    if not config or not isinstance(config, dict):
        return sides
    bc_cfg = config.get("boundary_conditions")
    if not isinstance(bc_cfg, dict):
        return sides
    wl_cfg = bc_cfg.get("waterlevel") if isinstance(bc_cfg.get("waterlevel"), dict) else None
    mom_cfg = bc_cfg.get("momentum") if isinstance(bc_cfg.get("momentum"), dict) else None
    for k in sides:
        if k in bc_cfg:
            sides[k] = _normalize_bc_name(bc_cfg.get(k, "closed"))
        elif wl_cfg is not None or mom_cfg is not None:
            wl_val = _normalize_bc_name(wl_cfg.get(k, "closed")) if wl_cfg else "closed"
            mom_val = _normalize_bc_name(mom_cfg.get(k, "closed")) if mom_cfg else "closed"
            if wl_val == "radiative" and mom_val == "flather":
                sides[k] = "gwe_flather"
            elif wl_val == "radiative" and mom_val == "neumann":
                sides[k] = "gwe_neumann"
            elif mom_val != "closed":
                sides[k] = mom_val
            else:
                sides[k] = wl_val
    return sides


def _get_eta_bc_params(config: Mapping[str, Any] | None):
    eta_ext_map = None
    eta_bc_stage = "post"
    eta_relax = 1.0
    if isinstance(config, dict):
        eta_ext_map = config.get("boundary_eta_ext")
        eta_bc_stage = str(config.get("eta_bc_stage", "post")).lower()
        try:
            eta_relax = float(config.get("boundary_eta_relax", 1.0))
        except Exception:
            eta_relax = 1.0
    return eta_ext_map, eta_bc_stage, eta_relax


def apply_eta_bc_per_side(
    eta_field: Array,
    *,
    bc_sides: Mapping[str, str],
    eta_old: Array,
    H: Array,
    g: float,
    dt: float,
    dx: float,
    dy: float,
    eta_ext_map: Mapping[str, Array] | None,
    eta_relax: float,
    ob_numerics: str = "legacy",
    mask_u: Array | None = None,
    mask_v: Array | None = None,
) -> None:
    for side in ("south", "north", "west", "east"):
        bct = bc_sides.get(side, "closed")
        _, e_cls = get_bc(bct)
        if e_cls is not None:
            eta_mask = None
            if side == "west" and mask_u is not None:
                eta_mask = np.asarray(mask_u[:, 0], dtype=float)
            elif side == "east" and mask_u is not None:
                eta_mask = np.asarray(mask_u[:, -1], dtype=float)
            elif side == "south" and mask_v is not None:
                eta_mask = np.asarray(mask_v[0, :], dtype=float)
            elif side == "north" and mask_v is not None:
                eta_mask = np.asarray(mask_v[-1, :], dtype=float)
            e_cls().apply_side_eta(
                eta_field,
                side,
                eta_old=eta_old,
                eta_ext=(
                    None if not isinstance(eta_ext_map, dict) else eta_ext_map.get(side)
                ),
                H=H,
                g=g,
                dt=dt,
                dx=dx,
                dy=dy,
                relax=eta_relax,
                ob_numerics=ob_numerics,
                eta_mask=eta_mask,
            )


def apply_momentum_bc_per_side(
    U_field: Array,
    V_field: Array,
    *,
    bc_sides: Mapping[str, str],
    U_old: Array,
    V_old: Array,
    eta_old: Array,
    eta_new: Array,
    H: Array,
    H_old: Array,
    H_new: Array,
    g: float,
    dt: float,
    dx: float,
    dy: float,
    eta_ext_map: Mapping[str, Array] | None,
    mom_relax: float,
    ob_numerics: str = "legacy",
    ob_radiative_tangential: bool = False,
    mask_u: Array | None = None,
    mask_v: Array | None = None,
) -> None:
    for side in ("south", "north", "west", "east"):
        bct = bc_sides.get(side, "closed")
        m_cls, _ = get_bc(bct)
        if m_cls is not None:
            m_cls().apply_side(
                U_field,
                V_field,
                side,
                U_old=U_old,
                V_old=V_old,
                H=H,
                H_old=H_old,
                H_new=H_new,
                g=g,
                dt=dt,
                dx=dx,
                dy=dy,
                eta_old=eta_old,
                eta_new=eta_new,
                eta_ext=(
                    None if not isinstance(eta_ext_map, dict) else eta_ext_map.get(side)
                ),
                relax=mom_relax,
                ob_numerics=ob_numerics,
                ob_radiative_tangential=ob_radiative_tangential,
                mask_u=mask_u,
                mask_v=mask_v,
            )


def apply_sponge_layer(
    eta_field: Array,
    U_field: Array,
    V_field: Array,
    *,
    bc_sides: Mapping[str, str],
    eta_ext_map: Mapping[str, Array] | None,
    config: Mapping[str, Any] | None,
) -> None:
    if not isinstance(config, dict):
        return
    sponge = config.get("sponge") or {}
    if not isinstance(sponge, dict) or not sponge.get("enabled", False):
        return
    width = int(sponge.get("width", 0))
    alpha = float(sponge.get("alpha", 0.0))
    taper = str(sponge.get("taper", "cosine")).lower()
    apply_to = str(sponge.get("apply_to", "both")).lower()
    if width <= 0 or alpha <= 0.0:
        return

    def w(k: int) -> float:
        s = min(1.0, max(0.0, k / float(width)))
        if taper == "linear":
            return alpha * (1.0 - s)
        return alpha * 0.5 * (1.0 + np.cos(np.pi * s))

    if isinstance(eta_ext_map, dict) and (apply_to in ("eta", "both")):
        if "west" in bc_sides and eta_ext_map.get("west") is not None:
            ext = eta_ext_map["west"]
            for k in range(0, min(width, eta_field.shape[1])):
                eta_field[:, k] = (1 - w(k)) * eta_field[:, k] + w(k) * ext[:, 0]
        if "east" in bc_sides and eta_ext_map.get("east") is not None:
            ext = eta_ext_map["east"]
            for k in range(0, min(width, eta_field.shape[1])):
                eta_field[:, -1 - k] = (1 - w(k)) * eta_field[:, -1 - k] + w(k) * ext[
                    :, -1
                ]
        if "south" in bc_sides and eta_ext_map.get("south") is not None:
            ext = eta_ext_map["south"]
            for k in range(0, min(width, eta_field.shape[0])):
                eta_field[k, :] = (1 - w(k)) * eta_field[k, :] + w(k) * ext[0, :]
        if "north" in bc_sides and eta_ext_map.get("north") is not None:
            ext = eta_ext_map["north"]
            for k in range(0, min(width, eta_field.shape[0])):
                eta_field[-1 - k, :] = (1 - w(k)) * eta_field[-1 - k, :] + w(k) * ext[
                    -1, :
                ]

    if apply_to in ("momentum", "both"):
        if bc_sides.get("west") in _OPEN_BC_NAMES:
            for k in range(1, min(width, U_field.shape[1])):
                U_field[:, k] = (1 - w(k)) * U_field[:, k] + w(k) * U_field[:, 0]
        if bc_sides.get("east") in _OPEN_BC_NAMES:
            for k in range(1, min(width, U_field.shape[1])):
                U_field[:, -1 - k] = (1 - w(k)) * U_field[:, -1 - k] + w(k) * U_field[
                    :, -1
                ]
        if bc_sides.get("south") in _OPEN_BC_NAMES:
            for k in range(1, min(width, V_field.shape[0])):
                V_field[k, :] = (1 - w(k)) * V_field[k, :] + w(k) * V_field[0, :]
        if bc_sides.get("north") in _OPEN_BC_NAMES:
            for k in range(1, min(width, V_field.shape[0])):
                V_field[-1 - k, :] = (1 - w(k)) * V_field[-1 - k, :] + w(k) * V_field[
                    -1, :
                ]


def apply_tracer_bc_per_side(
    C_field: Array,
    *,
    bc_sides: Mapping[str, str],
    C_old: Array | None = None,
    U: Array | None = None,
    V: Array | None = None,
    dt: float | None = None,
    dx: float | None = None,
    dy: float | None = None,
) -> None:
    for side, bct in bc_sides.items():
        t_cls = get_tracer_bc(bct)
        if t_cls is not None:
            t_cls().apply_side_tracer(
                C_field,
                side,
                C_old=C_old,
                U=U,
                V=V,
                dt=dt,
                dx=dx,
                dy=dy,
            )


def explicit_step_with_config(
    eta: Array,
    H: Array,
    U: Array,
    V: Array,
    *,
    dt: float,
    dx: float,
    dy: float,
    g: float = 9.81,
    r: float = 0.0,
    nu: float = 0.0,
    enable_advection: bool = True,
    f: Array | None = None,
    enable_coriolis: bool = False,
    config: Mapping[str, Any] | None = None,
    d: Array | None = None,
    mask_t: Array | None = None,
    mask_u: Array | None = None,
    mask_v: Array | None = None,
    eta_old: Array | None = None,
    H_old: Array | None = None,
    U_old: Array | None = None,
    V_old: Array | None = None,
):
    bc_sides_cfg = resolve_bc_sides_from_config(config)
    if any(v in _OPEN_BC_NAMES for v in bc_sides_cfg.values()):
        bc_type = "radiative"
    else:
        bc_type = resolve_bc_type_from_config(config)
    eta_ext_map, eta_bc_stage, eta_relax = _get_eta_bc_params(config)
    mom_relax = 1.0
    if isinstance(config, dict):
        try:
            mom_relax = float(config.get("boundary_momentum_relax", 1.0))
        except Exception:
            mom_relax = 1.0

    model_cfg = config.get("model", {}) if isinstance(config, dict) else {}
    friction_mode = str(model_cfg.get("bottom_stress_scheme", "linear"))
    lb = float(model_cfg.get("bottom_roughness_length", model_cfg.get("lb", 0.01)))
    karman = float(model_cfg.get("karman_constant", model_cfg.get("karman", 0.4)))
    wind_stress_scheme = str(model_cfg.get("wind_stress_scheme", "none"))
    uwind = float(model_cfg.get("uwind", config.get("uwind", 0.0) if isinstance(config, dict) else 0.0))
    vwind = float(model_cfg.get("vwind", config.get("vwind", 0.0) if isinstance(config, dict) else 0.0))
    rho0 = float(model_cfg.get("rho0", config.get("rho0", 1000.0) if isinstance(config, dict) else 1000.0))
    rho_air = float(model_cfg.get("rho_air", config.get("rho_air", 1.225) if isinstance(config, dict) else 1.225))
    ob_numerics = str(model_cfg.get("open_boundary_numerics", config.get("open_boundary_numerics", "legacy") if isinstance(config, dict) else "legacy"))
    ob_radiative_tangential = bool(
        model_cfg.get(
            "open_boundary_radiative_tangential",
            config.get("open_boundary_radiative_tangential", False)
            if isinstance(config, dict)
            else False,
        )
    )
    d_ref = (H - eta) if d is None else d
    eta_ref_old = eta if eta_old is None else eta_old
    H_ref_old = H if H_old is None else H_old
    U_ref_old = U if U_old is None else U_old
    V_ref_old = V if V_old is None else V_old

    # Optionally apply eta BCs before the continuity update by modifying the working eta
    eta_input = eta
    if eta_bc_stage == "pre":
        eta_work = np.array(eta, copy=True)
        bc_sides_pre = resolve_bc_sides_from_config(config)
        apply_eta_bc_per_side(
            eta_work,
            bc_sides=bc_sides_pre,
            eta_old=eta_ref_old,
            H=H_ref_old,
            g=g,
            dt=dt,
            dx=dx,
            dy=dy,
            eta_ext_map=eta_ext_map if isinstance(eta_ext_map, dict) else None,
            eta_relax=eta_relax,
            ob_numerics=ob_numerics,
            mask_u=mask_u,
            mask_v=mask_v,
        )
        eta_input = eta_work
    eta_next, U_next, V_next, H_next = explicit_step(
        eta_input,
        H,
        U,
        V,
        dt=dt,
        dx=dx,
        dy=dy,
        g=g,
        r=r,
        nu=nu,
        enable_advection=enable_advection,
        f=f,
        enable_coriolis=enable_coriolis,
        bc_type=bc_type,
        d=d_ref,
        mask_t=mask_t,
        mask_u=mask_u,
        mask_v=mask_v,
        continuity_open_sides=(
            frozenset(s for s, b in bc_sides_cfg.items() if b in _OPEN_BC_NAMES)
            if ob_numerics.lower() == "matlab"
            else None
        ),
        eta_old=eta_old,
        H_old=H_old,
        U_old=U_old,
        V_old=V_old,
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
    # 1. Water-level BC -> 2. Refresh H_next = eta_next + d (unmasked) -> 3. Momentum BC
    bc_sides = resolve_bc_sides_from_config(config)
    apply_eta_bc_per_side(
        eta_next,
        bc_sides=bc_sides,
        eta_old=eta_ref_old,
        H=H_ref_old,
        g=g,
        dt=dt,
        dx=dx,
        dy=dy,
        eta_ext_map=eta_ext_map if isinstance(eta_ext_map, dict) else None,
        eta_relax=eta_relax,
        ob_numerics=ob_numerics,
        mask_u=mask_u,
        mask_v=mask_v,
    )
    H_next = eta_next + d_ref
    apply_momentum_bc_per_side(
        U_next,
        V_next,
        bc_sides=bc_sides,
        U_old=U_ref_old,
        V_old=V_ref_old,
        eta_old=eta_ref_old,
        eta_new=eta_next,
        H=H_ref_old,
        H_old=H_ref_old,
        H_new=H_next,
        g=g,
        dt=dt,
        dx=dx,
        dy=dy,
        eta_ext_map=eta_ext_map if isinstance(eta_ext_map, dict) else None,
        mom_relax=mom_relax,
        ob_numerics=ob_numerics,
        ob_radiative_tangential=ob_radiative_tangential,
        mask_u=mask_u,
        mask_v=mask_v,
    )

    # Optional sponge layer for smoother transition (post-step)
    apply_sponge_layer(
        eta_next,
        U_next,
        V_next,
        bc_sides=bc_sides,
        eta_ext_map=eta_ext_map if isinstance(eta_ext_map, dict) else None,
        config=config,
    )
    H_next = eta_next + d_ref
    return eta_next, U_next, V_next, H_next


__all__ = [
    "resolve_bc_type_from_config",
    "resolve_bc_sides_from_config",
    "explicit_step_with_config",
    "apply_eta_bc_per_side",
    "apply_momentum_bc_per_side",
    "apply_sponge_layer",
    "apply_tracer_bc_per_side",
]
