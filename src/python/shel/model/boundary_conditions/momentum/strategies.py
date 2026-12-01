from __future__ import annotations

import numpy as np

from ..base import Array, MomentumBC
from ..common.utils import mean_c_along_side, mean_H_along_side


def _apply_tangential_radiation_matlab(
    U: Array,
    V: Array,
    U_old: Array,
    V_old: Array,
    H_old: Array,
    H_new: Array,
    *,
    side: str,
    g: float,
    dt: float,
    dx: float,
    dy: float,
    mask_u: Array | None = None,
    mask_v: Array | None = None,
) -> None:
    if side == "west":
        if V.shape[1] < 2 or V.shape[0] < 3:
            return
        depth_old = H_old[1:, 0] + H_old[:-1, 0]
        depth_new = H_new[1:, 0] + H_new[:-1, 0]
        c = np.sqrt(g * 0.5 * np.maximum(depth_old, 0.0))
        num = V_old[1:-1, 0] * depth_old - (dt / dx) * c * (
            V_old[1:-1, 0] - V_old[1:-1, 1]
        )
        den = np.where(np.abs(depth_new) < 1e-12, 1e-12, depth_new)
        mask = (
            (depth_new > 0.0).astype(float)
            if mask_v is None
            else np.asarray(mask_v[1:-1, 0], dtype=float)
        )
        V[1:-1, 0] = mask * num / den
    elif side == "east":
        if V.shape[1] < 2 or V.shape[0] < 3:
            return
        depth_old = H_old[1:, -1] + H_old[:-1, -1]
        depth_new = H_new[1:, -1] + H_new[:-1, -1]
        c = np.sqrt(g * 0.5 * np.maximum(depth_old, 0.0))
        num = V_old[1:-1, -1] * depth_old - (dt / dx) * c * (
            V_old[1:-1, -1] - V_old[1:-1, -2]
        )
        den = np.where(np.abs(depth_new) < 1e-12, 1e-12, depth_new)
        mask = (
            (depth_new > 0.0).astype(float)
            if mask_v is None
            else np.asarray(mask_v[1:-1, -1], dtype=float)
        )
        V[1:-1, -1] = mask * num / den
    elif side == "south":
        if U.shape[0] < 2 or U.shape[1] < 3:
            return
        depth_old = H_old[0, 1:] + H_old[0, :-1]
        depth_new = H_new[0, 1:] + H_new[0, :-1]
        c = np.sqrt(g * 0.5 * np.maximum(depth_old, 0.0))
        num = U_old[0, 1:-1] * depth_old - (dt / dy) * c * (
            U_old[0, 1:-1] - U_old[1, 1:-1]
        )
        den = np.where(np.abs(depth_new) < 1e-12, 1e-12, depth_new)
        mask = (
            (depth_new > 0.0).astype(float)
            if mask_u is None
            else np.asarray(mask_u[0, 1:-1], dtype=float)
        )
        U[0, 1:-1] = mask * num / den
    elif side == "north":
        if U.shape[0] < 2 or U.shape[1] < 3:
            return
        depth_old = H_old[-1, 1:] + H_old[-1, :-1]
        depth_new = H_new[-1, 1:] + H_new[-1, :-1]
        c = np.sqrt(g * 0.5 * np.maximum(depth_old, 0.0))
        num = U_old[-1, 1:-1] * depth_old - (dt / dy) * c * (
            U_old[-1, 1:-1] - U_old[-2, 1:-1]
        )
        den = np.where(np.abs(depth_new) < 1e-12, 1e-12, depth_new)
        mask = (
            (depth_new > 0.0).astype(float)
            if mask_u is None
            else np.asarray(mask_u[-1, 1:-1], dtype=float)
        )
        U[-1, 1:-1] = mask * num / den


class ClosedBC(MomentumBC):
    name = "closed"

    def apply_uniform(self, U: Array, V: Array) -> None:
        U[:, 0] = 0.0
        U[:, -1] = 0.0
        V[0, :] = 0.0
        V[-1, :] = 0.0

    def apply_side(self, U: Array, V: Array, side: str, **_: object) -> None:
        if side == "west":
            U[:, 0] = 0.0
        elif side == "east":
            U[:, -1] = 0.0
        elif side == "south":
            V[0, :] = 0.0
        elif side == "north":
            V[-1, :] = 0.0


class FreeSlipBC(MomentumBC):
    name = "freeslip"

    def apply_uniform(self, U: Array, V: Array) -> None:
        U[:, 0] = 0.0
        U[:, -1] = 0.0
        V[0, :] = 0.0
        V[-1, :] = 0.0
        if V.shape[0] > 2:
            V[1:-1, 0] = V[1:-1, 1]
            V[1:-1, -1] = V[1:-1, -2]
        if U.shape[0] > 2:
            U[0, 1:-1] = U[1, 1:-1]
            U[-1, 1:-1] = U[-2, 1:-1]

    def apply_side(self, U: Array, V: Array, side: str, **_: object) -> None:
        if side == "west":
            U[:, 0] = 0.0
            if V.shape[0] > 2:
                V[1:-1, 0] = V[1:-1, 1]
        elif side == "east":
            U[:, -1] = 0.0
            if V.shape[0] > 2:
                V[1:-1, -1] = V[1:-1, -2]
        elif side == "south":
            V[0, :] = 0.0
            if U.shape[0] > 2:
                U[0, 1:-1] = U[1, 1:-1]
        elif side == "north":
            V[-1, :] = 0.0
            if U.shape[0] > 2:
                U[-1, 1:-1] = U[-2, 1:-1]


class RadiativeSommerfeldBC(MomentumBC):
    name = "radiative"

    def apply_uniform(self, U: Array, V: Array) -> None:
        # No-op for uniform; use side-specific application
        pass

    def apply_side(
        self,
        U: Array,
        V: Array,
        side: str,
        *,
        U_old: Array | None = None,
        V_old: Array | None = None,
        H: Array | None = None,
        g: float | None = None,
        dt: float | None = None,
        dx: float | None = None,
        dy: float | None = None,
        eta_old: Array | None = None,
        eta_new: Array | None = None,
        eta_ext: Array | None = None,
        relax: float | None = None,
        ob_numerics: str | None = None,
        H_old: Array | None = None,
        H_new: Array | None = None,
        ob_radiative_tangential: bool | None = None,
        mask_u: Array | None = None,
        mask_v: Array | None = None,
    ) -> None:
        assert U_old is not None and V_old is not None and H is not None
        assert g is not None and dt is not None and dx is not None and dy is not None
        mode = "legacy" if ob_numerics is None else str(ob_numerics).lower()

        # MATLAB reference (ComputeOB_U): radiative-level boundary updates eta,
        # while momentum normal component is not Sommerfeld-updated unless
        # tangential radiation is explicitly enabled.
        if mode == "matlab":
            if bool(ob_radiative_tangential):
                h_old = H if H_old is None else H_old
                h_new = H if H_new is None else H_new
                _apply_tangential_radiation_matlab(
                    U,
                    V,
                    U_old,
                    V_old,
                    h_old,
                    h_new,
                    side=side,
                    g=g,
                    dt=dt,
                    dx=dx,
                    dy=dy,
                    mask_u=mask_u,
                    mask_v=mask_v,
                )
            return

        c = mean_c_along_side(H, g, side)
        if side in ("west", "east"):
            r = c * dt / dx
            if side == "west":
                U[:, 0] = U_old[:, 0] - r * (U_old[:, 0] - U_old[:, 1])
            else:
                U[:, -1] = U_old[:, -1] - r * (U_old[:, -1] - U_old[:, -2])
        else:
            r = c * dt / dy
            if side == "south":
                V[0, :] = V_old[0, :] - r * (V_old[0, :] - V_old[1, :])
            else:
                V[-1, :] = V_old[-1, :] - r * (V_old[-1, :] - V_old[-2, :])


class NeumannBC(MomentumBC):
    """Null-gradient normal velocity open boundary (MATLAB ``ComputeOB_U.m:40-43``)."""

    name = "neumann"

    def apply_uniform(self, U: Array, V: Array) -> None:
        pass

    def apply_side(
        self,
        U: Array,
        V: Array,
        side: str,
        *,
        U_old: Array | None = None,
        V_old: Array | None = None,
        H: Array | None = None,
        g: float | None = None,
        dt: float | None = None,
        dx: float | None = None,
        dy: float | None = None,
        eta_old: Array | None = None,
        eta_new: Array | None = None,
        eta_ext: Array | None = None,
        relax: float | None = None,
        ob_numerics: str | None = None,
        H_old: Array | None = None,
        H_new: Array | None = None,
        ob_radiative_tangential: bool | None = None,
        mask_u: Array | None = None,
        mask_v: Array | None = None,
    ) -> None:
        if side == "west" and U.shape[1] >= 2:
            m = 1.0 if mask_u is None else np.asarray(mask_u[:, 0], dtype=float)
            U[:, 0] = m * U[:, 1]
        elif side == "east" and U.shape[1] >= 2:
            m = 1.0 if mask_u is None else np.asarray(mask_u[:, -1], dtype=float)
            U[:, -1] = m * U[:, -2]
        elif side == "south" and V.shape[0] >= 2:
            m = 1.0 if mask_v is None else np.asarray(mask_v[0, :], dtype=float)
            V[0, :] = m * V[1, :]
        elif side == "north" and V.shape[0] >= 2:
            m = 1.0 if mask_v is None else np.asarray(mask_v[-1, :], dtype=float)
            V[-1, :] = m * V[-2, :]

        if (
            ob_numerics is not None
            and str(ob_numerics).lower() == "matlab"
            and bool(ob_radiative_tangential)
            and U_old is not None
            and V_old is not None
            and H is not None
            and g is not None
            and dt is not None
            and dx is not None
            and dy is not None
        ):
            h_old = H if H_old is None else H_old
            h_new = H if H_new is None else H_new
            _apply_tangential_radiation_matlab(
                U,
                V,
                U_old,
                V_old,
                h_old,
                h_new,
                side=side,
                g=g,
                dt=dt,
                dx=dx,
                dy=dy,
                mask_u=mask_u,
                mask_v=mask_v,
            )


class FlatherBC(MomentumBC):
    name = "flather"

    def apply_uniform(self, U: Array, V: Array) -> None:
        # No uniform behavior; use side-specific application only
        pass

    def apply_side(
        self,
        U: Array,
        V: Array,
        side: str,
        *,
        U_old: Array | None = None,
        V_old: Array | None = None,
        H: Array | None = None,
        g: float | None = None,
        dt: float | None = None,
        dx: float | None = None,
        dy: float | None = None,
        eta_old: Array | None = None,
        eta_new: Array | None = None,
        eta_ext: Array | None = None,
        relax: float | None = None,
        ob_numerics: str | None = None,
        H_old: Array | None = None,
        H_new: Array | None = None,
        ob_radiative_tangential: bool | None = None,
        mask_u: Array | None = None,
        mask_v: Array | None = None,
    ) -> None:
        mode = "legacy" if ob_numerics is None else str(ob_numerics).lower()
        if mode == "matlab":
            if H is None or g is None or (eta_old is None and eta_new is None):
                return
            eta_ref = eta_old if eta_new is None else eta_new
            h_ref = H if H_new is None else H_new
            sign = -1.0 if side in ("west", "south") else 1.0
            if side == "west":
                h = np.maximum(h_ref[:, 0], 1e-12)
                mask = (
                    (h_ref[:, 0] > 0.0).astype(float)
                    if mask_u is None
                    else np.asarray(mask_u[:, 0], dtype=float)
                )
                U[:, 0] = sign * mask * np.sqrt(g / h) * eta_ref[:, 0]
            elif side == "east":
                h = np.maximum(h_ref[:, -1], 1e-12)
                mask = (
                    (h_ref[:, -1] > 0.0).astype(float)
                    if mask_u is None
                    else np.asarray(mask_u[:, -1], dtype=float)
                )
                U[:, -1] = sign * mask * np.sqrt(g / h) * eta_ref[:, -1]
            elif side == "south":
                h = np.maximum(h_ref[0, :], 1e-12)
                mask = (
                    (h_ref[0, :] > 0.0).astype(float)
                    if mask_v is None
                    else np.asarray(mask_v[0, :], dtype=float)
                )
                V[0, :] = sign * mask * np.sqrt(g / h) * eta_ref[0, :]
            elif side == "north":
                h = np.maximum(h_ref[-1, :], 1e-12)
                mask = (
                    (h_ref[-1, :] > 0.0).astype(float)
                    if mask_v is None
                    else np.asarray(mask_v[-1, :], dtype=float)
                )
                V[-1, :] = sign * mask * np.sqrt(g / h) * eta_ref[-1, :]

            if (
                bool(ob_radiative_tangential)
                and U_old is not None
                and V_old is not None
                and dt is not None
                and dx is not None
                and dy is not None
            ):
                h_old = H if H_old is None else H_old
                h_new = H if H_new is None else H_new
                _apply_tangential_radiation_matlab(
                    U,
                    V,
                    U_old,
                    V_old,
                    h_old,
                    h_new,
                    side=side,
                    g=g,
                    dt=dt,
                    dx=dx,
                    dy=dy,
                    mask_u=mask_u,
                    mask_v=mask_v,
                )
            return

        # Minimal Flather: if external eta is not provided, no-op.
        if H is None or g is None or eta_old is None or eta_ext is None:
            return
        c = mean_c_along_side(H, g, side)
        # Use mean H along the selected side to scale
        H_mean = mean_H_along_side(H, side)
        gamma = 1.0 if relax is None else float(relax)
        # Clamp with builtins to satisfy lint suggestions
        gamma = max(0.0, min(1.0, gamma))
        if side in ("west", "east"):
            corr = (
                gamma * (c / H_mean) * (eta_ext[:, 0] - eta_old[:, 0])
                if side == "west"
                else gamma * (c / H_mean) * (eta_ext[:, -1] - eta_old[:, -1])
            )
            if U_old is not None:
                if side == "west":
                    U[:, 0] = U_old[:, 0] + corr
                else:
                    U[:, -1] = U_old[:, -1] + corr
        else:
            corr = (
                gamma * (c / H_mean) * (eta_ext[0, :] - eta_old[0, :])
                if side == "south"
                else gamma * (c / H_mean) * (eta_ext[-1, :] - eta_old[-1, :])
            )
            if V_old is not None:
                if side == "south":
                    V[0, :] = V_old[0, :] + corr
                else:
                    V[-1, :] = V_old[-1, :] + corr
