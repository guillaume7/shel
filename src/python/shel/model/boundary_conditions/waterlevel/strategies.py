from __future__ import annotations

import numpy as np

from ..base import Array, EtaBC
from ..common.utils import mean_c_along_side


class RadiativeSommerfeldEtaBC(EtaBC):
    name = "radiative"

    def apply_side_eta(
        self,
        eta_next: Array,
        side: str,
        *,
        eta_old: Array | None = None,
        eta_ext: Array | None = None,
        H: Array | None = None,
        g: float | None = None,
        dt: float | None = None,
        dx: float | None = None,
        dy: float | None = None,
        relax: float | None = None,
        ob_numerics: str | None = None,
        eta_mask: Array | None = None,
    ) -> None:
        assert eta_old is not None and H is not None
        assert g is not None and dt is not None and dx is not None and dy is not None
        mode = "legacy" if ob_numerics is None else str(ob_numerics).lower()
        if mode == "matlab":
            if side == "west":
                c = np.sqrt(g * np.maximum(H[:, 0], 0.0))
                r = c * dt / dx
                mask = (
                    (H[:, 0] > 0.0).astype(float)
                    if eta_mask is None
                    else np.asarray(eta_mask, dtype=float)
                )
                eta_next[:, 0] = mask * (eta_old[:, 0] - r * (eta_old[:, 0] - eta_old[:, 1]))
            elif side == "east":
                c = np.sqrt(g * np.maximum(H[:, -1], 0.0))
                r = c * dt / dx
                mask = (
                    (H[:, -1] > 0.0).astype(float)
                    if eta_mask is None
                    else np.asarray(eta_mask, dtype=float)
                )
                eta_next[:, -1] = mask * (
                    eta_old[:, -1] - r * (eta_old[:, -1] - eta_old[:, -2])
                )
            elif side == "south":
                c = np.sqrt(g * np.maximum(H[0, :], 0.0))
                r = c * dt / dy
                mask = (
                    (H[0, :] > 0.0).astype(float)
                    if eta_mask is None
                    else np.asarray(eta_mask, dtype=float)
                )
                eta_next[0, :] = mask * (eta_old[0, :] - r * (eta_old[0, :] - eta_old[1, :]))
            elif side == "north":
                c = np.sqrt(g * np.maximum(H[-1, :], 0.0))
                r = c * dt / dy
                mask = (
                    (H[-1, :] > 0.0).astype(float)
                    if eta_mask is None
                    else np.asarray(eta_mask, dtype=float)
                )
                eta_next[-1, :] = mask * (
                    eta_old[-1, :] - r * (eta_old[-1, :] - eta_old[-2, :])
                )
            return
        c = mean_c_along_side(H, g, side)
        if side in ("west", "east"):
            r = c * dt / dx
            if side == "west":
                eta_next[:, 0] = eta_old[:, 0] - r * (eta_old[:, 0] - eta_old[:, 1])
            else:
                eta_next[:, -1] = eta_old[:, -1] - r * (eta_old[:, -1] - eta_old[:, -2])
        else:
            r = c * dt / dy
            if side == "south":
                eta_next[0, :] = eta_old[0, :] - r * (eta_old[0, :] - eta_old[1, :])
            else:
                eta_next[-1, :] = eta_old[-1, :] - r * (eta_old[-1, :] - eta_old[-2, :])


class FlatherEtaBC(EtaBC):
    name = "flather"

    def apply_side_eta(
        self,
        eta_next: Array,
        side: str,
        *,
        eta_old: Array | None = None,
        eta_ext: Array | None = None,
        H: Array | None = None,
        g: float | None = None,
        dt: float | None = None,
        dx: float | None = None,
        dy: float | None = None,
        relax: float | None = None,
        ob_numerics: str | None = None,
        eta_mask: Array | None = None,
    ) -> None:
        # Simple Dirichlet: if external eta provided, set boundary to it; otherwise no-op
        if eta_ext is None:
            return
        alpha = 1.0 if relax is None else float(relax)
        alpha = 0.0 if alpha < 0.0 else (1.0 if alpha > 1.0 else alpha)
        if side == "west":
            eta_next[:, 0] = (1 - alpha) * eta_next[:, 0] + alpha * eta_ext[:, 0]
        elif side == "east":
            eta_next[:, -1] = (1 - alpha) * eta_next[:, -1] + alpha * eta_ext[:, -1]
        elif side == "south":
            eta_next[0, :] = (1 - alpha) * eta_next[0, :] + alpha * eta_ext[0, :]
        elif side == "north":
            eta_next[-1, :] = (1 - alpha) * eta_next[-1, :] + alpha * eta_ext[-1, :]


class DirichletEtaBC(EtaBC):
    name = "dirichlet"

    def apply_side_eta(
        self,
        eta_next: Array,
        side: str,
        *,
        eta_old: Array | None = None,
        eta_ext: Array | None = None,
        H: Array | None = None,
        g: float | None = None,
        dt: float | None = None,
        dx: float | None = None,
        dy: float | None = None,
        relax: float | None = None,
        ob_numerics: str | None = None,
        eta_mask: Array | None = None,
    ) -> None:
        if eta_ext is None:
            return
        alpha = 1.0 if relax is None else float(relax)
        alpha = 0.0 if alpha < 0.0 else (1.0 if alpha > 1.0 else alpha)
        if side == "west":
            eta_next[:, 0] = (1 - alpha) * eta_next[:, 0] + alpha * eta_ext[:, 0]
        elif side == "east":
            eta_next[:, -1] = (1 - alpha) * eta_next[:, -1] + alpha * eta_ext[:, -1]
        elif side == "south":
            eta_next[0, :] = (1 - alpha) * eta_next[0, :] + alpha * eta_ext[0, :]
        elif side == "north":
            eta_next[-1, :] = (1 - alpha) * eta_next[-1, :] + alpha * eta_ext[-1, :]
