"""Domain-integrated diagnostics for the SHEL model.

This module defines :class:`IntegratedDiagnostics` providing static
methods that compute scalar, domain-integrated physical quantities
useful for monitoring numerical stability, conservation and physical
fidelity (energies, enstrophy, volume, etc.).

The design deliberately follows a functional style (stateless static
methods) emulating the original MATLAB functional utilities while
ensuring clear separation between integrated (scalar) metrics and
pointwise diagnostic fields (implemented in ``fields.py``).
"""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np
from numpy.typing import NDArray

from shel.model.grid import Grid

RHO0: float = 1000.0  # Reference density (kg/m^3)


class IntegratedDiagnostics:
    """Namespace for integrated (domain aggregated) diagnostics.

    All methods are static and expect arrays on an Arakawa C-grid.
    """

    # ------------------------------ helpers ------------------------------
    @staticmethod
    def _water_mask(grid: Grid, dtype: np.dtype) -> NDArray:
        if hasattr(grid, "mask") and grid.mask is not None:
            return (grid.mask == 0).astype(dtype)
        return np.ones((grid.ny, grid.nx), dtype=dtype)

    @staticmethod
    def _interpolate_H_to_u(H: NDArray, grid: Grid) -> NDArray:
        ny, nx = grid.ny, grid.nx
        out = np.zeros((ny, nx + 1), dtype=H.dtype)
        out[:, 1:nx] = 0.5 * (H[:, 0 : nx - 1] + H[:, 1:nx])
        out[:, 0] = H[:, 0]
        out[:, nx] = H[:, nx - 1]
        return out

    @staticmethod
    def _interpolate_H_to_v(H: NDArray, grid: Grid) -> NDArray:
        ny, nx = grid.ny, grid.nx
        out = np.zeros((ny + 1, nx), dtype=H.dtype)
        out[1:ny, :] = 0.5 * (H[0 : ny - 1, :] + H[1:ny, :])
        out[0, :] = H[0, :]
        out[ny, :] = H[ny - 1, :]
        return out

    @staticmethod
    def _vorticity_q(u: NDArray, v: NDArray, grid: Grid) -> NDArray:
        nx, ny = grid.nx, grid.ny
        dx, dy = grid.dx, grid.dy
        zeta = np.zeros((ny + 1, nx + 1), dtype=u.dtype)
        zeta[1:ny, 1:nx] = (v[1:ny, 1:nx] - v[1:ny, 0 : nx - 1]) / dx - (
            u[1:ny, 1:nx] - u[0 : ny - 1, 1:nx]
        ) / dy
        return zeta

    @staticmethod
    def _vorticity_t(u: NDArray, v: NDArray, grid: Grid) -> NDArray:
        zeta_q = IntegratedDiagnostics._vorticity_q(u, v, grid)
        return 0.25 * (
            zeta_q[0:-1, 0:-1] + zeta_q[1:, 0:-1] + zeta_q[0:-1, 1:] + zeta_q[1:, 1:]
        )

    # ------------------------------ energies ------------------------------
    @staticmethod
    def kinetic_energy(
        u: NDArray, v: NDArray, H: NDArray, grid: Grid, rho: float = RHO0
    ) -> float:
        area_t, area_u, area_v = grid.compute_areas()
        mask_t = IntegratedDiagnostics._water_mask(grid, H.dtype)
        H_wet = np.where((mask_t > 0) & (H >= -1.0), H, 0.0)
        H_u = IntegratedDiagnostics._interpolate_H_to_u(H_wet, grid)
        H_v = IntegratedDiagnostics._interpolate_H_to_v(H_wet, grid)
        # Mask out faces bordering land cells so negative land depth never enters KE
        face_u = np.ones_like(H_u)
        face_u[:, 1:-1] = mask_t[:, :-1] * mask_t[:, 1:]
        face_v = np.ones_like(H_v)
        face_v[1:-1, :] = mask_t[:-1, :] * mask_t[1:, :]
        ke_u = 0.5 * rho * np.sum(face_u[:, 1:-1] * H_u[:, 1:-1] * u[:, 1:-1] ** 2 * area_u[:, 1:-1])
        ke_v = 0.5 * rho * np.sum(face_v[1:-1, :] * H_v[1:-1, :] * v[1:-1, :] ** 2 * area_v[1:-1, :])
        return float(ke_u + ke_v)

    @staticmethod
    def potential_energy(
        eta: NDArray, grid: Grid, gravity: float, rho: float = RHO0
    ) -> float:
        area_t, _, _ = grid.compute_areas()
        mask_t = IntegratedDiagnostics._water_mask(grid, eta.dtype)
        return float(0.5 * rho * gravity * np.sum(eta**2 * mask_t * area_t))

    @staticmethod
    def total_energy(
        u: NDArray,
        v: NDArray,
        eta: NDArray,
        H: NDArray,
        grid: Grid,
        gravity: float,
        rho: float = RHO0,
    ) -> float:
        return IntegratedDiagnostics.kinetic_energy(
            u, v, H, grid, rho
        ) + IntegratedDiagnostics.potential_energy(eta, grid, gravity, rho)

    @staticmethod
    def volume(H: NDArray, grid: Grid) -> float:
        area_t, _, _ = grid.compute_areas()
        mask_t = IntegratedDiagnostics._water_mask(grid, H.dtype)
        H_wet = np.where((mask_t > 0) & (H >= -1.0), H, 0.0)
        return float(np.sum(H_wet * area_t))

    @staticmethod
    def matlab_scalars(
        u: NDArray,
        v: NDArray,
        eta: NDArray,
        H: NDArray,
        grid: Grid,
        gravity: float,
        rho: float = 1033.0,
    ) -> Dict[str, float]:
        """Compute MATLAB ``ComputeDiagnostics.m`` domain-integrated scalars.

        Matches ``ComputeDiagnostics.m:136-178``:
        - ``volume``: perturbed volume ``dA * sum(eta * mask)``
        - ``iKe``: T-centered kinetic energy ``0.5 * rho0 * dA * sum((u_t^2 + v_t^2) * Hnoland * mask)``
        - ``iPe``: potential energy ``0.5 * rho0 * g * dA * sum(eta^2 * mask)``
        - ``iVort``: ``dA * sum(curl_w)``
        - ``iEnst``: ``dA * sum(0.5 * curl_w^2)``
        - ``iSqStrain``: ``dA * sum(0.5 * strechrate_t^2 * mask + interpolFtoT(0.5 * shearrate_w^2, mask))``
        - ``iOWeiss``: ``dA * sum(okuboweiss_t)``
        - ``iMomentumU`` / ``iMomentumV``: ``dA * sum(u_t * Hnoland)`` / ``dA * sum(v_t * Hnoland)``
        """
        from .fields import FieldDiagnostics

        dA = float(grid.dx * grid.dy)
        mask_t = IntegratedDiagnostics._water_mask(grid, H.dtype)
        H_noland = np.where(H < -1.0, 0.0, H)

        u_t = 0.5 * (u[:, :-1] + u[:, 1:])
        v_t = 0.5 * (v[:-1, :] + v[1:, :])

        inter = FieldDiagnostics.intermediates(u, v, grid)
        curl_w = inter["curl_w"]
        shearrate_w = inter["shearrate_w"]
        strechrate_t = inter["strechrate_t"]
        divergence_t = inter["divergence_t"]

        enstrophy_w = 0.5 * curl_w**2
        sqshearrate_w = 0.5 * shearrate_w**2
        sqshearrate_t = (
            0.25
            * mask_t
            * (
                sqshearrate_w[:-1, :-1]
                + sqshearrate_w[1:, :-1]
                + sqshearrate_w[:-1, 1:]
                + sqshearrate_w[1:, 1:]
            )
        )
        sqstrechrate_t = 0.5 * strechrate_t**2 * mask_t
        sqstrain_t = sqstrechrate_t + sqshearrate_t
        sqdivergence_t = 0.5 * divergence_t**2 * mask_t
        okuboweiss_w = sqshearrate_w - enstrophy_w
        okuboweiss_t = (
            0.25
            * mask_t
            * (
                okuboweiss_w[:-1, :-1]
                + okuboweiss_w[1:, :-1]
                + okuboweiss_w[:-1, 1:]
                + okuboweiss_w[1:, 1:]
            )
            + sqstrechrate_t * mask_t
            - sqdivergence_t
        )

        return {
            "volume": float(dA * np.sum(eta * mask_t)),
            "iKe": float(0.5 * rho * dA * np.sum((u_t**2 + v_t**2) * H_noland * mask_t)),
            "iPe": float(0.5 * rho * gravity * dA * np.sum(eta**2 * mask_t)),
            "iVort": float(dA * np.sum(curl_w)),
            "iEnst": float(dA * np.sum(enstrophy_w)),
            "iSqStrain": float(dA * np.sum(sqstrain_t)),
            "iOWeiss": float(dA * np.sum(okuboweiss_t)),
            "iMomentumU": float(dA * np.sum(u_t * H_noland)),
            "iMomentumV": float(dA * np.sum(v_t * H_noland)),
        }

    # ------------------------------ enstrophy ------------------------------
    @staticmethod
    def enstrophy(u: NDArray, v: NDArray, grid: Grid) -> float:
        zeta = IntegratedDiagnostics._vorticity_q(u, v, grid)
        zeta_int = zeta[1:-1, 1:-1]
        area = grid.dx * grid.dy
        return float(0.5 * np.sum(zeta_int**2) * area)

    @staticmethod
    def potential_enstrophy(
        u: NDArray, v: NDArray, H: NDArray, f: NDArray, grid: Grid
    ) -> float:
        zeta_t = IntegratedDiagnostics._vorticity_t(u, v, grid)
        q = (zeta_t + f) / H
        area_t, _, _ = grid.compute_areas()
        return float(0.5 * np.sum(H * q**2 * area_t))

    # ------------------------------ collections ------------------------------
    @staticmethod
    def energy_partition(
        u: NDArray,
        v: NDArray,
        eta: NDArray,
        H: NDArray,
        grid: Grid,
        gravity: float,
        rho: float = RHO0,
    ) -> Tuple[float, float, float]:
        ke = IntegratedDiagnostics.kinetic_energy(u, v, H, grid, rho)
        pe = IntegratedDiagnostics.potential_energy(eta, grid, gravity, rho)
        return ke, pe, ke + pe

    @staticmethod
    def as_dict(
        u: NDArray,
        v: NDArray,
        eta: NDArray,
        H: NDArray,
        grid: Grid,
        gravity: float,
        coriolis: NDArray,
    ) -> Dict[str, float]:
        ke, pe, te = IntegratedDiagnostics.energy_partition(u, v, eta, H, grid, gravity)
        return {
            "kinetic_energy": ke,
            "potential_energy": pe,
            "total_energy": te,
            "volume": IntegratedDiagnostics.volume(H, grid),
            "enstrophy": IntegratedDiagnostics.enstrophy(u, v, grid),
            "potential_enstrophy": IntegratedDiagnostics.potential_enstrophy(
                u, v, H, coriolis, grid
            ),
        }


__all__ = ["IntegratedDiagnostics", "RHO0"]
