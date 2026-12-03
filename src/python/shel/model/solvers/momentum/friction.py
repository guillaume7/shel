"""Linear bottom friction (drag) tendency for barotropic momentum (minimal).

Implements dU/dt = -r * U and dV/dt = -r * V, where r is a scalar drag
coefficient. Shapes are preserved and NaNs (e.g., at boundaries) are propagated
by multiplication.
"""

from __future__ import annotations

import numpy as np

Array = np.ndarray


def bottom_drag_tendency(U: Array, V: Array, r: float) -> tuple[Array, Array]:
    """Compute linear bottom drag tendencies for U and V faces.

    Parameters
    - U: (ny, nx+1) velocity at U faces
    - V: (ny+1, nx) velocity at V faces
    - r: linear drag coefficient (s^-1)
    """
    return -r * U, -r * V


def bottomstress_loglaw(
    u: Array,
    v: Array,
    H: Array,
    *,
    lb: float,
    karman: float,
) -> Array:
    """Compute MATLAB-style bottom stress from a log-law drag coefficient.

    Matches ``bottomstress.m``:
      cd = max((karman / log((0.5*H + lb)/lb))^2, 0.0025)
      stress = cd * sqrt(u^2 + v^2) * u
    """
    depth = np.maximum(H, 1e-12)
    ratio = (0.5 * depth + lb) / lb
    cd = karman / np.log(np.maximum(ratio, 1.0 + 1e-12))
    cd = np.maximum(cd * cd, 0.0025)
    return cd * np.sqrt(u * u + v * v) * u


def apply_nonreversing_bottomstress_limiter(
    rhs: Array,
    stress: Array,
    mask: Array,
) -> Array:
    """Apply MATLAB non-reversal limiter for bottom stress.

    For each point, if ``(rhs - mask*stress) / rhs > 0`` keep the subtraction,
    else set RHS to zero. Points with ``rhs == 0`` remain unchanged.
    """
    corrected = rhs - mask * stress
    out = np.array(rhs, copy=True)
    nonzero = np.abs(rhs) > 0.0
    ratio = np.zeros_like(rhs)
    ratio[nonzero] = corrected[nonzero] / rhs[nonzero]
    out[nonzero] = np.where(ratio[nonzero] > 0.0, corrected[nonzero], 0.0)
    return out


__all__ = [
    "bottom_drag_tendency",
    "bottomstress_loglaw",
    "apply_nonreversing_bottomstress_limiter",
]
