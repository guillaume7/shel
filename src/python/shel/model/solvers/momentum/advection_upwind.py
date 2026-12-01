import warnings

import numpy as np


def upwind_advection(field, velocity, dx, axis=0):
    """
    2nd order upwind advection for a scalar field (periodic shifts).
    Args:
        field: array, scalar field to advect
        velocity: array, velocity field (same shape)
        dx: grid spacing
        axis: axis along which to compute advection (0=y, 1=x)
    Returns:
        tendency: array, same shape as field
    """
    warnings.warn(
        "upwind_advection is currently not used in the production momentum solver path; "
        "use with caution and validate numerically for your case.",
        DeprecationWarning,
        stacklevel=2,
    )
    f = np.asarray(field)
    u = np.asarray(velocity)
    # Shifted fields for upwind
    f_p1 = np.roll(f, -1, axis=axis)
    f_p2 = np.roll(f, -2, axis=axis)
    f_m1 = np.roll(f, 1, axis=axis)
    f_m2 = np.roll(f, 2, axis=axis)
    # Upwind scheme
    tendency = np.where(
        u > 0,
        (3 * f - 4 * f_m1 + f_m2) / (2 * dx) * u,
        (-3 * f + 4 * f_p1 - f_p2) / (2 * dx) * u,
    )
    return tendency
